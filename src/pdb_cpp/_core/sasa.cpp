#include "sasa.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cctype>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <unordered_map>

#include "parallel.h"

namespace {

constexpr float PI_F = 3.14159265358979323846f;

struct CellKey {
    int x;
    int y;
    int z;

    bool operator==(const CellKey &other) const {
        return x == other.x && y == other.y && z == other.z;
    }
};

struct CellKeyHash {
    std::size_t operator()(const CellKey &key) const {
        std::size_t seed = std::hash<int>{}(key.x);
        seed ^= std::hash<int>{}(key.y) + 0x9e3779b9 + (seed << 6) + (seed >> 2);
        seed ^= std::hash<int>{}(key.z) + 0x9e3779b9 + (seed << 6) + (seed >> 2);
        return seed;
    }
};

std::string trim_upper(const std::array<char, 5> &value) {
    std::string out;
    out.reserve(value.size());
    for (char ch : value) {
        if (ch == '\0' || ch == ' ') {
            continue;
        }
        out.push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(ch))));
    }
    return out;
}

// Guess the element from the atom name when the element column is empty.
// Two-letter metals/halogens are recognised, except that "CA" is an alpha
// carbon unless the residue itself is a calcium ion (resname "CA").
std::string infer_element_from_name(const std::array<char, 5> &name, const std::string &resname) {
    std::string letters;
    letters.reserve(name.size());
    for (char ch : name) {
        if (std::isalpha(static_cast<unsigned char>(ch))) {
            letters.push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(ch))));
        }
    }
    if (letters.empty()) {
        return "C";
    }
    if (letters.size() >= 2) {
        const std::string pair = letters.substr(0, 2);
        if (pair == "CL" || pair == "BR" || pair == "SE" || pair == "NA" || pair == "MG" ||
            pair == "ZN" || pair == "FE" || pair == "MN" || pair == "CU" ||
            (pair == "CA" && resname == "CA")) {
            return pair;
        }
    }
    return letters.substr(0, 1);
}

std::string get_element_symbol(const Model &model, std::size_t index) {
    std::string elem = trim_upper(model.get_elem()[index]);
    if (!elem.empty()) {
        return elem;
    }
    return infer_element_from_name(model.get_name()[index], trim_upper(model.get_resname()[index]));
}

bool is_hydrogen_like(const std::string &element) {
    return element == "H" || element == "D" || element == "T";
}

float lookup_vdw_radius(const std::string &element) {
    static const std::unordered_map<std::string, float> radii = {
        {"H", 1.10f}, {"D", 1.10f}, {"HE", 1.40f}, {"C", 1.70f}, {"N", 1.55f},
        {"O", 1.52f}, {"F", 1.47f}, {"NE", 1.54f}, {"P", 1.80f}, {"S", 1.80f},
        {"CL", 1.75f}, {"AR", 1.88f}, {"SE", 1.90f}, {"BR", 1.85f}, {"KR", 2.02f},
        {"I", 1.98f}, {"MG", 1.73f}, {"NA", 2.27f}, {"K", 2.75f}, {"CA", 2.31f},
        {"MN", 1.73f}, {"FE", 1.72f}, {"CU", 1.40f}, {"ZN", 1.39f},
    };

    const auto found = radii.find(element);
    if (found != radii.end()) {
        return found->second;
    }
    return 1.70f;
}

std::vector<std::array<float, 3>> generate_sphere_points(std::size_t n_points) {
    std::vector<std::array<float, 3>> points;
    points.reserve(n_points);
    const float golden_angle = PI_F * (3.0f - std::sqrt(5.0f));

    for (std::size_t i = 0; i < n_points; ++i) {
        const float y = 1.0f - (2.0f * (static_cast<float>(i) + 0.5f) / static_cast<float>(n_points));
        const float r = std::sqrt(std::max(0.0f, 1.0f - y * y));
        const float theta = golden_angle * static_cast<float>(i);
        points.push_back({std::cos(theta) * r, y, std::sin(theta) * r});
    }

    return points;
}

// Reorder sphere points so consecutive points are spatial neighbours
// (latitude bands, alternating azimuth direction). Golden-spiral neighbours
// are ~137 degrees apart, which defeats the last-blocker cache. The SASA
// result only counts points, so it does not depend on this order.
std::vector<std::array<float, 3>> order_for_locality(std::vector<std::array<float, 3>> points) {
    const int bands = std::max(1, static_cast<int>(std::lround(std::sqrt(static_cast<double>(points.size())))));
    auto band_of = [bands](const std::array<float, 3> &p) {
        return std::min(bands - 1, static_cast<int>((p[1] + 1.0f) * 0.5f * static_cast<float>(bands)));
    };
    std::stable_sort(points.begin(), points.end(), [&](const auto &a, const auto &b) {
        const int band_a = band_of(a);
        const int band_b = band_of(b);
        if (band_a != band_b) {
            return band_a < band_b;
        }
        const float phi_a = std::atan2(a[2], a[0]);
        const float phi_b = std::atan2(b[2], b[0]);
        return (band_a % 2 == 0) ? phi_a < phi_b : phi_a > phi_b;
    });
    return points;
}

CellKey make_cell_key(float x, float y, float z, float cell_size) {
    return CellKey{
        static_cast<int>(std::floor(x / cell_size)),
        static_cast<int>(std::floor(y / cell_size)),
        static_cast<int>(std::floor(z / cell_size)),
    };
}

// A neighbouring atom that may bury surface points of the current atom.
template <typename T>
struct Blocker {
    T x, y, z;
    T radius_sq;
    T center_sq;  // squared distance to the current atom's centre
};

// Closest neighbours overlap the most, so they bury most points: test them first.
template <typename T>
void sort_closest_first(std::vector<Blocker<T>> &blockers) {
    std::sort(blockers.begin(), blockers.end(), [](const Blocker<T> &a, const Blocker<T> &b) {
        return a.center_sq < b.center_sq;
    });
}

// True if (px, py, pz) lies strictly inside any blocker. The blocker that
// buried the previous point is tried first (it often buries this one too).
// The answer does not depend on the order blockers are tested in.
template <typename T>
bool point_is_buried(const std::vector<Blocker<T>> &blockers, T px, T py, T pz, std::size_t &last) {
    const std::size_t n = blockers.size();
    if (n == 0) {
        return false;
    }
    auto inside = [&](const Blocker<T> &b) {
        const T dx = px - b.x;
        const T dy = py - b.y;
        const T dz = pz - b.z;
        return (dx * dx) + (dy * dy) + (dz * dz) < b.radius_sq;
    };
    if (inside(blockers[last])) {
        return true;
    }
    for (std::size_t k = 0; k < n; ++k) {
        if (k != last && inside(blockers[k])) {
            last = k;
            return true;
        }
    }
    return false;
}

} // namespace

SasaResult compute_sasa(const Model &model, float probe_radius, std::size_t n_points, bool include_hydrogen, int n_threads) {
    if (probe_radius < 0.0f) {
        throw std::runtime_error("Probe radius must be non-negative");
    }
    if (n_points == 0) {
        throw std::runtime_error("n_points must be greater than zero");
    }

    const std::size_t atom_count = model.size();
    SasaResult result;
    result.atom_areas.assign(atom_count, 0.0f);
    if (atom_count == 0) {
        return result;
    }

    const auto sphere_points = order_for_locality(generate_sphere_points(n_points));
    const auto &xs = model.get_x();
    const auto &ys = model.get_y();
    const auto &zs = model.get_z();

    std::vector<bool> included(atom_count, true);
    std::vector<float> expanded_radii(atom_count, 0.0f);
    float max_expanded_radius = 0.0f;

    for (std::size_t atom_index = 0; atom_index < atom_count; ++atom_index) {
        const std::string element = get_element_symbol(model, atom_index);
        if (!include_hydrogen && is_hydrogen_like(element)) {
            included[atom_index] = false;
            continue;
        }
        expanded_radii[atom_index] = lookup_vdw_radius(element) + probe_radius;
        max_expanded_radius = std::max(max_expanded_radius, expanded_radii[atom_index]);
    }

    if (max_expanded_radius <= 0.0f) {
        return result;
    }

    const float cell_size = 2.0f * max_expanded_radius;
    std::unordered_map<CellKey, std::vector<int>, CellKeyHash> cells;
    cells.reserve(atom_count * 2);

    for (std::size_t atom_index = 0; atom_index < atom_count; ++atom_index) {
        if (!included[atom_index]) {
            continue;
        }
        cells[make_cell_key(xs[atom_index], ys[atom_index], zs[atom_index], cell_size)].push_back(
            static_cast<int>(atom_index));
    }

    std::vector<int> atom_indices;
    atom_indices.reserve(atom_count);
    for (std::size_t atom_index = 0; atom_index < atom_count; ++atom_index) {
        if (included[atom_index]) {
            atom_indices.push_back(static_cast<int>(atom_index));
        }
    }

    pdbcpp::parallel_for(atom_indices.size(), n_threads, 256, [&](std::size_t k) {
        const std::size_t atom_index = static_cast<std::size_t>(atom_indices[k]);
        const float x_i = xs[atom_index];
        const float y_i = ys[atom_index];
        const float z_i = zs[atom_index];
        const float radius_i = expanded_radii[atom_index];
        const float radius_i_sq = radius_i * radius_i;
        const CellKey base_cell = make_cell_key(x_i, y_i, z_i, cell_size);

        // Overlapping neighbours, copied into contiguous storage.
        thread_local std::vector<Blocker<float>> blockers;
        blockers.clear();
        for (int dx = -1; dx <= 1; ++dx) {
            for (int dy = -1; dy <= 1; ++dy) {
                for (int dz = -1; dz <= 1; ++dz) {
                    const CellKey neighbor_cell{base_cell.x + dx, base_cell.y + dy, base_cell.z + dz};
                    const auto found = cells.find(neighbor_cell);
                    if (found == cells.end()) {
                        continue;
                    }
                    for (int blocker_index : found->second) {
                        if (static_cast<std::size_t>(blocker_index) == atom_index) {
                            continue;
                        }
                        const float radius_j = expanded_radii[blocker_index];
                        const float dx_ij = x_i - xs[blocker_index];
                        const float dy_ij = y_i - ys[blocker_index];
                        const float dz_ij = z_i - zs[blocker_index];
                        const float max_overlap = radius_i + radius_j;
                        const float center_sq = (dx_ij * dx_ij) + (dy_ij * dy_ij) + (dz_ij * dz_ij);
                        if (center_sq < max_overlap * max_overlap) {
                            blockers.push_back({xs[blocker_index], ys[blocker_index], zs[blocker_index],
                                                radius_j * radius_j, center_sq});
                        }
                    }
                }
            }
        }
        sort_closest_first(blockers);

        std::size_t accessible_points = 0;
        std::size_t last_blocker = 0;
        for (const auto &unit_point : sphere_points) {
            const float px = x_i + radius_i * unit_point[0];
            const float py = y_i + radius_i * unit_point[1];
            const float pz = z_i + radius_i * unit_point[2];
            if (!point_is_buried(blockers, px, py, pz, last_blocker)) {
                ++accessible_points;
            }
        }

        result.atom_areas[atom_index] =
            (static_cast<double>(accessible_points) / static_cast<double>(n_points)) *
            (4.0 * static_cast<double>(PI_F) * static_cast<double>(radius_i_sq));
    });

    // Summed serially in atom order so the total does not depend on threading.
    for (std::size_t atom_index = 0; atom_index < atom_count; ++atom_index) {
        result.total += result.atom_areas[atom_index];
    }
    return result;
}

// ---------------------------------------------------------------------------
// Surface dots for shape complementarity.
//
// These mirror the former NumPy implementation in analysis/sasa.py and work
// in double precision, keeping its point order and comparisons.
// ---------------------------------------------------------------------------

namespace {

constexpr double PI_D = 3.14159265358979323846;

using Grid = std::unordered_map<CellKey, std::vector<int>, CellKeyHash>;

CellKey make_cell_key_d(double x, double y, double z, double cell_size) {
    return CellKey{
        static_cast<int>(std::floor(x / cell_size)),
        static_cast<int>(std::floor(y / cell_size)),
        static_cast<int>(std::floor(z / cell_size)),
    };
}

Grid build_grid(const double *xyz, std::size_t n, double cell_size) {
    Grid grid;
    grid.reserve(n);
    for (std::size_t i = 0; i < n; ++i) {
        grid[make_cell_key_d(xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2], cell_size)].push_back(
            static_cast<int>(i));
    }
    return grid;
}

std::vector<std::array<double, 3>> generate_sphere_points_d(std::size_t n_points) {
    std::vector<std::array<double, 3>> points(n_points);
    const double golden_angle = PI_D * (3.0 - std::sqrt(5.0));
    for (std::size_t i = 0; i < n_points; ++i) {
        const double y = 1.0 - (2.0 * (static_cast<double>(i) + 0.5) / static_cast<double>(n_points));
        const double r = std::sqrt(std::max(0.0, 1.0 - y * y));
        const double theta = golden_angle * static_cast<double>(i);
        points[i] = {std::cos(theta) * r, y, std::sin(theta) * r};
    }
    return points;
}

std::size_t surface_dot_count(double radius, double dots_per_sq_angstrom) {
    const double area = 4.0 * PI_D * radius * radius;
    // nearbyint rounds half to even, like Python's round().
    const double rounded = std::nearbyint(area * dots_per_sq_angstrom);
    return static_cast<std::size_t>(std::max(32.0, rounded));
}

constexpr std::array<std::array<int, 3>, 27> make_neighbor_offsets() {
    std::array<std::array<int, 3>, 27> offsets{};
    std::size_t k = 0;
    for (int dx = -1; dx <= 1; ++dx) {
        for (int dy = -1; dy <= 1; ++dy) {
            for (int dz = -1; dz <= 1; ++dz) {
                offsets[k++] = {dx, dy, dz};
            }
        }
    }
    return offsets;
}

constexpr auto NEIGHBOR_OFFSETS = make_neighbor_offsets();

}  // namespace

SurfaceDots compute_surface_dots(
    const double *coords,
    const double *radii,
    std::size_t atom_count,
    double dots_per_sq_angstrom,
    int n_threads) {
    SurfaceDots out;
    if (atom_count == 0) {
        return out;
    }
    if (dots_per_sq_angstrom <= 0.0) {
        throw std::runtime_error("dots_per_sq_angstrom must be greater than zero");
    }

    const double max_radius = *std::max_element(radii, radii + atom_count);
    const double cell_size = 2.0 * max_radius;
    const Grid cells = build_grid(coords, atom_count, cell_size);

    // Sphere templates per dot count, built up front so workers only read.
    std::unordered_map<std::size_t, std::vector<std::array<double, 3>>> templates;
    std::vector<std::size_t> dot_counts(atom_count);
    for (std::size_t i = 0; i < atom_count; ++i) {
        dot_counts[i] = surface_dot_count(radii[i], dots_per_sq_angstrom);
        if (templates.find(dot_counts[i]) == templates.end()) {
            templates.emplace(dot_counts[i], generate_sphere_points_d(dot_counts[i]));
        }
    }

    // Per-atom accessible template indices, concatenated in atom order below.
    std::vector<std::vector<std::uint32_t>> accessible(atom_count);

    pdbcpp::parallel_for(atom_count, n_threads, 64, [&](std::size_t atom_index) {
        const double x_i = coords[3 * atom_index];
        const double y_i = coords[3 * atom_index + 1];
        const double z_i = coords[3 * atom_index + 2];
        const double radius = radii[atom_index];
        const CellKey base_cell = make_cell_key_d(x_i, y_i, z_i, cell_size);

        thread_local std::vector<Blocker<double>> blockers;
        blockers.clear();
        for (const auto &offset : NEIGHBOR_OFFSETS) {
            const auto found = cells.find({base_cell.x + offset[0], base_cell.y + offset[1], base_cell.z + offset[2]});
            if (found == cells.end()) {
                continue;
            }
            for (int j : found->second) {
                if (static_cast<std::size_t>(j) == atom_index) {
                    continue;
                }
                const double dx = x_i - coords[3 * j];
                const double dy = y_i - coords[3 * j + 1];
                const double dz = z_i - coords[3 * j + 2];
                const double center_sq = (dx * dx) + (dy * dy) + (dz * dz);
                const double max_overlap = radius + radii[j];
                if (center_sq < max_overlap * max_overlap) {
                    blockers.push_back({coords[3 * j], coords[3 * j + 1], coords[3 * j + 2],
                                        radii[j] * radii[j], center_sq});
                }
            }
        }
        sort_closest_first(blockers);

        const auto &unit_points = templates.at(dot_counts[atom_index]);
        auto &kept = accessible[atom_index];
        std::size_t last_blocker = 0;
        for (std::size_t p = 0; p < unit_points.size(); ++p) {
            const double px = x_i + radius * unit_points[p][0];
            const double py = y_i + radius * unit_points[p][1];
            const double pz = z_i + radius * unit_points[p][2];
            if (!point_is_buried(blockers, px, py, pz, last_blocker)) {
                kept.push_back(static_cast<std::uint32_t>(p));
            }
        }
    });

    std::size_t total = 0;
    for (const auto &kept : accessible) {
        total += kept.size();
    }
    out.points.reserve(3 * total);
    out.normals.reserve(3 * total);
    out.weights.reserve(total);
    for (std::size_t atom_index = 0; atom_index < atom_count; ++atom_index) {
        const double radius = radii[atom_index];
        const auto &unit_points = templates.at(dot_counts[atom_index]);
        const double area_per_point =
            (4.0 * PI_D * radius * radius) / static_cast<double>(unit_points.size());
        for (std::uint32_t p : accessible[atom_index]) {
            for (int axis = 0; axis < 3; ++axis) {
                out.points.push_back(coords[3 * atom_index + axis] + radius * unit_points[p][axis]);
                out.normals.push_back(unit_points[p][axis]);
            }
            out.weights.push_back(area_per_point);
        }
    }
    return out;
}

std::vector<std::uint8_t> surface_interface_mask(
    const double *points,
    std::size_t point_count,
    const double *blocker_coords,
    const double *blocker_radii,
    std::size_t blocker_count) {
    std::vector<std::uint8_t> mask(point_count, 0);
    if (point_count == 0 || blocker_count == 0) {
        return mask;
    }
    const double cell_size = *std::max_element(blocker_radii, blocker_radii + blocker_count);
    if (!(cell_size > 0.0)) {
        return mask;  // zero radii cannot contain any point
    }
    const Grid blockers = build_grid(blocker_coords, blocker_count, cell_size);

    for (std::size_t i = 0; i < point_count; ++i) {
        const double px = points[3 * i];
        const double py = points[3 * i + 1];
        const double pz = points[3 * i + 2];
        const CellKey cell = make_cell_key_d(px, py, pz, cell_size);
        bool inside = false;
        for (const auto &offset : NEIGHBOR_OFFSETS) {
            const auto found = blockers.find({cell.x + offset[0], cell.y + offset[1], cell.z + offset[2]});
            if (found == blockers.end()) {
                continue;
            }
            for (int j : found->second) {
                const double dx = px - blocker_coords[3 * j];
                const double dy = py - blocker_coords[3 * j + 1];
                const double dz = pz - blocker_coords[3 * j + 2];
                if ((dx * dx) + (dy * dy) + (dz * dz) < blocker_radii[j] * blocker_radii[j]) {
                    inside = true;
                    break;
                }
            }
            if (inside) {
                break;
            }
        }
        mask[i] = inside ? 1 : 0;
    }
    return mask;
}

SurfaceScores nearest_surface_scores(
    const double *source_points,
    const double *source_normals,
    const double *source_weights,
    std::size_t source_count,
    const double *target_points,
    const double *target_normals,
    std::size_t target_count,
    double search_radius) {
    SurfaceScores out;
    if (source_count == 0 || target_count == 0) {
        return out;
    }
    if (!(search_radius > 0.0)) {
        throw std::runtime_error("search_radius must be greater than zero");
    }
    const double search_radius_sq = search_radius * search_radius;
    const Grid targets = build_grid(target_points, target_count, search_radius);

    // Visit source points grouped by cell, cells in order of first
    // appearance: the output order of the former NumPy implementation.
    std::unordered_map<CellKey, std::size_t, CellKeyHash> bucket_of;
    std::vector<CellKey> bucket_keys;
    std::vector<std::vector<int>> buckets;
    for (std::size_t i = 0; i < source_count; ++i) {
        const CellKey key = make_cell_key_d(
            source_points[3 * i], source_points[3 * i + 1], source_points[3 * i + 2], search_radius);
        const auto inserted = bucket_of.emplace(key, buckets.size());
        if (inserted.second) {
            bucket_keys.push_back(key);
            buckets.emplace_back();
        }
        buckets[inserted.first->second].push_back(static_cast<int>(i));
    }

    std::vector<int> candidates;
    for (std::size_t b = 0; b < buckets.size(); ++b) {
        const CellKey cell = bucket_keys[b];
        candidates.clear();
        for (const auto &offset : NEIGHBOR_OFFSETS) {
            const auto found = targets.find({cell.x + offset[0], cell.y + offset[1], cell.z + offset[2]});
            if (found != targets.end()) {
                candidates.insert(candidates.end(), found->second.begin(), found->second.end());
            }
        }
        if (candidates.empty()) {
            continue;
        }
        for (int i : buckets[b]) {
            const double px = source_points[3 * i];
            const double py = source_points[3 * i + 1];
            const double pz = source_points[3 * i + 2];
            int nearest = -1;
            double nearest_sq = 0.0;
            for (int j : candidates) {
                const double dx = px - target_points[3 * j];
                const double dy = py - target_points[3 * j + 1];
                const double dz = pz - target_points[3 * j + 2];
                const double distance_sq = (dx * dx) + (dy * dy) + (dz * dz);
                if (nearest < 0 || distance_sq < nearest_sq) {  // first minimum wins
                    nearest = j;
                    nearest_sq = distance_sq;
                }
            }
            if (!(nearest_sq <= search_radius_sq)) {
                continue;
            }
            const double score = (source_normals[3 * i] * -target_normals[3 * nearest]) +
                                 (source_normals[3 * i + 1] * -target_normals[3 * nearest + 1]) +
                                 (source_normals[3 * i + 2] * -target_normals[3 * nearest + 2]);
            out.scores.push_back(std::min(1.0, std::max(-1.0, score)));
            out.weights.push_back(source_weights[i]);
            out.distances.push_back(std::sqrt(nearest_sq));
        }
    }
    return out;
}
