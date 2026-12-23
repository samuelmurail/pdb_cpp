// GRO (GROMACS) format reader/writer for pdb_cpp
//
// GRO format reference:
//   https://manual.gromacs.org/documentation/current/reference-manual/file-formats.html#gro
//
// Fixed-width columns:
//   %5d  residue number
//   %-5s  residue name
//   %5s  atom name (right-justified)
//   %5d  atom number
//   %8.3f %8.3f %8.3f  x, y, z  (nanometres)
//   [%8.4f %8.4f %8.4f]  vx, vy, vz (optional, nm/ps)
//
// Last line of each frame: box vectors (3 or 9 values, nanometres)
//
// Coordinates are stored internally in Ångströms (1 nm = 10 Å).

#include <cmath>
#include <cctype>
#include <cstring>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <vector>

#include "../Model.h"

static const double kGroPi = 3.14159265358979323846;
#include "../Coor.h"

using namespace std;

namespace {

string gro_trim(const string& value) {
    size_t start = value.find_first_not_of(' ');
    if (start == string::npos) return "";
    size_t end = value.find_last_not_of(' ');
    return value.substr(start, end - start + 1);
}

// Derive element symbol from atom name (heuristic: first letter that isn't a digit)
string gro_derive_element(const string& atom_name) {
    if (atom_name.empty()) return "";
    // Skip leading digits
    size_t pos = 0;
    while (pos < atom_name.size() && isdigit(static_cast<unsigned char>(atom_name[pos]))) ++pos;
    if (pos >= atom_name.size()) return "";
    if (pos + 1 < atom_name.size() && islower(static_cast<unsigned char>(atom_name[pos + 1]))) {
        return atom_name.substr(pos, 2);
    }
    return string(1, atom_name[pos]);
}

} // anonymous namespace

// ---------------------------------------------------------------------------
// GRO reader
// ---------------------------------------------------------------------------

Coor GRO_parse(const string& filename) {

    Coor coor;
    coor.clear();

    ifstream file(filename);
    if (!file) {
        cerr << "Error: cannot open file " << filename << endl;
        return coor;
    }

    string line;
    int num_atoms = 0;
    int line_index = 0;      // position within current frame (0 = title, 1 = count, 2..count+1 = atoms, count+2 = box)
    int uniq_resid = -1;
    int old_resid = -99999999;
    string old_rname;

    Model model;
    model.clear();

    while (getline(file, line)) {
        if (line_index == 0) {
            // Title line — skip
            ++line_index;
            continue;
        }
        if (line_index == 1) {
            // Atom count
            num_atoms = stoi(gro_trim(line));
            ++line_index;
            continue;
        }
        if (line_index >= 2 && line_index < 2 + num_atoms) {
            // Atom line
            // Columns (0-indexed):  0-4 resid,  5-9 resname,  10-14 atom name,  15-19 atom number,
            //                       20-27 x,  28-35 y,  36-43 z   (nm)

            int resid    = stoi(line.substr(0, 5));
            string rname = gro_trim(line.substr(5, 5));
            string aname = gro_trim(line.substr(10, 5));
            int atom_num = stoi(gro_trim(line.substr(15, 5)));
            float x = stof(line.substr(20, 8)) * 10.0f;  // nm → Å
            float y = stof(line.substr(28, 8)) * 10.0f;
            float z = stof(line.substr(36, 8)) * 10.0f;

            // GRO has no chain column: also split on residue-name changes
            // (e.g. consecutive molecules that reuse the same number).
            if (resid != old_resid || rname != old_rname) {
                ++uniq_resid;
                old_resid = resid;
                old_rname = rname;
            }

            // Build arrays
            array<char, 5> name_array{};
            for (size_t i = 0; i < aname.size() && i < 4; ++i) name_array[i] = aname[i];
            name_array[min(aname.size(), (size_t)4)] = '\0';

            array<char, 5> resname_array{};
            for (size_t i = 0; i < rname.size() && i < 4; ++i) resname_array[i] = rname[i];
            resname_array[min(rname.size(), (size_t)4)] = '\0';

            array<char, 2> chain_array   = {'?', '\0'};  // GRO has no chain ID
            array<char, 2> alterloc      = {' ', '\0'};
            array<char, 2> insertres     = {' ', '\0'};

            // Derive element
            string elem_str = gro_derive_element(aname);
            array<char, 5> elem{};
            for (size_t i = 0; i < elem_str.size() && i < 4; ++i) elem[i] = elem_str[i];
            elem[elem_str.size()] = '\0';

            model.addAtom(
                atom_num,
                name_array,
                resname_array,
                resid,
                chain_array,
                x, y, z,
                0.0f,     // occ (not in GRO)
                0.0f,     // beta (not in GRO)
                alterloc,
                elem,
                insertres,
                false,    // field = ATOM
                uniq_resid
            );

            ++line_index;
            continue;
        }
        if (line_index == 2 + num_atoms) {
            // Box line: v1x v2y v3z [v1y v1z v2x v2z v3x v3y], in nm.
            istringstream iss(line);
            vector<double> box;
            double value;
            while (iss >> value) box.push_back(value);
            if (box.size() == 3 || box.size() == 9) {
                double v1[3] = {box[0], 0.0, 0.0};
                double v2[3] = {0.0, box[1], 0.0};
                double v3[3] = {0.0, 0.0, box[2]};
                if (box.size() == 9) {
                    v1[1] = box[3]; v1[2] = box[4];
                    v2[0] = box[5]; v2[2] = box[6];
                    v3[0] = box[7]; v3[1] = box[8];
                }
                auto norm = [](const double *v) { return sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]); };
                auto angle = [&](const double *u, const double *v) {
                    const double nu = norm(u), nv = norm(v);
                    if (nu == 0.0 || nv == 0.0) return 90.0;
                    double cosine = (u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / (nu * nv);
                    cosine = max(-1.0, min(1.0, cosine));
                    return acos(cosine) * 180.0 / kGroPi;
                };
                const double a = norm(v1), b = norm(v2), c = norm(v3);
                if (a > 0.0 && b > 0.0 && c > 0.0) {
                    coor.crystal_pack.set_cell(
                        static_cast<float>(a * 10.0), static_cast<float>(b * 10.0), static_cast<float>(c * 10.0),
                        static_cast<float>(angle(v2, v3)), static_cast<float>(angle(v1, v3)),
                        static_cast<float>(angle(v1, v2)));
                }
            }

            // Save current model
            if (model.size() > 0) {
                coor.add_Model(model);
                model.clear();
                uniq_resid = -1;
                old_resid = -99999999;
                old_rname.clear();
            }

            // Reset for next frame
            line_index = 0;
            continue;
        }
        ++line_index;
    }
    // In case file ends without a box line
    if (model.size() > 0) {
        coor.add_Model(model);
    }
    return coor;
}

// ---------------------------------------------------------------------------
// GRO writer
// ---------------------------------------------------------------------------

static string get_gro_string(const Coor& coor) {
    ostringstream oss;

    for (size_t model_index = 0; model_index < coor.model_size(); ++model_index) {
        const Model& model = coor.get_Models(model_index);
        oss << "Created with pdb_cpp\n";
        oss << setw(5) << model.size() << "\n";

        for (size_t i = 0; i < model.size(); ++i) {
            int resid = model.get_resid()[i];
            // GRO resid wraps at 99999
            if (resid > 99999) resid %= 100000;
            int atom_num = model.get_num()[i];
            if (atom_num > 99999) atom_num %= 100000;

            // Residue name (left-justified, 5 chars)
            string rname(model.get_resname()[i].data());
            // Atom name (right-justified, 5 chars)
            string aname(model.get_name()[i].data());

            oss << setw(5) << resid
                << left << setw(5) << rname
                << right << setw(5) << aname
                << setw(5) << atom_num
                << setw(8) << fixed << setprecision(3) << model.get_x()[i] / 10.0f  // Å → nm
                << setw(8) << fixed << setprecision(3) << model.get_y()[i] / 10.0f
                << setw(8) << fixed << setprecision(3) << model.get_z()[i] / 10.0f
                << "\n";
        }

        // Box line built from the unit cell (zeros when there is none).
        const CrystalPack &cell = coor.crystal_pack;
        if (cell.has_cell()) {
            const double deg = kGroPi / 180.0;
            const double a = cell.a() / 10.0, b = cell.b() / 10.0, c = cell.c() / 10.0;  // Å → nm
            const double cos_alpha = cos(cell.alpha() * deg);
            const double cos_beta = cos(cell.beta() * deg);
            const double cos_gamma = cos(cell.gamma() * deg);
            const double sin_gamma = sin(cell.gamma() * deg);
            const double v2x = b * cos_gamma, v2y = b * sin_gamma;
            const double v3x = c * cos_beta;
            const double v3y = sin_gamma != 0.0 ? c * (cos_alpha - cos_beta * cos_gamma) / sin_gamma : 0.0;
            const double v3z = sqrt(max(0.0, c * c - v3x * v3x - v3y * v3y));
            auto clean = [](double v) { return fabs(v) < 5e-6 ? 0.0 : v; };
            oss << setw(10) << fixed << setprecision(5) << a
                << setw(10) << fixed << setprecision(5) << clean(v2y)
                << setw(10) << fixed << setprecision(5) << clean(v3z);
            if (clean(v2x) != 0.0 || clean(v3x) != 0.0 || clean(v3y) != 0.0) {
                oss << setw(10) << fixed << setprecision(5) << 0.0     // v1y
                    << setw(10) << fixed << setprecision(5) << 0.0     // v1z
                    << setw(10) << fixed << setprecision(5) << clean(v2x)
                    << setw(10) << fixed << setprecision(5) << 0.0     // v2z
                    << setw(10) << fixed << setprecision(5) << clean(v3x)
                    << setw(10) << fixed << setprecision(5) << clean(v3y);
            }
            oss << "\n";
        } else {
            oss << "   0.00000   0.00000   0.00000\n";
        }
    }
    return oss.str();
}

bool GRO_write(const Coor& coor, const string& filename) {
    ofstream file(filename);
    if (!file) {
        cerr << "Error: cannot open file " << filename << endl;
        return false;
    }
    file << get_gro_string(coor);
    return true;
}
