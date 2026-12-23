#ifndef GEOM_H
#define GEOM_H

#pragma once
#include <cstring>
#include <iomanip>
#include <string>
#include <sstream>
#include <cmath>
#include <algorithm>
#include <iostream>
#include <array>
#include <vector>
#include <limits>

#include "usalign/Kabsch.h"

namespace {
constexpr float kPi = 3.14159265358979323846f;
constexpr float kNaNf = std::numeric_limits<float>::quiet_NaN();
}

class CrystalPack {

public:

    /** Parse a PDB CRYST1 record. A malformed record leaves the cell unset. */
    void set_CRYST1_pdb(const std::string& line) {
        clear();
        // Columns (1-based): a 7-15, b 16-24, c 25-33, alpha 34-40,
        // beta 41-47, gamma 48-54, space group 56-66, Z 67-70.
        try {
            const float a = std::stof(field(line, 6, 9));
            const float b = std::stof(field(line, 15, 9));
            const float c = std::stof(field(line, 24, 9));
            const float alpha = std::stof(field(line, 33, 7));
            const float beta = std::stof(field(line, 40, 7));
            const float gamma = std::stof(field(line, 47, 7));
            int z = 1;
            try {
                z = std::stoi(field(line, 66, 4));
            } catch (const std::exception&) {
                z = 1;
            }
            set_cell(a, b, c, alpha, beta, gamma, trim(field(line, 55, 11)), z);
        } catch (const std::exception&) {
            clear();
        }
    }

    /** Set the unit cell (lengths in Angstrom, angles in degrees). */
    void set_cell(float a, float b, float c, float alpha, float beta, float gamma,
                  const std::string &space_group = "P 1", int z = 1) {
        len_a_ = a;
        len_b_ = b;
        len_c_ = c;
        alpha_ = alpha;
        beta_ = beta;
        gamma_ = gamma;
        space_group_ = space_group.empty() ? "P 1" : space_group;
        z_ = z > 0 ? z : 1;
    }

    /** True when a complete, finite unit cell is stored. */
    bool has_cell() const {
        for (float v : {len_a_, len_b_, len_c_, alpha_, beta_, gamma_}) {
            if (!std::isfinite(v)) return false;
        }
        return true;
    }

    /** CRYST1 record, or an empty string when no cell is stored. */
    std::string get_pdb_crystal_pack() const {
        if (!has_cell()) {
            return "";
        }
        std::stringstream ss;
        ss << "CRYST1"
           << std::setw(9) << std::setprecision(3) << std::fixed << len_a_
           << std::setw(9) << std::setprecision(3) << std::fixed << len_b_
           << std::setw(9) << std::setprecision(3) << std::fixed << len_c_
           << std::setw(7) << std::setprecision(2) << std::fixed << alpha_
           << std::setw(7) << std::setprecision(2) << std::fixed << beta_
           << std::setw(7) << std::setprecision(2) << std::fixed << gamma_
           << " " << std::left << std::setw(11) << space_group_.substr(0, 11)
           << std::right << std::setw(4) << z_ << "\n";
        return ss.str();
    }

    void clear() {
        len_a_ = len_b_ = len_c_ = alpha_ = beta_ = gamma_ = kNaNf;
        space_group_.clear();
        z_ = 1;
    }

    float a() const { return len_a_; }
    float b() const { return len_b_; }
    float c() const { return len_c_; }
    float alpha() const { return alpha_; }
    float beta() const { return beta_; }
    float gamma() const { return gamma_; }
    int z() const { return z_; }
    const std::string &space_group() const { return space_group_; }

private:

    static std::string field(const std::string &line, size_t pos, size_t len) {
        return pos < line.size() ? line.substr(pos, len) : std::string();
    }

    static std::string trim(const std::string &value) {
        const size_t first = value.find_first_not_of(" \t\r\n");
        if (first == std::string::npos) return "";
        const size_t last = value.find_last_not_of(" \t\r\n");
        return value.substr(first, last - first + 1);
    }

    float len_a_ = kNaNf, len_b_ = kNaNf, len_c_ = kNaNf;
    float alpha_ = kNaNf, beta_ = kNaNf, gamma_ = kNaNf;
    int z_ = 1;
    std::string space_group_;

};


class Transformation {
public:
    void parse_pdb_transformation(const std::string& text) {
        chains.clear();
        matrix.clear();
        std::istringstream iss(text);
        std::string line;

        while (std::getline(iss, line)) {
            if (line.size() >= 42 && line.substr(34, 7) == "CHAINS:") {
                std::string chains_str = line.substr(42);
                std::istringstream chainss(chains_str);
                std::string chain;
                while (std::getline(chainss, chain, ',')) {
                    // Remove leading/trailing whitespace
                    chain.erase(chain.begin(), std::find_if(chain.begin(), chain.end(), [](unsigned char ch) { return !std::isspace(ch); }));
                    chain.erase(std::find_if(chain.rbegin(), chain.rend(), [](unsigned char ch) { return !std::isspace(ch); }).base(), chain.end());
                    if (!chain.empty())
                        chains.push_back(chain);
                }
            } else if (line.size() >= 19 && line.substr(0, 18) == "REMARK 350   BIOMT") {
                std::istringstream vals(line.substr(19));
                std::vector<float> row;
                float val;
                while (vals >> val) {
                    row.push_back(val);
                }
                matrix.push_back(row);
            }
        }
    }
    void print() const {
        std::cout << "Chains: ";
        for (const auto& chain : chains) {
            std::cout << chain << " ";
        }
        std::cout << std::endl;

        std::cout << "Matrix:" << std::endl;
        for (const auto& row : matrix) {
            for (const auto& val : row) {
                std::cout << val << " ";
            }
            std::cout << std::endl;
        }
    }

    void clear() {
        chains.clear();
        matrix.clear();
    }
    void set_chains(const std::vector<std::string> &new_chains) {
        chains = new_chains;
    }
    void add_matrix_row(const std::vector<float> &row) {
        matrix.push_back(row);
    }
    const std::vector<std::vector<float>> &get_matrix() const {
        return matrix;
    }
private:
    std::vector<std::string> chains;
    std::vector<std::vector<float>> matrix;
};

class Symmetry {
public:
    void parse_pdb_symmetry(const std::string& text) {
        matrix.clear();
        std::istringstream iss(text);
        std::string line;
        while (std::getline(iss, line)) {
            if (line.size() >= 19 && line.substr(0, 18) == "REMARK 290   SMTRY") {
                std::istringstream vals(line.substr(19));
                std::vector<float> row;
                float val;
                while (vals >> val) {
                    row.push_back(val);
                }
                matrix.push_back(row);
            }
        }
    }
    void print() const {
        std::cout << "Symmetry Matrix:" << std::endl;
        for (const auto& row : matrix) {
            for (const auto& val : row) {
                std::cout << val << " ";
            }
            std::cout << std::endl;
        }
    }
    void clear() {
        matrix.clear();
    }
private:
    std::vector<std::vector<float>> matrix;
};

inline float calculate_distance(float x1, float y1, float z1, float x2, float y2, float z2){
    return std::sqrt((x1 - x2) * (x1 - x2) + (y1 - y2) * (y1 - y2) + (z1 - z2) * (z1 - z2));
}
inline float calculate_square_distance(float x1, float y1, float z1, float x2, float y2, float z2) {
    return (x1 - x2) * (x1 - x2) + (y1 - y2) * (y1 - y2) + (z1 - z2) * (z1 - z2);
}

inline float atom_dihed_angle(
    const std::array<float, 3> &a,
    const std::array<float, 3> &b,
    const std::array<float, 3> &c,
    const std::array<float, 3> &d) {
    float ab[3] = {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
    float bc[3] = {c[0] - b[0], c[1] - b[1], c[2] - b[2]};
    float cd[3] = {d[0] - c[0], d[1] - c[1], d[2] - c[2]};

    float v1[3] = {
        ab[1] * bc[2] - ab[2] * bc[1],
        ab[2] * bc[0] - ab[0] * bc[2],
        ab[0] * bc[1] - ab[1] * bc[0]
    };
    float v2[3] = {
        cd[1] * bc[2] - cd[2] * bc[1],
        cd[2] * bc[0] - cd[0] * bc[2],
        cd[0] * bc[1] - cd[1] * bc[0]
    };
    float v1_x_v2[3] = {
        v1[1] * v2[2] - v1[2] * v2[1],
        v1[2] * v2[0] - v1[0] * v2[2],
        v1[0] * v2[1] - v1[1] * v2[0]
    };

    float bc_norm = std::sqrt(bc[0] * bc[0] + bc[1] * bc[1] + bc[2] * bc[2]);
    if (bc_norm == 0.0f) {
        return 0.0f;
    }

    float y = (v1_x_v2[0] * bc[0] + v1_x_v2[1] * bc[1] + v1_x_v2[2] * bc[2]) / bc_norm;
    float x = v1[0] * v2[0] + v1[1] * v2[1] + v1[2] * v2[2];
    return std::atan2(y, x) * 180.0f / kPi;
}

// Compute all N-3 consecutive dihedral angles from an ordered (N,3) float array.
// out must point to at least (n-3) floats.  Values are in degrees.
inline void compute_dihedrals(const float* pts, size_t n, float* out) {
    for (size_t i = 0; i + 3 < n; ++i) {
        const float* a = pts + (i + 0) * 3;
        const float* b = pts + (i + 1) * 3;
        const float* c = pts + (i + 2) * 3;
        const float* d = pts + (i + 3) * 3;

        float ab[3] = {a[0]-b[0], a[1]-b[1], a[2]-b[2]};
        float bc[3] = {c[0]-b[0], c[1]-b[1], c[2]-b[2]};
        float cd[3] = {d[0]-c[0], d[1]-c[1], d[2]-c[2]};

        float v1[3] = {ab[1]*bc[2]-ab[2]*bc[1],
                       ab[2]*bc[0]-ab[0]*bc[2],
                       ab[0]*bc[1]-ab[1]*bc[0]};
        float v2[3] = {cd[1]*bc[2]-cd[2]*bc[1],
                       cd[2]*bc[0]-cd[0]*bc[2],
                       cd[0]*bc[1]-cd[1]*bc[0]};

        float bc_n = std::sqrt(bc[0]*bc[0]+bc[1]*bc[1]+bc[2]*bc[2]);
        if (bc_n < 1e-12f) { out[i] = 0.0f; continue; }

        float cross[3] = {v1[1]*v2[2]-v1[2]*v2[1],
                          v1[2]*v2[0]-v1[0]*v2[2],
                          v1[0]*v2[1]-v1[1]*v2[0]};
        float y = (cross[0]*bc[0]+cross[1]*bc[1]+cross[2]*bc[2]) / bc_n;
        float x = v1[0]*v2[0]+v1[1]*v2[1]+v1[2]*v2[2];
        out[i] = std::atan2(y, x) * 180.0f / kPi;
    }
}

inline void distance_matrix(const float* a, size_t n, const float* b, size_t m, float* out) {
    for (size_t i = 0; i < n; ++i) {
        size_t a_offset = i * 3;
        for (size_t j = 0; j < m; ++j) {
            size_t b_offset = j * 3;
            float dx = a[a_offset] - b[b_offset];
            float dy = a[a_offset + 1] - b[b_offset + 1];
            float dz = a[a_offset + 2] - b[b_offset + 2];
            out[i * m + j] = std::sqrt(dx * dx + dy * dy + dz * dz);
        }
    }
}

inline std::vector<std::vector<float>> distance_matrix(
    const std::vector<std::array<float, 3>> &a,
    const std::vector<std::array<float, 3>> &b) {
    std::vector<std::vector<float>> out(a.size(), std::vector<float>(b.size(), 0.0f));
    for (size_t i = 0; i < a.size(); ++i) {
        for (size_t j = 0; j < b.size(); ++j) {
            float dx = a[i][0] - b[j][0];
            float dy = a[i][1] - b[j][1];
            float dz = a[i][2] - b[j][2];
            out[i][j] = std::sqrt(dx * dx + dy * dy + dz * dz);
        }
    }
    return out;
}

// Wrapper function to use Kabsch algorithm with std::vector and std::array
// This maintains compatibility with the existing quaternion_rotate interface
inline std::array<std::array<float, 3>, 3> quaternion_rotate(
    const std::vector<std::array<float, 3>>& X, 
    const std::vector<std::array<float, 3>>& Y) {
    
    if (X.size() != Y.size()) {
        throw std::runtime_error("Input arrays X and Y must have the same length");
    }
    
    size_t n = X.size();
    if (n == 0) {
        // Return identity matrix for empty input
        return {{{{1.0f, 0.0f, 0.0f}}, {{0.0f, 1.0f, 0.0f}}, {{0.0f, 0.0f, 1.0f}}}};
    }
    
    // Allocate memory for Kabsch algorithm
    double **x = new double*[n];
    double **y = new double*[n];
    for (size_t i = 0; i < n; i++) {
        x[i] = new double[3];
        y[i] = new double[3];
        for (int j = 0; j < 3; j++) {
            x[i][j] = static_cast<double>(X[i][j]);
            y[i][j] = static_cast<double>(Y[i][j]);
        }
    }
    
    double rms;
    double t[3];
    double u[3][3];
    
    // Call Kabsch algorithm (mode=1 to calculate rotation matrix only)
    bool success = Kabsch(x, y, static_cast<int>(n), 1, &rms, t, u);
    
    // Clean up memory
    for (size_t i = 0; i < n; i++) {
        delete[] x[i];
        delete[] y[i];
    }
    delete[] x;
    delete[] y;
    
    if (!success) {
        // Return identity matrix if Kabsch fails
        return {{{{1.0f, 0.0f, 0.0f}}, {{0.0f, 1.0f, 0.0f}}, {{0.0f, 0.0f, 1.0f}}}};
    }
    
    // Convert double matrix to float array
    std::array<std::array<float, 3>, 3> rotation_matrix;
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            rotation_matrix[i][j] = static_cast<float>(u[i][j]);
        }
    }
    
    return rotation_matrix;
}

#endif // GEOM_H