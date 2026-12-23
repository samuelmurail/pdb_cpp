#include <string.h>
#include <stdlib.h>
#include <ctype.h>
#include <math.h>

#include <vector>
#include <string>
#include <array>
#include <map>
#include <iostream>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <memory>
#include <algorithm>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <limits>
#include <numeric>
#include <cmath>

#include "align.h"
#include "seq_align.h"
#include "Coor.h"
#include "geom.h"

#include <chrono>
using namespace std::chrono;

using namespace std;

// Throw std::out_of_range (IndexError in Python) for atom indices that do
// not exist in a model, instead of reading out of bounds.
static void check_atom_indices(const vector<int> &indices, size_t atom_num, const char *label) {
    for (int idx : indices) {
        if (idx < 0 || static_cast<size_t>(idx) >= atom_num) {
            throw out_of_range(string("Atom index ") + to_string(idx) + " out of range for " +
                               label + " structure with " + to_string(atom_num) + " atoms");
        }
    }
}


// Keep the alignment logic explicit here so chain mapping, scoring, and RMSD
// behavior remain easy to inspect next to the Python-facing wrappers.

// #define MATRIX_SIZE 23
// const std::string DEFAULT_MATRIX_FILE = "./data/blosum62.txt";

// const std::unordered_map<char, std::unordered_map<char, int>> BLOSUM62 = {
//     {'A', {{'A', 4}, {'R', -1}, {'N', -2}, {'D', -2}, {'C', 0}, {'Q', -1}, {'E', -1}, {'G', 0}, {'H', -2}, {'I', -1}, {'L', -1}, {'K', -1}, {'M', -1}, {'F', -2}, {'P', -1}, {'S', 1}, {'T', 0}, {'W', -3}, {'Y', -2}, {'V', 0}}},
//     {'R', {{'A', -1}, {'R', 5}, {'N', 0}, {'D', -2}, {'C', -3}, {'Q', 1}, {'E', 0}, {'G', -2}, {'H', 0}, {'I', -3}, {'L', -2}, {'K', 2}, {'M', -1}, {'F', -3}, {'P', -2}, {'S', -1}, {'T', -1}, {'W', -3}, {'Y', -2}, {'V', -3}}},
//     {'N', {{'A', -2}, {'R', 0}, {'N', 6}, {'D', 1}, {'C', -3}, {'Q', 0}, {'E', 0}, {'G', 0}, {'H', 1}, {'I', -3}, {'L', -3}, {'K', 0}, {'M', -2}, {'F', -3}, {'P', -2}, {'S', 1}, {'T', 0}, {'W', -4}, {'Y', -2}, {'V', -3}}},
//     {'D', {{'A', -2}, {'R', -2}, {'N', 1}, {'D', 6}, {'C', -3}, {'Q', 0}, {'E', 2}, {'G', -1}, {'H', -1}, {'I', -3}, {'L', -4}, {'K', -1}, {'M', -3}, {'F', -3}, {'P', -1}, {'S', 0}, {'T', -1}, {'W', -4}, {'Y', -3}, {'V', -3}}},
//     {'C', {{'A', 0}, {'R', -3}, {'N', -3}, {'D', -3}, {'C', 9}, {'Q', -3}, {'E', -4}, {'G', -3}, {'H', -3}, {'I', -1}, {'L', -1}, {'K', -3}, {'M', -1}, {'F', -2}, {'P', -3}, {'S', -1}, {'T', -1}, {'W', -2}, {'Y', -2}, {'V', -1}}},
//     {'Q', {{'A', -1}, {'R', 1}, {'N', 0}, {'D', 0}, {'C', -3}, {'Q', 5}, {'E', 2}, {'G', -2}, {'H', 0}, {'I', -3}, {'L', -2}, {'K', 1}, {'M', 0}, {'F', -3}, {'P', -1}, {'S', 0}, {'T', -1}, {'W', -2}, {'Y', -1}, {'V', -2}}},
//     {'E', {{'A', -1}, {'R', 0}, {'N', 0}, {'D', 2}, {'C', -4}, {'Q', 2}, {'E', 5}, {'G', -2}, {'H', 0}, {'I', -3}, {'L', -3}, {'K', 1}, {'M', -2}, {'F', -3}, {'P', -1}, {'S', 0}, {'T', -1}, {'W', -3}, {'Y', -2}, {'V', -2}}},
//     {'G', {{'A', 0}, {'R', -2}, {'N', 0}, {'D', -1}, {'C', -3}, {'Q', -2}, {'E', -2}, {'G', 6}, {'H', -2}, {'I', -4}, {'L', -4}, {'K', -2}, {'M', -3}, {'F', -3}, {'P', -2}, {'S', 0}, {'T', -2}, {'W', -2}, {'Y', -3}, {'V', -3}}},
//     {'H', {{'A', -2}, {'R', 0}, {'N', 1}, {'D', -1}, {'C', -3}, {'Q', 0}, {'E', 0}, {'G', -2}, {'H', 8}, {'I', -3}, {'L', -3}, {'K', -1}, {'M', -2}, {'F', -1}, {'P', -2}, {'S', -1}, {'T', -2}, {'W', -2}, {'Y', 2}, {'V', -3}}},
//     {'I', {{'A', -1}, {'R', -3}, {'N', -3}, {'D', -3}, {'C', -1}, {'Q', -3}, {'E', -3}, {'G', -4}, {'H', -3}, {'I', 4}, {'L', 2}, {'K', -3}, {'M', 1}, {'F', 0}, {'P', -3}, {'S', -2}, {'T', -1}, {'W', -3}, {'Y', -1}, {'V', 3}}},
//     {'L', {{'A', -1}, {'R', -2}, {'N', -3}, {'D', -4}, {'C', -1}, {'Q', -2}, {'E', -3}, {'G', -4}, {'H', -3}, {'I', 2}, {'L', 4}, {'K', -2}, {'M', 2}, {'F', 0}, {'P', -3}, {'S', -2}, {'T', -1}, {'W', -2}, {'Y', -1}, {'V', 1}}},
//     {'K', {{'A', -1}, {'R', 2}, {'N', 0}, {'D', -1}, {'C', -3}, {'Q', 1}, {'E', 1}, {'G', -2}, {'H', -1}, {'I', -3}, {'L', -2}, {'K', 5}, {'M', -1}, {'F', -3}, {'P', -1}, {'S', 0}, {'T', -1}, {'W', -3}, {'Y', -2}, {'V', -2}}},
//     {'M', {{'A', -1}, {'R', -1}, {'N', -2}, {'D', -3}, {'C', -1}, {'Q', 0}, {'E', -2}, {'G', -3}, {'H', -2}, {'I', 1}, {'L', 2}, {'K', -1}, {'M', 5}, {'F', 0}, {'P', -2}, {'S', -1}, {'T', -1}, {'W', -1}, {'Y', -1}, {'V', 1}}},
//     {'F', {{'A', -2}, {'R', -3}, {'N', -3}, {'D', -3}, {'C', -2}, {'Q', -3}, {'E', -3}, {'G', -3}, {'H', -1}, {'I', 0}, {'L', 0}, {'K', -3}, {'M', 0}, {'F', 6}, {'P', -4}, {'S', -2}, {'T', -2}, {'W', 1}, {'Y', 3}, {'V', -1}}},
//     {'P', {{'A', -1}, {'R', -2}, {'N', -2}, {'D', -1}, {'C', -3}, {'Q', -1}, {'E', -1}, {'G', -2}, {'H', -2}, {'I', -3}, {'L', -3}, {'K', -1}, {'M', -2}, {'F', -4}, {'P', 7}, {'S', -1}, {'T', -1}, {'W', -4}, {'Y', -3}, {'V', -2}}},
//     {'S', {{'A', 1}, {'R', -1}, {'N', 1}, {'D', 0}, {'C', -1}, {'Q', 0}, {'E', 0}, {'G', 0}, {'H', -1}, {'I', -2}, {'L', -2}, {'K', 0}, {'M', -1}, {'F', -2}, {'P', -1}, {'S', 4}, {'T', 1}, {'W', -3}, {'Y', -2}, {'V', -2}}},
//     {'T', {{'A', 0}, {'R', -1}, {'N', 0}, {'D', -1}, {'C', -1}, {'Q', -1}, {'E', -1}, {'G', -2}, {'H', -2}, {'I', -1}, {'L', -1}, {'K', -1}, {'M', -1}, {'F', -2}, {'P', -1}, {'S', 1}, {'T', 5}, {'W', -2}, {'Y', -2}, {'V', 0}}},
//     {'W', {{'A', -3}, {'R', -3}, {'N', -4}, {'D', -4}, {'C', -2}, {'Q', -2}, {'E', -3}, {'G', -2}, {'H', -2}, {'I', -3}, {'L', -2}, {'K', -3}, {'M', -1}, {'F', 1}, {'P', -4}, {'S', -3}, {'T', -2}, {'W', 11}, {'Y', 2}, {'V', -3}}},
//     {'Y', {{'A', -2}, {'R', -2}, {'N', -2}, {'D', -3}, {'C', -2}, {'Q', -1}, {'E', -2}, {'G', -3}, {'H', 2}, {'I', -1}, {'L', -1}, {'K', -2}, {'M', -1}, {'F', 3}, {'P', -3}, {'S', -2}, {'T', -2}, {'W', 2}, {'Y', 7}, {'V', -1}}},
//     {'V', {{'A', 0}, {'R', -3}, {'N', -3}, {'D', -3}, {'C', -1}, {'Q', -2}, {'E', -2}, {'G', -3}, {'H', -3}, {'I', 3}, {'L', 1}, {'K', -2}, {'M', 1}, {'F', -1}, {'P', -2}, {'S', -2}, {'T', 0}, {'W', -3}, {'Y', -1}, {'V', 4}}}
// };

// void print_alignment(Alignment &alignment)
// {
//     int align_len = alignment.seq1.size();
//     int align_len2 = alignment.seq2.size();

//     if (align_len != align_len2){
//         throw std::runtime_error("Alignment length mismatch");
//     }

//     int line_len = 80;
//     cout << "Alignment score:" << alignment.score << endl;

//     for (int line = 0; line < (align_len / line_len) + 1; line++){
//         for (int i = line * line_len; (i < (line + 1) * line_len) && (i < align_len); i++){
//             cout << alignment.seq1[i];
//         }
//         printf("\n");
//         for (int i = line * line_len; (i < (line + 1) * line_len) && (i < align_len); i++){
//             cout << ((alignment.seq1[i] == alignment.seq2[i]) ? '*' : ' ');
//         }
//         printf("\n");
//         for (int i = line * line_len; (i < (line + 1) * line_len) && (i < align_len); i++){
//             cout << alignment.seq2[i];
//         }
//         cout << endl;
//     }
//     return;
// }

// void check_seq(const std::string &seq){
//     for (size_t i = 0; i < seq.size(); ++i){
//         if ((seq[i] < 'A' || seq[i] > 'Z') && seq[i] != '-'){
//             throw std::invalid_argument("Invalid character '" + std::string(1, seq[i]) + "' at position " + std::to_string(i) + " in sequence: " + seq);
//         }
//     }
// }

// std::unordered_map<char, std::unordered_map<char, int>> read_blosum(const std::string &file_path)
// {
//     std::ifstream file(file_path);
//     if (!file.is_open()) {
//         throw std::runtime_error("Failed to open file: " + file_path);
//     }

//     std::unordered_map<char, std::unordered_map<char, int>> blosum_matrix;
//     std::vector<char> amino_acids;
//     std::string line;

//     // Read the file line by line
//     while (std::getline(file, line)) {
//         // Skip comment lines or empty lines
//         if (line.empty() || line[0] == '#') {
//             continue;
//         }

//         std::istringstream iss(line);

//         // If this is the header line (amino acid labels), populate `amino_acids`
//         if (line[0] == ' ' && amino_acids.empty()) {
//             char aa;
//             while (iss >> aa) {
//                 if (aa != 'X')
//                     amino_acids.push_back(aa);
//             }
//             continue;
//         }

//         // Parse the matrix rows
//         char row_label;
//         iss >> row_label; // First column is the row label (amino acid)

//         if (row_label == 'X') {
//             continue; // Skip the 'X' row if present
//         }

//         std::unordered_map<char, int> row_values;
//         for (size_t i = 0; i < amino_acids.size(); ++i) {
//             int score;
//             iss >> score;
//             row_values[amino_acids[i]] = score;
//         }

//         blosum_matrix[row_label] = row_values;
//     }

//     return blosum_matrix;
// }

// int getScore(char a, char b, std::unordered_map<char, std::unordered_map<char, int>> blosum62)
// {
//     if (blosum62.find(a) != blosum62.end() && blosum62[a].find(b) != blosum62[a].end()) {
//         return blosum62[a][b];
//     }
//     // cout << "Warning: Unknown characters '" << a << "' and '" << b << "' in BLOSUM matrix. Returning default penalty." << std::endl;
//     return -4; // Default penalty for unknown characters
// }

// std::string removeGaps(const std::string &seq)
// {
//     std::string result = "";
//     for (char c : seq) {
//         if (c != '-') {
//             result += c;
//         }
//     }
//     return result;
// }

// Alignment sequence_align(const string seq1, const string seq2, const string matrix_file, int gapCost, int gapExtension)
// {

//     // Remove gaps from input sequences
//     std::string seq1_nogap = removeGaps(seq1);
//     std::string seq2_nogap = removeGaps(seq2);

//     int len1 = seq1_nogap.length();
//     int len2 = seq2_nogap.length();

//     // Initialize the matrix
//     std::vector<std::vector<int>> matrix(len1 + 1, std::vector<int>(len2 + 1, 0));
//     std::vector<bool> prev_line(len2 + 1, false);

//     std::unordered_map<char, std::unordered_map<char, int>> blosum62;
//     if (matrix_file.empty()) {
//         blosum62 = BLOSUM62;
//         cout << "Using default BLOSUM62 matrix." << std::endl;
//     } else {
//         blosum62 = read_blosum(matrix_file);
//     }

//     // // Print blosum62 for debugging:
//     // cout << "Loading BLOSUM62 matrix from: " << matrix_file << endl;
//     // cout << "BLOSUM62 matrix loaded successfully." << endl;
//     // // Print the BLOSUM62 matrix
//     // cout << "BLOSUM62 matrix:" << endl;
//     // for (const auto& row : blosum62) {
//     //     cout << row.first << ": ";
//     //     for (const auto& col : row.second) {
//     //         cout << col.first << "=" << col.second << " ";
//     //     }
//     //     cout << endl;
//     // }

//     // Fill the matrix
//     for (int i = 0; i < len1; i++) {
//         bool prev = false; // insertion matrix[i, j - 1]
//         for (int j = 0; j < len2; j++) {
//             int choices[3];

//             // Match/Mismatch
//             choices[0] = matrix[i][j] + getScore(seq1_nogap[i], seq2_nogap[j], blosum62);

//             // Delete (gap in seq2)
//             choices[1] = matrix[i][j + 1] + (prev ? gapExtension : gapCost);

//             // Insert (gap in seq1)
//             choices[2] = matrix[i + 1][j] + (prev_line[j + 1] ? gapExtension : gapCost);

//             // Find maximum
//             int max_index = 0;
//             for (int k = 1; k < 3; k++) {
//                 if (choices[k] >= choices[max_index]) {
//                     max_index = k;
//                 }
//             }

//             matrix[i + 1][j + 1] = choices[max_index];
//             prev_line[j + 1] = false;
//             prev = false;

//             if (max_index == 1) {
//                 prev = true;
//             }
//             else if (max_index == 2) {
//                 prev_line[j + 1] = true;
//             }
//         }
//     }

//     // cout << "Matrix filled successfully." << endl;
//     // // Print the matrix for debugging
//     // for (int i = 0; i <= len1; i++) {
//     //     for (int j = 0; j <= len2; j++) {
//     //         cout << matrix[i][j] << " ";
//     //     }
//     //     cout << endl;
//     // }

//     // Find the maximum score (local alignment characteristic)
//     int min_seq = std::min(len1, len2);
//     int min_i = min_seq, min_j = min_seq;
//     int max_score = matrix[min_seq][min_seq];

//     for (int i = min_seq; i <= len1; i++) {
//         for (int j = min_seq; j <= len2; j++) {
//             if (matrix[i][j] > max_score) {
//                 max_score = matrix[i][j];
//                 min_i = i;
//                 min_j = j;
//             }
//         }
//     }

//     int i = min_i;
//     int j = min_j;

//     // Traceback and compute the alignment
//     std::string align1 = "";
//     std::string align2 = "";

//     // Handle trailing sequences
//     if (i != len1) {
//         align2 = std::string(len1 - i, '-');
//     }

//     if (j != len2) {
//         align1 = std::string(len2 - j, '-');
//     }

//     align1 += seq1_nogap.substr(i);
//     align2 += seq2_nogap.substr(j);

//     // Traceback through the matrix
//     while (i != 0 && j != 0) {
//         if (matrix[i][j] == matrix[i - 1][j - 1] + getScore(seq1_nogap[i - 1], seq2_nogap[j - 1], blosum62)) {
//             align1 = seq1_nogap[i - 1] + align1;
//             align2 = seq2_nogap[j - 1] + align2;
//             i--;
//             j--;
//         } else if (matrix[i][j] == matrix[i - 1][j] + gapCost) {
//             align1 = seq1_nogap[i - 1] + align1;
//             align2 = "-" + align2;
//             i--;
//         } else if (matrix[i][j] == matrix[i][j - 1] + gapCost) {
//             align1 = "-" + align1;
//             align2 = seq2_nogap[j - 1] + align2;
//             j--;
//         } else if (matrix[i][j] == matrix[i - 1][j] + gapExtension) {
//             align1 = seq1_nogap[i - 1] + align1;
//             align2 = "-" + align2;
//             i--;
//         } else if (matrix[i][j] == matrix[i][j - 1] + gapExtension) {
//             align1 = "-" + align1;
//             align2 = seq2_nogap[j - 1] + align2;
//             j--;
//         } else {
//             std::cerr << "Error in traceback" << std::endl;
//             break;
//         }
//     }

//     // Handle remaining prefixes
//     align1 = seq1_nogap.substr(0, i) + align1;
//     align2 = seq2_nogap.substr(0, j) + align2;

//     if (i != 0) {
//         align2 = std::string(i, '-') + align2;
//     }
//     else if (j != 0) {
//         align1 = std::string(j, '-') + align1;
//     }

//     // Verify alignment lengths match
//     assert(align1.length() == align2.length());

//     Alignment alignment;
//     alignment.seq1 = align1;
//     alignment.seq2 = align2;
//     alignment.score = max_score;

//     return alignment;
// }


// void test(string seq_1, string seq_2)
// {

//     printf("Test\n");

//     // Alignment alignment;

//     Alignment alignment = sequence_align(seq_1, seq_2, "<matrix-file>", -11, -1);
//     // printf ("Alignment:\n%s:\n%s:\n", alignment->seq1, alignment->seq2);

//     print_alignment(alignment);
// }


pair<vector<int>, vector<int>> get_common_atoms(
    const Coor &coor_1,
    const Coor &coor_2,
    const vector<string> &chain_1,
    const vector<string> &chain_2,
    const vector<string> &back_names,
    const string &matrix_file,
    bool identical_only
) {
    /**
     * Get atom selection in common for two Coor objects based on sequence alignment.
     *
     * Parameters:
     * - coor_1: First coordinate object
     * - coor_2: Second coordinate object
     * - chain_1: List of chains to consider in the first coordinate
     * - chain_2: List of chains to consider in the second coordinate
     * - back_names: List of backbone atom names
     * - identical_only: keep only aligned residues with identical one-letter
     *   codes (as DockQ does); otherwise all aligned residue pairs are kept
     *
     * Returns:
     * - pair of vectors containing indices for coor_1 and coor_2 respectively
     */

    //const vector<string> chain_1= {"A"};
    // const vector<string> chain_2= {"A"};
    // const vector<string> back_names= {"C", "N", "O", "CA"};
    //const string matrix_file="";


    // Helper function to join strings with spaces
    auto join_strings = [](const vector<string> &strings) -> string {
        if (strings.empty())
            return "";
        ostringstream oss;
        for (size_t i = 0; i < strings.size(); ++i) {
            if (i > 0)
                oss << " ";
            oss << strings[i];
        }
        return oss.str();
    };

    // Build selection strings
    string chain_1_str = join_strings(chain_1);
    string chain_2_str = join_strings(chain_2);
    string back_names_str = join_strings(back_names);

    const bool has_ca = find(back_names.begin(), back_names.end(), "CA") != back_names.end();
    const bool has_nucleic_backbone =
        find(back_names.begin(), back_names.end(), "P") != back_names.end() ||
        find(back_names.begin(), back_names.end(), "C4'") != back_names.end();
    bool nucleic_1 = has_nucleic_backbone && !has_ca;
    bool nucleic_2 = nucleic_1;
    bool protein_1 = has_ca && !has_nucleic_backbone;
    bool protein_2 = protein_1;

    if (!nucleic_1 && !protein_1) {
        nucleic_1 = coor_1.select_atoms(
            "chain " + chain_1_str + " and nucleic").size() > 0;
        nucleic_2 = coor_2.select_atoms(
            "chain " + chain_2_str + " and nucleic").size() > 0;
        protein_1 = !nucleic_1;
        protein_2 = !nucleic_2;
    }

    if ((nucleic_1 && !nucleic_2) || (nucleic_2 && !nucleic_1) ||
        (protein_1 && !protein_2) || (protein_2 && !protein_1)) {
        throw runtime_error("Cannot align protein and nucleic-acid chains together");
    }
    if (!nucleic_1 && !protein_1) {
        throw runtime_error("No protein or nucleic-acid chains selected");
    }

    const string polymer_selector = nucleic_1 ? "nucleic" : "protein";
    string selection_1 = "chain " + chain_1_str +
                              " and " + polymer_selector + " and name " + back_names_str +
                              " and not altloc B C D E F";
    string selection_2 = "chain " + chain_2_str +
                              " and " + polymer_selector + " and name " + back_names_str +
                              " and not altloc B C D E F";

    // Select backbone atoms
    Coor coor_1_back = coor_1.select_atoms(selection_1);
    Coor coor_2_back = coor_2.select_atoms(selection_2);

    unordered_map<string, string> sel_1_seq = nucleic_1
        ? coor_1_back.get_aa_na_seq(false)
        : coor_1_back.get_aa_seq(false);
    unordered_map<string, string> sel_2_seq = nucleic_2
        ? coor_2_back.get_aa_na_seq(false)
        : coor_2_back.get_aa_seq(false);

    // cout << "Selected sequences for Coor 1: " << endl;
    // for (const auto &seq : sel_1_seq) {
    //     cout << seq << endl;
    // }
    // cout << "Selected sequences for Coor 2: " << endl;
    // for (const auto &seq : sel_2_seq) {
    //     cout << seq << endl;
    // }

    // Get indices
    vector<int> sel_index_1 = coor_1.get_index_select(selection_1);
    vector<int> sel_index_2 = coor_2.get_index_select(selection_2);

    if (nucleic_1) {
        struct NucleicResidue {
            string code;
            unordered_map<string, int> atoms;
        };

        auto residue_code = [](const array<char, 5> &resname_array) {
            string resname(
                resname_array.data(),
                strnlen(resname_array.data(), resname_array.size()));
            if (resname == "DA" || resname == "A") return string("A");
            if (resname == "DC" || resname == "C") return string("C");
            if (resname == "DG" || resname == "G") return string("G");
            if (resname == "DT" || resname == "T") return string("T");
            if (resname == "U") return string("U");
            return string("X");
        };

        auto collect_residues = [&](const Coor &coor, const vector<int> &selected,
                                    const vector<string> &chains) {
            unordered_set<int> selected_atoms(selected.begin(), selected.end());
            unordered_map<string, vector<NucleicResidue>> by_chain;
            Model model = coor.get_Models(0);
            const auto &residue_array = model.get_uniqresid();
            const auto &name_array = model.get_name();
            const auto &resname_array = model.get_resname();

            unordered_set<string> requested(chains.begin(), chains.end());
            unordered_map<string, unordered_map<int, size_t>> residue_positions;
            for (size_t atom_index = 0; atom_index < model.size(); ++atom_index) {
                if (!selected_atoms.count(static_cast<int>(atom_index))) continue;
                string chain = model.get_chain_id(atom_index);
                if (!requested.count(chain)) continue;
                auto &residues = by_chain[chain];
                int residue_id = residue_array[atom_index];
                auto position = residue_positions[chain].find(residue_id);
                if (position == residue_positions[chain].end()) {
                    residue_positions[chain][residue_id] = residues.size();
                    residues.push_back({residue_code(resname_array[atom_index]), {}});
                    position = residue_positions[chain].find(residue_id);
                }
                string atom_name(
                    name_array[atom_index].data(),
                    strnlen(name_array[atom_index].data(), name_array[atom_index].size()));
                residues[position->second].atoms[atom_name] = static_cast<int>(atom_index);
            }
            return by_chain;
        };

        auto residues_1 = collect_residues(coor_1, sel_index_1, chain_1);
        auto residues_2 = collect_residues(coor_2, sel_index_2, chain_2);
        vector<NucleicResidue> ordered_1;
        vector<NucleicResidue> ordered_2;
        for (const auto &chain : chain_1) {
            ordered_1.insert(ordered_1.end(), residues_1[chain].begin(), residues_1[chain].end());
        }
        for (const auto &chain : chain_2) {
            ordered_2.insert(ordered_2.end(), residues_2[chain].begin(), residues_2[chain].end());
        }

        string seq_1;
        string seq_2;
        for (const auto &residue : ordered_1) seq_1 += residue.code;
        for (const auto &residue : ordered_2) seq_2 += residue.code;
        Alignment_cpp *alignment = sequence_align_nucleic(seq_1, seq_2);
        string align_seq_1 = alignment->seq1;
        string align_seq_2 = alignment->seq2;
        delete alignment;

        vector<int> align_sel_1;
        vector<int> align_sel_2;
        size_t index_1 = 0;
        size_t index_2 = 0;
        for (size_t position = 0; position < align_seq_1.size(); ++position) {
            const NucleicResidue *residue_1 = nullptr;
            const NucleicResidue *residue_2 = nullptr;
            if (align_seq_1[position] != '-') residue_1 = &ordered_1[index_1++];
            if (align_seq_2[position] != '-') residue_2 = &ordered_2[index_2++];
            if (residue_1 == nullptr || residue_2 == nullptr) continue;
            if (identical_only && residue_1->code != residue_2->code) continue;
            for (const auto &atom_name : back_names) {
                auto atom_1 = residue_1->atoms.find(atom_name);
                auto atom_2 = residue_2->atoms.find(atom_name);
                if (atom_1 != residue_1->atoms.end() && atom_2 != residue_2->atoms.end()) {
                    align_sel_1.push_back(atom_1->second);
                    align_sel_2.push_back(atom_2->second);
                }
            }
        }
        if (align_sel_1.empty() || align_sel_1.size() != align_sel_2.size()) {
            throw runtime_error("No common nucleic-acid atoms after sequence alignment");
        }
        return make_pair(align_sel_1, align_sel_2);
    }

    // Group the selected backbone atoms by residue, chain by chain, in the
    // order requested by chain_1 / chain_2 (not the file order), and keep
    // each residue's atoms keyed by name so atoms are paired by name.
    using ResidueAtoms = unordered_map<string, int>;
    auto collect_protein = [&](const Coor &coor, const vector<int> &selected,
                               const vector<string> &chains,
                               const unordered_map<string, string> &sequences,
                               const char *label) {
        const Model model = coor.get_Models(0);
        const auto &residue_array = model.get_uniqresid();
        const auto &name_array = model.get_name();

        unordered_map<string, vector<ResidueAtoms>> by_chain;
        unordered_map<string, unordered_map<int, size_t>> positions;
        for (int atom_index : selected) {
            const string chain = model.get_chain_id(static_cast<size_t>(atom_index));
            auto &residues = by_chain[chain];
            auto &chain_positions = positions[chain];
            const int residue_id = residue_array[atom_index];
            auto it = chain_positions.find(residue_id);
            if (it == chain_positions.end()) {
                it = chain_positions.emplace(residue_id, residues.size()).first;
                residues.emplace_back();
            }
            const string atom_name(
                name_array[atom_index].data(),
                strnlen(name_array[atom_index].data(), name_array[atom_index].size()));
            if (!residues[it->second].emplace(atom_name, atom_index).second) {
                throw runtime_error(string("Duplicate backbone atom ") + atom_name +
                                    " in " + label + " Coor object");
            }
        }

        string seq;
        vector<ResidueAtoms> ordered;
        for (const auto &chain : chains) {
            auto sequence = sequences.find(chain);
            if (sequence == sequences.end()) {
                throw runtime_error("No sequence found for selected chain " + chain);
            }
            string chain_seq = sequence->second;
            chain_seq.erase(remove(chain_seq.begin(), chain_seq.end(), '-'), chain_seq.end());
            const auto &residues = by_chain[chain];
            bool complete = residues.size() == chain_seq.size();
            for (const auto &residue : residues) {
                if (!complete) break;
                for (const auto &name : back_names) {
                    if (!residue.count(name)) {
                        complete = false;
                        break;
                    }
                }
            }
            if (!complete) {
                throw runtime_error(string("Incomplete backbone atoms for ") + label +
                                    " Coor object, you might consider using the "
                                    "remove_incomplete_residues method before.");
            }
            seq += chain_seq;
            ordered.insert(ordered.end(), residues.begin(), residues.end());
        }
        return make_pair(seq, ordered);
    };

    auto [seq_1, residues_1] = collect_protein(coor_1, sel_index_1, chain_1, sel_1_seq, "first");
    auto [seq_2, residues_2] = collect_protein(coor_2, sel_index_2, chain_2, sel_2_seq, "second");

    Alignment_cpp *alignment = sequence_align(seq_1, seq_2, matrix_file);
    string align_seq_1 = alignment->seq1;
    string align_seq_2 = alignment->seq2;
    delete alignment;

    vector<int> align_sel_1;
    vector<int> align_sel_2;
    size_t index_1 = 0;
    size_t index_2 = 0;
    for (size_t i = 0; i < align_seq_1.length(); ++i) {
        const bool has_1 = align_seq_1[i] != '-';
        const bool has_2 = align_seq_2[i] != '-';
        const bool keep = has_1 && has_2 &&
            (!identical_only ||
             toupper(static_cast<unsigned char>(align_seq_1[i])) ==
             toupper(static_cast<unsigned char>(align_seq_2[i])));
        if (keep) {
            for (const auto &name : back_names) {
                align_sel_1.push_back(residues_1[index_1].at(name));
                align_sel_2.push_back(residues_2[index_2].at(name));
            }
        }
        if (has_1) ++index_1;
        if (has_2) ++index_2;
    }

    if (align_sel_1.size() != align_sel_2.size()) {
        throw std::runtime_error("Two selections don't have the same atom number");
    }

    return make_pair(align_sel_1, align_sel_2);

}


tuple<vector<float>, vector<int>, vector<int>> align_seq_based(
    Coor &coor_1,
    const Coor &coor_2,
    const vector<string> &chain_1,
    const vector<string> &chain_2,
    const vector<string> &back_names,
    const string &matrix_file,
    const int frame_ref,
    bool identical_only
) {
    vector<float> rmsd_vec;
    vector<int> index_1, index_2;

    tie(index_1, index_2) =  get_common_atoms(
        coor_1,
        coor_2,
        chain_1,
        chain_2,
        back_names,
        matrix_file,
        identical_only);
    
    // cout << "index_1.size() =" << index_1.size() << endl;
    // cout << "index_2.size() =" << index_2.size() << endl;

    coor_align(
        coor_1,
        coor_2, 
        index_1, 
        index_2, 
        frame_ref);
    
    Model ref_model = coor_2.get_Models(frame_ref);
    for (size_t i = 0; i < coor_1.model_size(); ++i) {
        Model model_1 = coor_1.get_Models(i);
        rmsd_vec.push_back(rmsd(model_1, ref_model, index_1, index_2));
    }

    return make_tuple(rmsd_vec, index_1, index_2);

}

tuple<vector<float>, vector<int>, vector<int>> align_index_based(
    Coor &coor_1,
    const Coor &coor_2,
    const vector<int> &index_1,
    const vector<int> &index_2,
    const int frame_ref
) {
    coor_align(
        coor_1,
        coor_2,
        index_1,
        index_2,
        frame_ref);

    Model ref_model = coor_2.get_Models(frame_ref);
    vector<float> rmsd_vec;
    rmsd_vec.reserve(coor_1.model_size());
    for (size_t i = 0; i < coor_1.model_size(); ++i) {
        Model model_1 = coor_1.get_Models(i);
        rmsd_vec.push_back(rmsd(model_1, ref_model, index_1, index_2));
    }

    return make_tuple(rmsd_vec, index_1, index_2);

}

pair<vector<float>, pair<vector<int>, vector<int>>> align_chain_permutation(
    const Coor &coor_1,
    const Coor &coor_2,
    const vector<string> &back_names,
    const string &matrix_file,
    const int frame_ref
) {
    auto normalize_chains = [](const vector<string> &chains) {
        vector<string> out;
        out.reserve(chains.size());
        for (const auto &chain : chains) {
            if (!chain.empty()) {
                out.push_back(chain);
            }
        }
        return out;
    };

    vector<string> chain_1 = normalize_chains(coor_1.get_uniq_chain_str());
    vector<string> chain_2 = normalize_chains(coor_2.get_uniq_chain_str());

    if (chain_1.empty() || chain_2.empty()) {
        throw runtime_error("No chains available for permutation alignment");
    }
    if (chain_1.size() != chain_2.size()) {
        throw runtime_error("Chain counts differ; cannot permute chains");
    }

    vector<string> perm = chain_2;
    sort(perm.begin(), perm.end());

    bool found = false;
    double best_score = numeric_limits<double>::infinity();
    vector<float> best_rmsds;
    vector<int> best_index_1;
    vector<int> best_index_2;

    do {
        Coor coor_tmp = coor_1;
        vector<float> rmsds;
        vector<int> index_1;
        vector<int> index_2;

        tie(rmsds, index_1, index_2) = align_seq_based(
            coor_tmp,
            coor_2,
            chain_1,
            perm,
            back_names,
            matrix_file,
            frame_ref);

        if (rmsds.empty()) {
            continue;
        }
        double sum = 0.0;
        size_t finite_count = 0;
        for (float value : rmsds) {
            if (std::isfinite(value)) {
                sum += value;
                ++finite_count;
            }
        }
        if (finite_count == 0) {
            continue;
        }
        double score = sum / static_cast<double>(finite_count);

        if (!found || score < best_score) {
            best_score = score;
            best_rmsds = rmsds;
            best_index_1 = index_1;
            best_index_2 = index_2;
            found = true;
        }
    } while (next_permutation(perm.begin(), perm.end()));

    if (!found) {
        throw runtime_error("Unable to compute chain permutation alignment");
    }

    return make_pair(best_rmsds, make_pair(best_index_1, best_index_2));
}

float rmsd(
    const Model &model_1,
    const Model &model_2,
    const std::vector<int>& index_1, 
    const std::vector<int>& index_2) {

    const auto& x_1 = model_1.get_x();
    const auto& y_1 = model_1.get_y();
    const auto& z_1 = model_1.get_z();

    const auto& x_2 = model_2.get_x();
    const auto& y_2 = model_2.get_y();
    const auto& z_2 = model_2.get_z();

    if (index_1.empty() || index_1.size() != index_2.size()) {
        throw invalid_argument("RMSD needs two non-empty index lists of the same length");
    }
    check_atom_indices(index_1, model_1.size(), "the first");
    check_atom_indices(index_2, model_2.size(), "the second");

    float square_sum = 0, dx, dy, dz;
    for (size_t i=0; i < index_1.size(); i++) {
        dx = x_1[index_1[i]] - x_2[index_2[i]];
        dy = y_1[index_1[i]] - y_2[index_2[i]];
        dz = z_1[index_1[i]] - z_2[index_2[i]];
        square_sum += dx*dx + dy*dy + dz*dz;
    }
    return sqrt(square_sum / index_1.size());
}

// coor_align function implementation
// Convert from Python function in pdb_numpy
void coor_align(
    Coor& coor_1,
    const Coor& coor_2, 
    const std::vector<int>& index_1, 
    const std::vector<int>& index_2, 
    int frame_ref) {
    /**
     * Align two coordinate structures.
     *
     * Parameters:
     * - coor_1: First coordinate object (mobile)
     * - coor_2: Second coordinate object (reference)
     * - index_1: List of atom indices to align in the first coordinates
     * - index_2: List of atom indices to align in the second coordinates
     * - frame_ref: Frame to use as reference for coor_2, by default 0
     */
    
    // Assertions for input validation
    if (index_1.empty()) {
        throw std::runtime_error("No atom selected in the first structure");
    }
    
    if (index_1.size() != index_2.size()) {
        throw std::runtime_error("Two structures don't have the same atom number");
    }
    
    if (frame_ref < 0 || static_cast<size_t>(frame_ref) >= coor_2.model_size()) {
        throw std::runtime_error("Reference frame index is larger than the number of frames in the reference structure");
    }
    
    // Check if it's a self-alignment
    bool self_align = (&coor_1 == &coor_2);
    if (self_align) {
        std::cout << "Same Coor object, self alignment" << std::endl;
    }
    
    // Get reference model and calculate centroid for reference coordinates
    Model ref_model = coor_2.get_Models(frame_ref);
    check_atom_indices(index_2, ref_model.size(), "the reference");
    for (size_t m = 0; m < coor_1.model_size(); ++m) {
        check_atom_indices(index_1, coor_1.get_Models(static_cast<int>(m)).size(), "the mobile");
    }
    std::array<float, 3> centroid_2 = ref_model.get_centroid(index_2);
    
    // Extract reference coordinates for index_2 after centering
    std::vector<std::array<float, 3>> ref_coor;
    ref_coor.reserve(index_2.size());
    
    const auto& ref_x = ref_model.get_x();
    const auto& ref_y = ref_model.get_y();
    const auto& ref_z = ref_model.get_z();
    
    for (int idx : index_2) {
        ref_coor.push_back({{
            ref_x[idx] - centroid_2[0],
            ref_y[idx] - centroid_2[1], 
            ref_z[idx] - centroid_2[2]
        }});
    }
    
    // Process each model in coor_1
    std::vector<Model> models_1 = coor_1.get_all_Models();
    for (size_t i = 0; i < models_1.size(); ++i) {
        Model& current_model = models_1[i];
        
        // Calculate centroid for mobile coordinates
        std::array<float, 3> centroid_1 = current_model.get_centroid(index_1);
        
        // Center the mobile structure (unless it's self-alignment on reference frame)
        if (!(self_align && (static_cast<int>(i) == frame_ref))) {
            for (size_t j = 0; j < current_model.size(); ++j) {
                current_model.set_x(j, current_model.get_x()[j] - centroid_1[0]);
                current_model.set_y(j, current_model.get_y()[j] - centroid_1[1]);
                current_model.set_z(j, current_model.get_z()[j] - centroid_1[2]);
            }
        }
        
        // Extract mobile coordinates for alignment
        std::vector<std::array<float, 3>> mobile_coor;
        mobile_coor.reserve(index_1.size());
        
        const auto& mob_x = current_model.get_x();
        const auto& mob_y = current_model.get_y();
        const auto& mob_z = current_model.get_z();
        
        for (int idx : index_1) {
            mobile_coor.push_back({{mob_x[idx], mob_y[idx], mob_z[idx]}});
        }
        
        // Calculate rotation matrix using quaternion method
        auto rot_mat = quaternion_rotate(mobile_coor, ref_coor);
        
        // Apply rotation to all atoms in the model
        for (size_t j = 0; j < current_model.size(); ++j) {
            float x = mob_x[j];
            float y = mob_y[j];
            float z = mob_z[j];
            
            // Apply rotation: new_coords = rot_mat * old_coords
            float new_x = rot_mat[0][0] * x + rot_mat[0][1] * y + rot_mat[0][2] * z;
            float new_y = rot_mat[1][0] * x + rot_mat[1][1] * y + rot_mat[1][2] * z;
            float new_z = rot_mat[2][0] * x + rot_mat[2][1] * y + rot_mat[2][2] * z;
            
            current_model.set_x(j, new_x);
            current_model.set_y(j, new_y);
            current_model.set_z(j, new_z);
        }
        
        // Translate back to reference centroid (unless it's self-alignment on reference frame)
        if (!(self_align && (static_cast<int>(i) == frame_ref))) {
            for (size_t j = 0; j < current_model.size(); ++j) {
                current_model.set_x(j, current_model.get_x()[j] + centroid_2[0]);
                current_model.set_y(j, current_model.get_y()[j] + centroid_2[1]);
                current_model.set_z(j, current_model.get_z()[j] + centroid_2[2]);
            }
        }
    }
    
    // Update coor_1 with modified models
    coor_1.clear();
    for (const auto& model : models_1) {
        coor_1.add_Model(model);
    }
    
}

