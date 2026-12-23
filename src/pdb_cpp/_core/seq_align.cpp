#include "seq_align.h"
#include <string>
#include <iostream>
#include <vector>
#include <array>
#include <algorithm>
#include <limits>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <cctype>
#include <cstring>



void print_alignment(Alignment *alignment)
{
    int align_len = strlen(alignment->seq1);
    int align_len2 = strlen(alignment->seq2);
    if (align_len != align_len2)
    {
        printf("Error: alignment length mismatch (%d, %d) !\n", align_len, align_len2);
        return;
    }
    int line_len = 80;
    printf("Alignment score: %d\n", alignment->score);

    for (int line = 0; line < (align_len / line_len) + 1; line++)
    {
        for (int i = line * line_len; (i < (line + 1) * line_len) && (i < align_len); i++)
        {
            printf("%c", alignment->seq1[i]);
        }
        printf("\n");
        for (int i = line * line_len; (i < (line + 1) * line_len) && (i < align_len); i++)
        {
            printf("%c",  (alignment->seq1[i] == alignment->seq2[i] ? '*' : ' '));
        }
        printf("\n");
        for (int i = line * line_len; (i < (line + 1) * line_len) && (i < align_len); i++)
        {
            printf("%c", alignment->seq2[i]);
        }
        printf("\n");

    }
    return ;
}

namespace {

// Substitution scores indexed by letter: 'A'..'Z' -> 0..25 and '*' -> 26.
constexpr int ALPHABET = 27;
constexpr int STAR = 26;
constexpr int NEG_INF = std::numeric_limits<int>::min() / 4;

struct ScoreTable {
    int score[ALPHABET][ALPHABET] = {};
    bool present[ALPHABET] = {};
};

int letter_index(char c) {
    if (c == '*') return STAR;
    const unsigned char u = static_cast<unsigned char>(std::toupper(static_cast<unsigned char>(c)));
    if (u >= 'A' && u <= 'Z') return u - 'A';
    return -1;
}

// Read a substitution matrix in the NCBI/EMBOSS text layout: a header line
// with the column letters followed by one labelled row per letter.
ScoreTable read_score_table(const char *matrix_file) {
    std::ifstream fp(matrix_file);
    if (!fp.is_open()) {
        throw std::runtime_error(std::string("Cannot open substitution matrix file: '") + matrix_file + "'");
    }

    ScoreTable table;
    std::vector<int> columns;
    bool filled[ALPHABET][ALPHABET] = {};
    std::string line;
    while (std::getline(fp, line)) {
        const size_t first = line.find_first_not_of(" \t\r");
        if (first == std::string::npos || line[first] == '#') continue;
        std::istringstream iss(line);
        if (columns.empty()) {
            std::string token;
            while (iss >> token) {
                const int idx = token.size() == 1 ? letter_index(token[0]) : -1;
                if (idx < 0) {
                    throw std::runtime_error("Invalid column label '" + token + "' in substitution matrix");
                }
                columns.push_back(idx);
            }
            continue;
        }
        std::string label;
        iss >> label;
        const int row = label.size() == 1 ? letter_index(label[0]) : -1;
        if (row < 0) {
            throw std::runtime_error("Invalid row label '" + label + "' in substitution matrix");
        }
        for (int column : columns) {
            int value = 0;
            if (!(iss >> value)) {
                throw std::runtime_error("Malformed row '" + label + "' in substitution matrix");
            }
            table.score[row][column] = value;
            filled[row][column] = true;
        }
    }
    if (columns.empty()) {
        throw std::runtime_error(std::string("Empty substitution matrix file: '") + matrix_file + "'");
    }
    for (int row : columns) {
        for (int column : columns) {
            if (!filled[row][column]) {
                throw std::runtime_error("Substitution matrix is not square/complete");
            }
        }
        table.present[row] = true;
    }
    return table;
}

// Map every sequence character to a matrix index. Lowercase letters (e.g.
// D-residues) are scored as their uppercase counterpart; letters missing
// from the matrix (U, O, J, ...) are scored as X.
std::vector<int> encode_sequence(const char *seq, const ScoreTable &table) {
    const int unknown = table.present['X' - 'A'] ? 'X' - 'A' : -1;
    const size_t len = strlen(seq);
    std::vector<int> codes(len);
    for (size_t i = 0; i < len; ++i) {
        int idx = letter_index(seq[i]);
        if (idx < 0) {
            throw std::invalid_argument(
                std::string("Invalid character '") + seq[i] + "' at position " +
                std::to_string(i) + " of sequence to align");
        }
        if (!table.present[idx]) idx = unknown;
        if (idx < 0) {
            throw std::invalid_argument(
                std::string("Character '") + seq[i] + "' is not in the substitution matrix");
        }
        codes[i] = idx;
    }
    return codes;
}

}  // namespace

// Alignment with affine gap penalties (Gotoh). A gap of length L costs
// GAP_COST + (L - 1) * GAP_EXT. Leading and trailing gaps (overhangs) are
// free, so a sequence can be aligned onto any part of the other one.
Alignment *seq_align(const char *seq1, const char *seq2, const char *matrix_file, int GAP_COST, int GAP_EXT)
{
    const ScoreTable table = read_score_table(matrix_file);
    const std::vector<int> code_1 = encode_sequence(seq1, table);
    const std::vector<int> code_2 = encode_sequence(seq2, table);
    const int n = static_cast<int>(code_1.size());
    const int m = static_cast<int>(code_2.size());
    const size_t width = static_cast<size_t>(m) + 1;

    // States: 0 = match/mismatch (M), 1 = gap in seq2 (X), 2 = gap in seq1 (Y).
    // One traceback byte per cell: bits 0-1 = predecessor state of M,
    // bits 2-3 = predecessor of X, bits 4-5 = predecessor of Y.
    std::vector<unsigned char> trace((static_cast<size_t>(n) + 1) * width, 0);
    std::vector<int> prev_m(width, 0), prev_x(width, NEG_INF), prev_y(width, NEG_INF);
    std::vector<int> cur_m(width), cur_x(width), cur_y(width);

    auto best3 = [](int a, int b, int c, unsigned char &from) {
        if (a >= b && a >= c) { from = 0; return a; }
        if (b >= c) { from = 1; return b; }
        from = 2;
        return c;
    };

    // Best end point over the last row and the last column.
    int best_score = 0, best_i = n, best_j = 0;
    unsigned char best_state = 0;
    auto consider = [&](int value, int i, int j, unsigned char state) {
        if (value > best_score) {
            best_score = value;
            best_i = i;
            best_j = j;
            best_state = state;
        }
    };

    for (int i = 1; i <= n; ++i) {
        cur_m[0] = 0;
        cur_x[0] = NEG_INF;
        cur_y[0] = NEG_INF;
        for (int j = 1; j <= m; ++j) {
            unsigned char from_m, from_x, from_y;
            cur_m[j] = best3(prev_m[j - 1], prev_x[j - 1], prev_y[j - 1], from_m) +
                       table.score[code_1[i - 1]][code_2[j - 1]];
            cur_x[j] = best3(prev_m[j] + GAP_COST, prev_x[j] + GAP_EXT, prev_y[j] + GAP_COST, from_x);
            cur_y[j] = best3(cur_m[j - 1] + GAP_COST, cur_x[j - 1] + GAP_COST, cur_y[j - 1] + GAP_EXT, from_y);
            trace[static_cast<size_t>(i) * width + j] =
                static_cast<unsigned char>(from_m | (from_x << 2) | (from_y << 4));
        }
        if (m > 0) {
            unsigned char state;
            const int value = best3(cur_m[m], cur_x[m], cur_y[m], state);
            consider(value, i, m, state);
        }
        std::swap(prev_m, cur_m);
        std::swap(prev_x, cur_x);
        std::swap(prev_y, cur_y);
    }
    if (n > 0) {
        for (int j = 1; j <= m; ++j) {
            unsigned char state;
            const int value = best3(prev_m[j], prev_x[j], prev_y[j], state);
            consider(value, n, j, state);
        }
    }

    // Traceback (built in reverse).
    std::string rev_1, rev_2;
    rev_1.reserve(static_cast<size_t>(n + m));
    rev_2.reserve(static_cast<size_t>(n + m));
    for (int i = n; i > best_i; --i) { rev_1.push_back(seq1[i - 1]); rev_2.push_back('-'); }
    for (int j = m; j > best_j; --j) { rev_1.push_back('-'); rev_2.push_back(seq2[j - 1]); }

    int i = best_i, j = best_j;
    unsigned char state = best_state;
    while (i > 0 && j > 0) {
        const unsigned char cell = trace[static_cast<size_t>(i) * width + j];
        if (state == 0) {
            rev_1.push_back(seq1[i - 1]);
            rev_2.push_back(seq2[j - 1]);
            state = cell & 3;
            --i; --j;
        } else if (state == 1) {
            rev_1.push_back(seq1[i - 1]);
            rev_2.push_back('-');
            state = (cell >> 2) & 3;
            --i;
        } else {
            rev_1.push_back('-');
            rev_2.push_back(seq2[j - 1]);
            state = (cell >> 4) & 3;
            --j;
        }
    }
    for (; i > 0; --i) { rev_1.push_back(seq1[i - 1]); rev_2.push_back('-'); }
    for (; j > 0; --j) { rev_1.push_back('-'); rev_2.push_back(seq2[j - 1]); }

    Alignment *alignment = new Alignment;
    const size_t align_len = rev_1.size();
    alignment->seq1 = new char[align_len + 1];
    alignment->seq2 = new char[align_len + 1];
    std::copy(rev_1.rbegin(), rev_1.rend(), alignment->seq1);
    std::copy(rev_2.rbegin(), rev_2.rend(), alignment->seq2);
    alignment->seq1[align_len] = '\0';
    alignment->seq2[align_len] = '\0';
    alignment->score = best_score;
    return alignment;
}

    // alignment = sequence_align(
    //     seq1=seq1,
    //     seq2=seq2,
    //     matrix_file='<package-resource blosum62.txt>',
    //     GAP_COST=gap_cost,
    //     GAP_EXT=gap_ext)

Alignment_cpp *sequence_align(
    const std::string &seq1, 
    const std::string &seq2, 
    const std::string &matrix_file, 
    int GAP_COST, int GAP_EXT) {
    // Convert C-style strings to C++ strings
    const char *c_seq1 = seq1.c_str();
    const char *c_seq2 = seq2.c_str();

    // Call the C function for sequence alignment
    Alignment *alignment = seq_align(c_seq1, c_seq2, matrix_file.c_str(), GAP_COST, GAP_EXT);

    // Create a C++ wrapper for the alignment result
    Alignment_cpp *alignment_cpp = new Alignment_cpp;
    alignment_cpp->seq1 = alignment->seq1;
    alignment_cpp->seq2 = alignment->seq2;
    alignment_cpp->score = alignment->score;

    // Free the C-style alignment structure
    free_align(alignment);

    return alignment_cpp;
}

Alignment_cpp *sequence_align_nucleic(
    const std::string &seq1,
    const std::string &seq2,
    double match_score,
    double mismatch_score,
    double gap_open,
    double gap_extend) {
    const double neg_inf = -std::numeric_limits<double>::infinity();
    const size_t rows = seq1.size() + 1;
    const size_t columns = seq2.size() + 1;
    using Matrix = std::vector<std::vector<double>>;
    using TraceMatrix = std::vector<std::vector<unsigned char>>;

    Matrix match(rows, std::vector<double>(columns, neg_inf));
    Matrix gap_seq2(rows, std::vector<double>(columns, neg_inf));
    Matrix gap_seq1(rows, std::vector<double>(columns, neg_inf));
    TraceMatrix trace_match(rows, std::vector<unsigned char>(columns, 0));
    TraceMatrix trace_gap_seq2(rows, std::vector<unsigned char>(columns, 0));
    TraceMatrix trace_gap_seq1(rows, std::vector<unsigned char>(columns, 0));

    match[0][0] = 0.0;
    for (size_t row = 1; row < rows; ++row) {
        gap_seq2[row][0] = gap_open + static_cast<double>(row - 1) * gap_extend;
        trace_gap_seq2[row][0] = row == 1 ? 0 : 1;
    }
    for (size_t column = 1; column < columns; ++column) {
        gap_seq1[0][column] = gap_open + static_cast<double>(column - 1) * gap_extend;
        trace_gap_seq1[0][column] = column == 1 ? 0 : 2;
    }

    auto best_state = [](double first, double second, double third) {
        if (first >= second && first >= third) return static_cast<unsigned char>(0);
        if (second >= third) return static_cast<unsigned char>(1);
        return static_cast<unsigned char>(2);
    };

    for (size_t row = 1; row < rows; ++row) {
        for (size_t column = 1; column < columns; ++column) {
            trace_match[row][column] = best_state(
                match[row - 1][column - 1],
                gap_seq2[row - 1][column - 1],
                gap_seq1[row - 1][column - 1]);
            const double previous_match =
                trace_match[row][column] == 0 ? match[row - 1][column - 1] :
                trace_match[row][column] == 1 ? gap_seq2[row - 1][column - 1] :
                                                 gap_seq1[row - 1][column - 1];
            match[row][column] = previous_match +
                (seq1[row - 1] == seq2[column - 1] ? match_score : mismatch_score);

            trace_gap_seq2[row][column] = best_state(
                match[row - 1][column] + gap_open,
                gap_seq2[row - 1][column] + gap_extend,
                gap_seq1[row - 1][column] + gap_open);
            gap_seq2[row][column] =
                trace_gap_seq2[row][column] == 0 ? match[row - 1][column] + gap_open :
                trace_gap_seq2[row][column] == 1 ? gap_seq2[row - 1][column] + gap_extend :
                                                   gap_seq1[row - 1][column] + gap_open;

            trace_gap_seq1[row][column] = best_state(
                match[row][column - 1] + gap_open,
                gap_seq1[row][column - 1] + gap_extend,
                gap_seq2[row][column - 1] + gap_open);
            gap_seq1[row][column] =
                trace_gap_seq1[row][column] == 0 ? match[row][column - 1] + gap_open :
                trace_gap_seq1[row][column] == 1 ? gap_seq1[row][column - 1] + gap_extend :
                                                   gap_seq2[row][column - 1] + gap_open;
        }
    }

    const unsigned char final_state = best_state(
        match.back().back(), gap_seq2.back().back(), gap_seq1.back().back());
    const double final_score = final_state == 0 ? match.back().back() :
                               final_state == 1 ? gap_seq2.back().back() :
                                                  gap_seq1.back().back();
    std::string aligned_seq1;
    std::string aligned_seq2;
    aligned_seq1.reserve(seq1.size() + seq2.size());
    aligned_seq2.reserve(seq1.size() + seq2.size());

    size_t row = seq1.size();
    size_t column = seq2.size();
    unsigned char state = final_state;
    while (row > 0 || column > 0) {
        if (state == 0) {
            aligned_seq1.push_back(seq1[row - 1]);
            aligned_seq2.push_back(seq2[column - 1]);
            state = trace_match[row][column];
            --row;
            --column;
        } else if (state == 1) {
            aligned_seq1.push_back(seq1[row - 1]);
            aligned_seq2.push_back('-');
            state = trace_gap_seq2[row][column];
            --row;
        } else {
            aligned_seq1.push_back('-');
            aligned_seq2.push_back(seq2[column - 1]);
            state = trace_gap_seq1[row][column];
            --column;
        }
    }

    std::reverse(aligned_seq1.begin(), aligned_seq1.end());
    std::reverse(aligned_seq2.begin(), aligned_seq2.end());
    auto *alignment = new Alignment_cpp;
    alignment->seq1 = aligned_seq1;
    alignment->seq2 = aligned_seq2;
    alignment->score = static_cast<int>(final_score);
    return alignment;
}


void free_align(Alignment *align)
{
    if (align == NULL) {
        printf("Warning: alignment is NULL in free_align function !\n");
        return;
    }

    //printf("Freeing alignment seq1: %s\n", align->seq1);
    if (align->seq1 != NULL) {
        delete[] align->seq1;
        align->seq1 = NULL;
    } else {
        printf("Warning: seq1 is NULL\n");
    }
    //printf("Freeing alignment seq2: %s\n", align->seq2);
    if (align->seq2 != NULL) {
        delete[] align->seq2;
        align->seq2 = NULL;
    } else {
        printf("Warning: seq2 is NULL\n");
    }

    // Free memory for the alignment structure
    delete align;

}

// void test(char *seq_1, char *seq_2) {

//     printf("Test\n");

//     Alignment *alignment = NULL;
    
//     alignment = seq_align(seq_1, seq_2, "<matrix-file>", -11, -1);
//     printf ("Alignment:\n%s:\n%s:\n", alignment->seq1, alignment->seq2);

//     //print_alignment(alignment);

//     free_align(alignment);
// }

/*
int main(int argc, char *argv[])
{
    char *seq_1 = "AQDMVSPPPPIADEPLTVNTGIYLIECYSLDDKAETFKVNAFLSLSWKDRRLAFDPV\
RSGVRVKTYEPEAIWIPEIRFVNVENARDADVVDISVSPDGTVQYLERFSARVLSPLDFRRYPFDSQTLHIYLIVR\
SVDTRNIVLAVDLEKVGKNDDVFLTGWDIESFTAVVKPANFALEDRLESKLDYQLRISRQYFSYIPNIILPMLFIL\
FISWTAFWSTSYEANVTLVVSTLIAHIAFNILVETNLPKTPYMTYTGAIIFMIYLFYFVAVIEVTVQHYLKVESQP\
ARAASITRASRIAFPVVFLLANIILAFLFFGF";
    char *seq_2 = "MFALGIYLWETIVFFSLAASQQAAARKAASPMPPSEFLDKLMGKVSGYDARIRPNFK\
GPPVNVTCNIFINSFGSIAETTMDYRVNIFLRQQWNDPRLAYSEYPDDSLDLDPSMLDSIWKPDLFFANEKGANFH\
EVTTDNKLLRISKNGNVLYSIRITLVLACPMDLKNFPMDVQTCIMQLESFGYTMNDLIFEWDEKGAVQVADGLTLP\
QFILKEEKDLRYCTKHYNTGKFTCIEARFHLERQMGYYLIQMYIPSLLIVILSWVSFWINMDAAPARVGLGITTVL\
TMTTQSSGSRASLPKVSYVKAIDIWMAVCLLFVFSALLEYAAVNFIARQHKELLRFQRRRRHLKEDEAGDGRFSFA\
AYGMGPACLQAKDGMAIKGNNNNAPTSTNPPEKTVEEMRKLFISRAKRIDTVSRVAFPLVFLIFNIFYWITYKIIR\
SEDIHKQ";
    //char *seq_1 = "AQDMVSPPPPIADEPLTVNT";
    //char *seq_2 = "VSPPPPIADEP";

    short int sub_matrix[MATRIX_SIZE][MATRIX_SIZE];
    printf("Hello World!\n");
    
    printf ("READ MATRIX:\n");

    read_matrix("<matrix-file>", sub_matrix);

    printf ("MATRIX:\n");
    for (int i = 0; i < MATRIX_SIZE; i++)
    {
        for (int j = 0; j < MATRIX_SIZE; j++)
        {
            printf("%2d ", sub_matrix[i][j]);
        }
        printf("\n");
    }

    //Alignment *alignment;

    //free(alignment->seq2);
    //free(alignment->seq1);

    int iter_num = 1000;

    for (int i = 0; i < iter_num; i++) {
        printf("Test %d\n", i);
        test(seq_1, seq_2);
    }


    return EXIT_SUCCESS;

}
*/