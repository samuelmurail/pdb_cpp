#ifndef _ALIGN_H
#define _ALIGN_H

// Include necessary headers
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <string>

// Constants
#define TRUE 1
#define FALSE 0

// Data structures
typedef struct {
    char *seq1;
    char *seq2;
    int score;
} Alignment;


typedef struct {
    std::string seq1;
    std::string seq2;
    int score;
}Alignment_cpp;

// Function declarations


/**
 * Print alignment in formatted output
 * @param alignment Pointer to Alignment structure to print
 */
void print_alignment(Alignment *alignment);



/**
 * Perform sequence alignment using dynamic programming
 * @param seq1 First sequence to align
 * @param seq2 Second sequence to align
 * @param matrix_file Path to substitution matrix file
 * @param GAP_COST Gap opening cost
 * @param GAP_EXT Gap extension cost
 * @return Pointer to Alignment structure containing aligned sequences
 */
Alignment *seq_align(const char *seq1, const char *seq2, const char *matrix_file, int GAP_COST=-11, int GAP_EXT=-1);

Alignment_cpp *sequence_align(
    const std::string &seq1,
    const std::string &seq2,
    const std::string &matrix_file = "",
    int GAP_COST = -11,
    int GAP_EXT = -1
);

/** Perform DockQ-compatible global alignment of nucleotide sequences. */
Alignment_cpp *sequence_align_nucleic(
    const std::string &seq1,
    const std::string &seq2,
    double match_score = 5.0,
    double mismatch_score = 0.0,
    double gap_open = -4.0,
    double gap_extend = -0.5
);


/**
 * Free memory allocated for Alignment structure
 * @param align Pointer to Alignment structure to free
 */
void free_align(Alignment *align);

/**
 * Test function for alignment
 * @param seq_1 First sequence
 * @param seq_2 Second sequence
 */
void test(char *seq_1, char *seq_2);

#endif // _ALIGN_H
