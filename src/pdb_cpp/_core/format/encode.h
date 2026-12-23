#ifndef PDB_CPP_FORMAT_ENCODE_H
#define PDB_CPP_FORMAT_ENCODE_H

/**
 * @file encode.h
 * @brief Hybrid-36 encoding helpers for PDB-style fields.
 */

#include <string>

/** Decode a hybrid-36 encoded field. */
int hy36decode(int width, const std::string& s);
/** Encode an integer using hybrid-36. */
std::string hy36encode(int width, int value);

/**
 * Format a residue name for PDB-style columns 18-21 (4 characters): names
 * of up to 3 characters are right-justified in 18-20 followed by a blank;
 * 4-character names (e.g. TIP3, POPC) use columns 18-21.
 */
inline std::string format_resname(const std::string &resname) {
    if (resname.size() >= 4) {
        return resname.substr(0, 4);
    }
    return std::string(3 - resname.size(), ' ') + resname + " ";
}

#endif // PDB_CPP_FORMAT_ENCODE_H
