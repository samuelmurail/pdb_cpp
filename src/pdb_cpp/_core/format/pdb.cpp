#include <algorithm>
#include <cctype>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <vector>

#include "../Model.h"
#include "../Coor.h"
#include "../geom.h"
#include "encode.h"

// The parser keeps field extraction local and explicit so the format
// assumptions remain easy to audit and adjust.

using namespace std;

namespace {

bool is_all_spaces(const string& s) {
    for (char c : s) {
        if (c != ' ') {
            return false;
        }
    }
    return true;
}

string trim_copy(const string& value) {
    size_t start = value.find_first_not_of(' ');
    if (start == string::npos) {
        return "";
    }
    size_t end = value.find_last_not_of(' ');
    return value.substr(start, end - start + 1);
}

string derive_element(const string& atom_name) {
    if (atom_name.empty()) {
        return "";
    }
    if (isdigit(static_cast<unsigned char>(atom_name[0]))) {
        return string(1, atom_name[1]);
    }
    if (atom_name.size() >= 2 && islower(static_cast<unsigned char>(atom_name[1]))) {
        return atom_name.substr(0, 2);
    }
    return atom_name.substr(0, 1);
}

string format_atom_name(const string& raw_name, const string& raw_elem) {
    string atom_name = trim_copy(raw_name);
    if (atom_name.size() >= 4) {
        return atom_name.substr(0, 4);
    }
    // Columns 13-14 hold the right-justified element symbol: names of
    // two-letter elements (FE, ZN, CL1, ...) start in column 13, the others
    // in column 14.
    const string elem = trim_copy(raw_elem);
    bool two_letter_element = false;
    if (elem.size() == 2 && atom_name.size() >= 2) {
        two_letter_element =
            toupper(static_cast<unsigned char>(atom_name[0])) == toupper(static_cast<unsigned char>(elem[0])) &&
            toupper(static_cast<unsigned char>(atom_name[1])) == toupper(static_cast<unsigned char>(elem[1]));
    }
    if (two_letter_element) {
        return atom_name + string(4 - atom_name.size(), ' ');
    }
    return string(" ") + atom_name + string(3 - atom_name.size(), ' ');
}

// Append a fixed-point value in exactly `width` columns; throws instead of
// silently widening the field (which would shift every following column).
// "%*.*f" is the conversion iostreams use for std::fixed.
void append_fixed_field(string &out, double value, int width, int precision, const char* field_name) {
    char buffer[64];
    const int len = snprintf(buffer, sizeof(buffer), "%*.*f", width, precision, value);
    if (len < 0 || len > width) {
        string text;
        if (len >= 0) {
            text.resize(static_cast<size_t>(len) + 1);
            snprintf(&text[0], text.size(), "%*.*f", width, precision, value);
            text.pop_back();
        }
        throw runtime_error(string("PDB output: ") + field_name + " value " + text +
                            " does not fit in " + to_string(width) +
                            " columns; use mmCIF output instead");
    }
    out.append(buffer, static_cast<size_t>(len));
}

// Append `value` right-justified in `width` columns, like `setw(width) << value`
// (longer values are not truncated).
void append_padded(string &out, const char* value, size_t width) {
    const size_t len = strlen(value);
    if (len < width) {
        out.append(width - len, ' ');
    }
    out.append(value, len);
}

string encode_hy36_field(int width, int value, const char* field_name) {
    try {
        return hy36encode(width, value);
    } catch (const invalid_argument&) {
        throw runtime_error(string("PDB output: ") + field_name + " " + to_string(value) +
                            " cannot be encoded in " + to_string(width) +
                            " columns; use mmCIF output instead");
    }
}

string safe_field(const string& line, size_t start, size_t count) {
    if (start >= line.size()) {
        return string(count, ' ');
    }
    size_t len = min(count, line.size() - start);
    string out = line.substr(start, len);
    if (out.size() < count) {
        out.append(count - out.size(), ' ');
    }
    return out;
}

char safe_char(const string& line, size_t index, char fallback = ' ') {
    if (index >= line.size()) {
        return fallback;
    }
    return line[index];
}

float parse_float_field(const string& line, size_t start, size_t count, float fallback) {
    string field = safe_field(line, start, count);
    if (is_all_spaces(field)) {
        return fallback;
    }
    return stof(field);
}

}

Coor PDB_parse(const string& filename) {

    Coor coor;
    Model model;
    string transformation_txt = "";
    string symmetry_txt = "";

    coor.clear();
    model.clear();

    ifstream file(filename);
    if (!file) {
        cerr << "Error: cannot open file " << filename << endl;
        return coor;
    }

    string line;
    int uniq_resid = -1; // Unique residue ID, will be incremented for each new residue
    int old_resid = -99999999;
    char old_insert_res = ' ';
    char old_chain = '\0';

    size_t array_i = 0;

    while (getline(file, line)) {
        if (line.compare(0, 6, "ATOM  ") == 0 || line.compare(0, 6, "HETATM") == 0) {
            bool field = line.compare(0, 6, "ATOM  ") ? true : false;
            int num = hy36decode(5, safe_field(line, 6, 5));
            const string name_field = safe_field(line, 12, 4);
            array<char, 5> name_array{};
            // PDB atom names are fixed-width; strip padding while preserving order.
            array_i = 0;
            for (size_t i = 0; i < 4; ++i) {
                if (name_field[i] != ' ') {
                    name_array[array_i] = name_field[i];
                    ++array_i;
                }
            }
            name_array[array_i] = '\0';
            array<char, 2> alterloc = {safe_char(line, 16), '\0'};
            // Residue name: columns 18-20, extended to column 21 for
            // 4-character names (CHARMM/GROMACS style, e.g. TIP3, POPC).
            const string resname_field = safe_field(line, 17, 4);
            array<char, 5> resname_array{};
            // Residue names use the same fixed-width packing as atom names.
            array_i = 0;
            for (size_t i = 0; i < 4; ++i) {
                if (resname_field[i] != ' ') {
                    resname_array[array_i] = resname_field[i];
                    ++array_i;
                }
            }
            resname_array[array_i] = '\0';
            array<char, 2> chain_array = {safe_char(line, 21), '\0'};
            int res_id            = hy36decode(4, safe_field(line, 22, 4));
            char insert_res_char = safe_char(line, 26);
            // A new residue starts when the residue number, insertion code
            // or chain changes (chains may reuse the same residue number).
            if (res_id != old_resid || insert_res_char != old_insert_res ||
                chain_array[0] != old_chain) {
                ++uniq_resid;
                old_resid = res_id;
                old_insert_res = insert_res_char;
                old_chain = chain_array[0];
            }
            array<char, 2> insertres = {insert_res_char, '\0'};
            float x = parse_float_field(line, 30, 8, 0.0f);
            float y = parse_float_field(line, 38, 8, 0.0f);
            float z = parse_float_field(line, 46, 8, 0.0f);
            float occ  = parse_float_field(line, 54, 6, 1.0f);
            float beta = parse_float_field(line, 60, 6, 0.0f);
            const string elem_field = safe_field(line, 76, 2);
            array<char, 5> elem{};
            array_i = 0;
            for (size_t i = 0; i < 2; ++i) {
                if (elem_field[i] != ' ') {
                    elem [array_i] = elem_field[i];
                    ++array_i;
                }
            }
            elem [array_i] = '\0';


            model.addAtom(
                num,
                name_array,
                resname_array,
                res_id,
                chain_array,
                x, y, z, occ, beta,
                alterloc,
                elem,
                insertres,
                field,
                uniq_resid
            );

        } else if (line.compare(0, 3, "END") == 0) {
            if (model.size() == 0) continue;
            coor.add_Model(model);
            model.clear();
            uniq_resid = -1;
            old_resid = -99999999;
            old_chain = '\0';
        } else if (line.compare(0, 6, "CONECT") == 0) {
            int atom_index = 0;
            bool have_atom = false;
            for (size_t pos = 6; pos + 5 <= line.size(); pos += 5) {
                string chunk = line.substr(pos, 5);
                if (is_all_spaces(chunk)) {
                    continue;
                }
                int value = hy36decode(5, chunk);
                if (!have_atom) {
                    atom_index = value;
                    have_atom = true;
                } else {
                    coor.conect[atom_index].push_back(value);
                }
            }
        } else if (line.compare(0, 6, "CRYST1") == 0) {
            // Capture crystallographic metadata verbatim; parsing happens later.
            coor.crystal_pack.set_CRYST1_pdb(line);
        } else if (line.compare(0, 11, "REMARK 350 ") == 0) {
            transformation_txt += line + "\n";
        } else if (line.compare(0, 11, "REMARK 290 ") == 0) {
            symmetry_txt += line + "\n";
        }
    } 
    if (model.size() != 0) coor.add_Model(model);
    if (!transformation_txt.empty()) {
        coor.transformation.parse_pdb_transformation(transformation_txt);
        //coor.transformation = transformation;
    }
    if (!symmetry_txt.empty()) {
        coor.symmetry.parse_pdb_symmetry(symmetry_txt);
    }
    return coor;
}

string get_pdb_string(const Coor& coor) {
    size_t atom_count = 0;
    for (size_t model_index = 0; model_index < coor.model_size(); ++model_index) {
        atom_count += coor.model_at(model_index).size();
    }
    string out;
    out.reserve(81 * atom_count + 32 * coor.model_size() + 1024);
    out += coor.crystal_pack.get_pdb_crystal_pack();

    char buffer[32];
    for (size_t model_index = 0; model_index < coor.model_size(); ++model_index) {
        const Model& model = coor.model_at(model_index);
        snprintf(buffer, sizeof(buffer), "MODEL      %3zu\n", model_index + 1);
        out += buffer;

        const auto& nums = model.get_num();
        const auto& resids = model.get_resid();
        const auto& fields = model.get_field();
        const auto& names = model.get_name();
        const auto& resnames = model.get_resname();
        const auto& elems = model.get_elem();
        const auto& altlocs = model.get_alterloc();
        const auto& insertres = model.get_insertres();
        const auto& xs = model.get_x();
        const auto& ys = model.get_y();
        const auto& zs = model.get_z();
        const auto& occs = model.get_occ();
        const auto& betas = model.get_beta();

        for (size_t i = 0; i < model.size(); ++i) {
            const string chain_id = model.get_chain_id(i);
            if (chain_id.size() > 1) {
                throw runtime_error("PDB output supports only one-character chain IDs; use mmCIF output for chain '" + chain_id + "'");
            }
            out += fields[i] ? "HETATM" : "ATOM  ";
            out += encode_hy36_field(5, nums[i], "atom serial number");
            out += ' ';
            out += format_atom_name(names[i].data(), elems[i].data());
            append_padded(out, altlocs[i].data(), 1);
            out += format_resname(resnames[i].data());
            out += chain_id.empty() ? " " : chain_id;
            out += encode_hy36_field(4, resids[i], "residue number");
            append_padded(out, insertres[i].data(), 1);
            out += "   ";
            append_fixed_field(out, xs[i], 8, 3, "x coordinate");
            append_fixed_field(out, ys[i], 8, 3, "y coordinate");
            append_fixed_field(out, zs[i], 8, 3, "z coordinate");
            append_fixed_field(out, occs[i], 6, 2, "occupancy");
            append_fixed_field(out, betas[i], 6, 2, "B-factor");
            out += "          ";
            append_padded(out, trim_copy(elems[i].data()).c_str(), 2);
            out += '\n';
        }
        out += "ENDMDL\n";
    }
    if (!coor.conect.empty()) {
        vector<int> keys;
        keys.reserve(coor.conect.size());
        for (const auto &kv : coor.conect) {
            keys.push_back(kv.first);
        }
        sort(keys.begin(), keys.end());
        for (int atom_index : keys) {
            const vector<int> &connected_atoms = coor.conect.at(atom_index);
            for (size_t i = 0; i < connected_atoms.size(); i += 4) {
                out += "CONECT";
                out += hy36encode(5, atom_index);
                size_t end = min(i + 4, connected_atoms.size());
                for (size_t j = i; j < end; ++j) {
                    out += hy36encode(5, connected_atoms[j]);
                }
                out += '\n';
            }
        }
    }
    out += "END\n";
    return out;
}


bool PDB_write(const Coor& coor, const string& filename) {

    ofstream file(filename);
    if (!file) {
        cerr << "Error: cannot open file " << filename << endl;
        return false;
    }
    // cout << "Size:" << size() << endl;
    file << get_pdb_string(coor);

    return true;
}   