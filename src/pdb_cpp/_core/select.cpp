#include <vector>
#include <string>
#include <cstring>
#include <sstream>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <stdexcept>
#include <iostream>
#include <variant>
#include <set>
#include <unordered_set>

#include "select.h"
#include "Model.h"
#include "geom.h"

using namespace std;

namespace {

struct CellKey {
    int x;
    int y;
    int z;

    bool operator==(const CellKey &other) const {
        return x == other.x && y == other.y && z == other.z;
    }
};

struct CellKeyHash {
    size_t operator()(const CellKey &key) const {
        size_t seed = std::hash<int>{}(key.x);
        seed ^= std::hash<int>{}(key.y) + 0x9e3779b9 + (seed << 6) + (seed >> 2);
        seed ^= std::hash<int>{}(key.z) + 0x9e3779b9 + (seed << 6) + (seed >> 2);
        return seed;
    }
};

inline int cell_index(float coord, float inv_cell_size) {
    return static_cast<int>(std::floor(coord * inv_cell_size));
}

}  // namespace


const unordered_set<string> KEYWORDS = {
    "resname", "chain", "name", "altloc", "elem",
    "resid", "residue", "num", "beta", "occ", "occupancy",
    "x", "y", "z"
};

// NICKNAMES
unordered_map<string, string> NICKNAMES = {
    {"protein", "resname ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL"},
    {"backbone", "resname ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL and name N CA C O"},
    {"dna",     "resname DA DC DG DT"},
    {"rna",     "resname A U G C"},
    {"nucleic", "resname DA DC DG DT A U G C"},
    {"nucleic_back", "resname DA DC DG DT A U G C and name P O5\' C5\' C4\' C3\' O3\'"},
    {"noh",  "not name H*"},
    {"water", "resname HOH WAT DOD SOL TIP3 TIP4"},
    {"ions", "resname NA CL CA MG ZN MN FE CU CO NI CD K"}};


bool is_operator(const string &token)
{
    // List of valid operators
    static const vector<string> operators = {"==", "!=", ">", ">=", "<", "<="};
    // Check if the token is in the list of operators
    return find(operators.begin(), operators.end(), token) != operators.end();
}

void print_tokens(const Token &token, int indent) {
    if (token.is_string()) {
        cout << string(indent, ' ') << token.as_string() << '\n';
    } else {
        cout << string(indent, ' ') << "(\n";
        for (const auto &sub : token.as_list()) {
            print_tokens(sub, indent + 2);
        }
        cout << string(indent, ' ') << ")\n";
    }
}

// Function to replace all occurrences of a substring in a string
void replace_all(string &str, const string &from, const string &to) {
    size_t start_pos = 0;
    while ((start_pos = str.find(from, start_pos)) != string::npos) {
        if ((from == ">" || from =="<") &&
            start_pos + 1 < str.size() &&
            str[start_pos + 1] == '=') { // Handle special case for >= and <=
            start_pos += 2;
            continue;
        }
        str.replace(start_pos, from.length(), to);
        start_pos += to.length();
    }
}

TokenList split(const string &str)
{
    istringstream iss(str);
    TokenList tokens;
    string token;
    while (iss >> token)
    {
        tokens.emplace_back(token); // Each token is stored as a string in the Token variant
    }
    return tokens;
}

// Recursive parser. `i` is advanced past the closing parenthesis of the
// current group so that the caller resumes right after the matching ")".
static TokenList parse_parentheses_impl(const TokenList &tokens, size_t &i, bool nested) {
    TokenList result;

    while (i < tokens.size()) {
        if (tokens[i].is_string() && tokens[i].as_string() == "(") {
            ++i;
            result.emplace_back(parse_parentheses_impl(tokens, i, true));
            continue;
        } else if (tokens[i].is_string() && tokens[i].as_string() == ")") {
            if (!nested) {
                throw runtime_error("Invalid selection string: unbalanced ')'");
            }
            ++i;
            return result;
        }
        result.emplace_back(tokens[i]);
        ++i;
    }

    if (nested) {
        throw runtime_error("Invalid selection string: missing ')'");
    }
    return result;
}

TokenList parse_parentheses(const TokenList &tokens, size_t start) {
    size_t i = start;
    return parse_parentheses_impl(tokens, i, false);
}

TokenList parse_keywords(const TokenList &tokens)
{
    TokenList new_tokens;
    TokenList local_sel;

    for (const auto &token : tokens) {
        if (token.is_string()) {
            const string &val = token.as_string();

            if (KEYWORDS.count(val)) {
                if (!local_sel.empty() && local_sel[0].is_string() && local_sel[0].as_string() == "within") {
                    new_tokens.push_back(Token(local_sel));
                } else if (!local_sel.empty()) {
                    throw runtime_error("Invalid selection string: " + val);
                }
                local_sel = {token};
            } else if (val == "and" || val == "or" || val == "not") {
                if (!local_sel.empty()) {
                    new_tokens.push_back(Token(local_sel));
                    local_sel.clear();
                }
                new_tokens.push_back(token);
            } else {
                local_sel.push_back(token);
            }
        } else if (token.is_list()) {
            if (!local_sel.empty()) {
                new_tokens.push_back(Token(local_sel));
                local_sel.clear();
            }
            TokenList nested = parse_keywords(token.as_list());
            new_tokens.push_back(Token(nested));
        }
    }

    if (!local_sel.empty()) {
        new_tokens.push_back(Token(local_sel));
    }

    return new_tokens;
}


TokenList parse_within(const TokenList& tokens) {
    TokenList new_tokens;
    size_t i = 0;
    while (i < tokens.size()) {
        // if (!tokens[i].is_list()){
        //     cout << "parse_within: string : tokens[" << i << "] = " << tokens[i].as_string() << endl;
        // } else {
        //     cout << "parse_within: list :   tokens[" << i << "] = (";
        //     for (const auto& sub : tokens[i].as_list()) {
        //         cout << sub.as_string() << " ";
        //     }
        //     cout << ")" << endl;
        // }
        if (tokens[i].is_list()) {
            const auto& sublist = tokens[i].as_list();
            if (!sublist.empty() && sublist[0].is_string() && sublist[0].as_string() == "within") {
                TokenList new_token = sublist;
                if (sublist.size() != 3 || !sublist[2].is_string() || sublist[2].as_string() != "of") {
                    throw runtime_error("Invalid selection string: expected 'within <distance> of <selection>'");
                }
                if (i + 1 >= tokens.size()) {
                    throw runtime_error("Invalid selection string: missing selection after 'within ... of'");
                }
                if (tokens[i + 1].is_list() || (tokens[i + 1].is_string() && tokens[i + 1].as_string() != "not")) {
                    new_token.emplace_back(tokens[i + 1]);
                    ++i;
                } else {
                    if (i + 2 >= tokens.size()) {
                        throw runtime_error("Invalid selection string: missing selection after 'not'");
                    }
                    new_token.emplace_back(Token(TokenList{tokens[i + 1], tokens[i + 2]}));
                    i += 2;
                }
                new_tokens.push_back(Token(new_token));
            } else {
                new_tokens.push_back(Token(parse_within(sublist)));
            }
        } else {
            new_tokens.push_back(tokens[i]);
        }
        ++i;
    }
    return new_tokens;
}


// Main function to parse the selection string
Token parse_selection(string selection)
{

    // Add spaces around operators and parentheses
    for (const string &op : initializer_list<string>{"!=", "==", "<=", ">=", ":", "(", ")", "<", ">", }) {
        replace_all(selection, op, " " + op + " ");
    }

    // Replace nicknames (whole words only) with their parenthesised values,
    // so that e.g. "not backbone" negates the whole nickname definition.
    {
        istringstream iss(selection);
        string word;
        string expanded;
        while (iss >> word) {
            auto it = NICKNAMES.find(word);
            if (it != NICKNAMES.end()) {
                expanded += " ( " + it->second + " ) ";
            } else {
                expanded += " " + word;
            }
        }
        selection = expanded;
    }

    TokenList tokens = split(selection);
    // cout << "tokens before parentheses: " << endl;
    // print_tokens(tokens);
    tokens = parse_parentheses(tokens);
    // cout << "tokens after parentheses: " << endl;
    // print_tokens(tokens);
    tokens = parse_keywords(tokens);
    // cout << "tokens after keywords: " << endl;
    // print_tokens(tokens);
    // Parse within keyword
    // cout << "tokens after keywords: " << endl;
    // print_tokens(tokens);
    tokens = parse_within(tokens);
    // cout << "tokens after within: " << endl;
    // print_tokens(tokens);

    return tokens;
}

// Strict numeric conversions: the whole value must be a number, so "1.5"
// is not silently read as resid 1, nor "10abc" as 10.
static int parse_int_value(const string &value) {
    size_t used = 0;
    int result = 0;
    try {
        result = stoi(value, &used);
    } catch (const exception &) {
        used = 0;
    }
    if (used == 0 || used != value.size()) {
        throw invalid_argument("Invalid selection string: '" + value + "' is not an integer");
    }
    return result;
}

static float parse_float_value(const string &value) {
    size_t used = 0;
    float result = 0.0f;
    try {
        result = stof(value, &used);
    } catch (const exception &) {
        used = 0;
    }
    if (used == 0 || used != value.size()) {
        throw invalid_argument("Invalid selection string: '" + value + "' is not a number");
    }
    return result;
}

static bool is_range_marker(const string &value) {
    return value == ":" || value == "to";
}

// Parse numeric "isin" values, supporting inclusive ranges written as
// "a : b" or "a to b" (e.g. "resid 1:10", "resid 1 to 10").
template <typename T, typename Conv>
static vector<pair<T, T>> parse_numeric_values(const vector<string> &values, Conv conv) {
    vector<pair<T, T>> ranges;
    for (size_t k = 0; k < values.size(); ++k) {
        if (is_range_marker(values[k])) {
            throw invalid_argument("Invalid selection string: range without start value");
        }
        T lo = conv(values[k]);
        if (k + 1 < values.size() &&
            is_range_marker(values[k + 1])) {
            if (k + 2 >= values.size()) {
                throw invalid_argument("Invalid selection string: range without end value");
            }
            T hi = conv(values[k + 2]);
            ranges.emplace_back(min(lo, hi), max(lo, hi));
            k += 2;
        } else {
            ranges.emplace_back(lo, lo);
        }
    }
    return ranges;
}

template <typename T>
static bool in_ranges(T val, const vector<pair<T, T>> &ranges) {
    for (const auto &r : ranges) {
        if (val >= r.first && val <= r.second) return true;
    }
    return false;
}

vector<bool> simple_select_atoms_model(const Model &model, const string &column, const vector<string> &values, const string &op)
{
    size_t n = model.size();
    vector<bool> result(n, false);
    string only_val;

    if (values.empty()) {
        throw invalid_argument("Invalid selection string: no value given for '" + column + "'");
    }
    // Comparison operators take a single value: "resid == 795 800" or
    // "resid < 795:800" must not silently use only the first one.
    if (op != "isin" && values.size() != 1) {
        throw invalid_argument("Invalid selection string: '" + column + " " + op +
                               "' takes exactly one value");
    }
    // Ranges only make sense for numbers: "name CA:CB" must not silently
    // select CA or CB.
    const bool text_column = column == "name" || column == "resname" || column == "elem" ||
                             column == "chain" || column == "altloc" || column == "insertres";
    if (text_column && any_of(values.begin(), values.end(), is_range_marker)) {
        throw invalid_argument("Invalid selection string: ranges ('a:b', 'a to b') are only "
                               "supported for numeric keywords, not '" + column + "'");
    }

    if (0) {
        cout << "column: " << column << endl;
        cout << "op: " << op << endl;
        cout << "values: ";
        for (const auto &v : values) {
            cout << v << " ";
        }
        cout << endl;
    }

    auto str_equal = [](const array<char, 5> &a, const string &b) {
        return strncmp(a.data(), b.c_str(), 5) == 0;
    };

    auto str_startswith = [](const array<char, 5> &a, const string &b) {
        return strncmp(a.data(), b.c_str(), b.size()) == 0;
    };

    if (column == "name" || column == "resname" || column == "elem") {
        vector<array<char, 5>> model_val = (column == "name") ? model.get_name() : (column == "resname") ? model.get_resname() : model.get_elem();

        if (values.size() == 1 && values[0].back() == '*') {
            // cout << "Using 'startswith'." << endl;
            only_val = values[0].substr(0, values[0].size() - 1);
            for (size_t i = 0; i < n; ++i) {
                result[i] = str_startswith(model_val[i], only_val);
            }
            return result;
        }

        if (op == "==") {
            for (size_t i = 0; i < n; ++i) {
                result[i] = str_equal(model_val[i], values[0]);
            }
            return result;
        } else if (op == "!=") {
            for (size_t i = 0; i < n; ++i) {
                result[i] = !str_equal(model_val[i], values[0]);
            }
            return result;
        } else if (op == "startswith") {
            for (size_t i = 0; i < n; ++i) {
                result[i] = str_startswith(model_val[i], values[0]);
            }
            return result;
        } else if (op == "isin") {
            set<string> value_set(values.begin(), values.end());
            for (size_t i = 0; i < n; ++i) {
                string val(model_val[i].data(), strnlen(model_val[i].data(), 5));
                result[i] = value_set.count(val) > 0;
            }
            return result;
        } else {
            throw invalid_argument("Unsupported operator for 'name'");
        }
    } else if (column == "x" || column == "y" || column == "z" || column == "occ" || column == "occupancy" || column == "beta") {
        const vector<float> &model_val = (column == "x") ? model.get_x() : (column == "y") ? model.get_y()
                                                                       : (column == "z")   ? model.get_z()
                                                                       : (column == "occ" || column == "occupancy") ? model.get_occ()
                                                                                           : model.get_beta();
        if (op == "isin") {
            const auto ranges = parse_numeric_values<float>(values, parse_float_value);
            for (size_t i = 0; i < n; ++i)
                result[i] = in_ranges(model_val[i], ranges);
            return result;
        }
        float val = parse_float_value(values[0]);
        if (op == "==") {
            for (size_t i = 0; i < n; ++i) {
                result[i] = model_val[i] == val;
            }
            return result;
        } else if (op == "!=") {
            for (size_t i = 0; i < n; ++i) {
                result[i] = model_val[i] != val;
            }
            return result;
        } else if (op == "<") {
            for (size_t i = 0; i < n; ++i) {
                result[i] = model_val[i] < val;
            }
            return result;
        } else if (op == "<=") {
            for (size_t i = 0; i < n; ++i) {
                result[i] = model_val[i] <= val;
            }
            return result;
        } else if (op == ">") {
            for (size_t i = 0; i < n; ++i) {
                result[i] = model_val[i] > val;
            }
            return result;
        } else if (op == ">=") {
            for (size_t i = 0; i < n; ++i) {
                result[i] = model_val[i] >= val;
            }
            return result;
        } else {
            throw invalid_argument("Unsupported operator for '" + column + "'");
        }
    } else if (column == "resid" || column == "residue" || column == "num") {
        const vector<int> &model_val = (column == "resid") ? model.get_resid() : (column == "residue") ? model.get_uniqresid()
                                                                                                         : model.get_num();
        if (op == "isin") {
            const auto ranges = parse_numeric_values<int>(values, parse_int_value);
            for (size_t i = 0; i < n; ++i)
                result[i] = in_ranges(model_val[i], ranges);
            return result;
        }
        int val = parse_int_value(values[0]);
        if (op == "==") {
            for (size_t i = 0; i < n; ++i) {
                result[i] = model_val[i] == val;
            }
            return result;
        } else if (op == "!=") {
            for (size_t i = 0; i < n; ++i) {
                result[i] = model_val[i] != val;
            }
            return result;
        } else if (op == "<") {
            for (size_t i = 0; i < n; ++i) {
                result[i] = model_val[i] < val;
            }
            return result;
        } else if (op == "<=") {
            for (size_t i = 0; i < n; ++i) {
                result[i] = model_val[i] <= val;
            }
            return result;
        } else if (op == ">") {
            for (size_t i = 0; i < n; ++i) {
                result[i] = model_val[i] > val;
            }
            return result;
        } else if (op == ">=") {
            for (size_t i = 0; i < n; ++i) {
                result[i] = model_val[i] >= val;
            }
            return result;
        } else {
            throw invalid_argument("Unsupported operator for '" + column + "'");
        }
    } else if (column == "chain" || column == "altloc" || column == "insertres") {
        const vector<array<char, 2>> *model_val = nullptr;
        if (column == "altloc") model_val = &model.get_alterloc();
        else if (column == "insertres") model_val = &model.get_insertres();
        if (op == "==") {
            for (size_t i = 0; i < n; ++i) {
                if (column == "chain") {
                    result[i] = model.get_chain_id(i) == values[0];
                } else {
                    result[i] = (*model_val)[i][0] == values[0][0];
                }
            }
        } else if (op == "!=") {
            for (size_t i = 0; i < n; ++i) {
                if (column == "chain") {
                    result[i] = model.get_chain_id(i) != values[0];
                } else {
                    result[i] = (*model_val)[i][0] != values[0][0];
                }
            }
        }
        else if (op == "isin") {
            set<string> value_set(values.begin(), values.end());
            for (size_t i = 0; i < n; ++i) {
                string val = column == "chain"
                    ? model.get_chain_id(i)
                    : string((*model_val)[i].data(), strnlen((*model_val)[i].data(), 2));
                result[i] = value_set.count(val) > 0;
            }
        } else {
            throw invalid_argument("Unsupported operator for '" + column + "'");
        }
    } else {
        throw invalid_argument("Invalid column: " + column);
    }

    return result;
}

vector<bool> dist_under_index(const Model &model, vector<bool> selection, float distance) {
    vector<bool> result(selection.begin(), selection.end());
    if (selection.empty()) {
        return result;
    }

    const vector<float> &x = model.get_x();
    const vector<float> &y = model.get_y();
    const vector<float> &z = model.get_z();
    const float square_distance = distance * distance;

    if (distance <= 0.0f) {
        return result;
    }

    vector<int> selected_indices;
    selected_indices.reserve(selection.size());
    for (size_t i = 0; i < selection.size(); ++i) {
        if (selection[i]) {
            selected_indices.push_back(static_cast<int>(i));
        }
    }
    if (selected_indices.empty()) {
        return result;
    }

    const float inv_cell_size = 1.0f / distance;
    unordered_map<CellKey, vector<int>, CellKeyHash> grid;
    grid.reserve(selected_indices.size());
    for (int idx : selected_indices) {
        CellKey key{
            cell_index(x[idx], inv_cell_size),
            cell_index(y[idx], inv_cell_size),
            cell_index(z[idx], inv_cell_size),
        };
        grid[key].push_back(idx);
    }

    for (size_t i = 0; i < selection.size(); ++i) {
        if (result[i]) {
            continue;
        }

        const CellKey center{
            cell_index(x[i], inv_cell_size),
            cell_index(y[i], inv_cell_size),
            cell_index(z[i], inv_cell_size),
        };

        bool found = false;
        for (int dx = -1; dx <= 1 && !found; ++dx) {
            for (int dy = -1; dy <= 1 && !found; ++dy) {
                for (int dz = -1; dz <= 1; ++dz) {
                    const CellKey neighbor{center.x + dx, center.y + dy, center.z + dz};
                    auto it = grid.find(neighbor);
                    if (it == grid.end()) {
                        continue;
                    }
                    for (int j : it->second) {
                        const float sq_dist = calculate_square_distance(
                            x[i], y[i], z[i], x[j], y[j], z[j]
                        );
                        if (sq_dist < square_distance) {
                            result[i] = true;
                            found = true;
                            break;
                        }
                    }
                    if (found) {
                        break;
                    }
                }
            }
        }
    }
    return result;
}