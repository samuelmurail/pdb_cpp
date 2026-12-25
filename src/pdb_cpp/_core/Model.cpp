#include <cstring>
#include <iomanip>
#include <stdexcept>
#include <string>

#include "Model.h"
#include "select.h"
#include "geom.h"

using namespace std;

void Model::clear() {
    x_.clear();
    y_.clear();
    z_.clear();
    name_.clear();
    resname_.clear();
    resid_.clear();
    chain_.clear();
    occ_.clear();
    beta_.clear();
    alterloc_.clear();
    insertres_.clear();
    elem_.clear();
    num_.clear();
    field_.clear();
    uniqresid_.clear();
    extended_chain_.clear();
    has_contact_.clear();
}

size_t Model::size() const {
    return x_.size();
}

bool Model::addAtom(
    int num,
    const array<char, 5> &name_array,
    const array<char, 5> &resname_array,
    int res_id,
    const array<char, 2> &chain_array,
    float x, float y, float z, float occ, float beta,
    const array<char, 2> &alterloc = {' ', '\0'},
    const array<char, 5> &elem = {' ', ' ', ' ', ' ', '\0'},
    const array<char, 2> &insertres = {' ', '\0'},
    bool field = true,
    int uniqresid = 0) {

    field_.push_back(field);
    num_.push_back(num);
    name_.push_back(name_array);
    alterloc_.push_back(alterloc);
    resname_.push_back(resname_array);
    chain_.push_back(chain_array);
    insertres_.push_back(insertres);
    resid_.push_back(res_id);
    x_.push_back(x);
    y_.push_back(y);
    z_.push_back(z);
    occ_.push_back(occ);
    beta_.push_back(beta);
    elem_.push_back(elem);
    uniqresid_.push_back(uniqresid);
    if (!has_contact_.empty()) {
        has_contact_.push_back(false);
    }

    return true;
}

vector<bool> Model::simple_select_atoms(const string &column, const vector<string> &values, const string &op) const{
    return simple_select_atoms_model(*this, column, values, op);
}

vector<bool> Model::select_tokens(const Token &tokens) const {

    vector<bool> bool_list;
    vector<bool> new_bool_list;
    string logical;
    bool not_flag = false;
    bool has_operand = false;
    float distance = 0.0;

    // Case for simple selection
    if (tokens.is_list()) {
        const auto &token_list = tokens.as_list();
        if (!token_list.empty() && token_list[0].is_string()) {
            const string &first = token_list[0].as_string();

            // Case: simple operator-based or keyword-based selection
            if (KEYWORDS.count(first)) {
                if (token_list.size() < 2) {
                    throw invalid_argument("Invalid selection string: no value given for '" + first + "'");
                }
                for (size_t i = 1; i < token_list.size(); ++i) {
                    if (!token_list[i].is_string()) {
                        throw invalid_argument("Invalid selection string near '" + first + "'");
                    }
                }
                if (token_list.size() >= 3 && token_list[1].is_string() && is_operator(token_list[1].as_string())) {
                    // Pass every value after the operator so that extra ones
                    // ("resid == 795 800", "resid < 795:800") are rejected
                    // instead of silently dropped.
                    vector<string> values;
                    values.reserve(token_list.size() - 2);
                    for (size_t i = 2; i < token_list.size(); ++i) {
                        values.push_back(token_list[i].as_string());
                    }
                    return simple_select_atoms(first, values, token_list[1].as_string());
                } else {
                    vector<string> values;
                    values.reserve(token_list.size() - 1);
                    for (size_t i = 1; i < token_list.size(); ++i) {
                        values.push_back(token_list[i].as_string());
                    }
                    return simple_select_atoms(first, values, "isin");
                }
            }
        } 
    }

    // Nested structure
    if (!tokens.is_list()) {
        throw invalid_argument("Invalid selection string: unknown keyword '" + tokens.as_string() + "'");
    }
    const auto &nested_tokens = tokens.as_list();
    if (nested_tokens.empty()) {
        throw invalid_argument("Invalid selection string: empty selection");
    }
    for (size_t i = 0; i < nested_tokens.size(); ++i) {
        const Token &tok = nested_tokens[i];

        if (tok.is_string()) {
            string token_str = tok.as_string();
            if (token_str == "and" || token_str == "or") {
                if (!has_operand || !logical.empty() || not_flag) {
                    throw invalid_argument("Invalid selection string: misplaced '" + token_str + "'");
                }
                logical = token_str;
                bool_list = std::move(new_bool_list);
                new_bool_list.clear();
                continue;
            } else if (token_str == "not") {
                not_flag = !not_flag;
                continue;
            }
            else if (token_str == "within") {
                const auto &token_list = tokens.as_list();
                if (token_list.size() != 4 || !token_list[1].is_string()) {
                    throw invalid_argument("Invalid selection string: expected 'within <distance> of <selection>'");
                }
                distance = stof(token_list[1].as_string());
                new_bool_list = select_tokens(token_list[3]);
                return dist_under_index(*this, new_bool_list, distance);
            }
        }

        if (has_operand && logical.empty()) {
            throw invalid_argument("Invalid selection string: missing 'and'/'or' between terms");
        }
        new_bool_list = select_tokens(tok);
        has_operand = true;

        if (not_flag) {
            for (size_t j = 0; j < new_bool_list.size(); ++j) {
                new_bool_list[j] = !new_bool_list[j];
            }
            not_flag = false;
        }

        if (!logical.empty()) {
            const size_t n = bool_list.size();
            if (new_bool_list.size() != n) {
                throw runtime_error("Mismatched boolean vector sizes in logical operation.");
            }
            if (logical == "and") {
                // transform(bool_list.begin(), bool_list.end(), new_bool_list.begin(), new_bool_list.begin(), logical_and<bool>());
                for (size_t k = 0; k < bool_list.size(); ++k) {
                    new_bool_list[k] = bool_list[k] && new_bool_list[k];
                }
            }
            else if (logical == "or") {
                // transform(bool_list.begin(), bool_list.end(), new_bool_list.begin(), new_bool_list.begin(), logical_or<bool>());
                for (size_t k = 0; k < bool_list.size(); ++k) {
                    new_bool_list[k] = bool_list[k] || new_bool_list[k];
                }
            }
            logical.clear();
        }
    }

    if (!logical.empty() || not_flag) {
        throw invalid_argument("Invalid selection string: selection ends with an operator");
    }

    return new_bool_list;
}

vector<bool> Model::select_atoms(const string selection) const{
    Token parsed_selection = parse_selection(selection);
    return select_tokens(parsed_selection);
}

Model Model::select_index(const vector<bool> &indexes) const {
    if (indexes.size() != size()) {
        throw invalid_argument(
            "Selection mask length (" + to_string(indexes.size()) +
            ") does not match the number of atoms (" + to_string(size()) + ")");
    }
    Model selected;
    selected.clear();

    for (size_t i = 0; i < indexes.size(); ++i) {
        if (indexes[i]) {
            selected.addAtom(
                num_[i],
                name_[i],
                resname_[i],
                resid_[i],
                chain_[i],
                x_[i], y_[i], z_[i], occ_[i], beta_[i],
                alterloc_[i],
                elem_[i],
                insertres_[i],
                field_[i],
                uniqresid_[i]);
            selected.set_chain_id(selected.size() - 1, get_chain_id(i));
            if (!has_contact_.empty()) {
                selected.set_has_contact(selected.size() - 1, has_contact_[i]);
            }
        }
    }
    return selected;
}

vector<int> Model::get_index_select(const string selection) const{
    vector<bool> bool_indexes = select_atoms(selection);
    vector<int> indices;
    for (size_t i = 0; i < bool_indexes.size(); ++i) {
        if (bool_indexes[i]) {
            indices.push_back(i);
        }
    }
    return indices;
}

vector<array<char, 2>> Model::get_uniq_chain() const{
    unordered_set<string> uniq_chains;
    vector<array<char, 2>> uniq_chain;

    // Deduplicate on the full chain ID; note the returned fixed-size arrays
    // only hold the first character, use get_chain_str()-based helpers for
    // multi-character chain IDs.
    for (size_t i = 0; i < chain_.size(); ++i) {
        if (uniq_chains.insert(get_chain_id(i)).second) {
            uniq_chain.push_back(chain_[i]);
        }
    }

    return uniq_chain;

}

vector<string> Model::get_chain_str() const {
    vector<string> chains;
    chains.reserve(chain_.size());
    for (size_t i = 0; i < chain_.size(); ++i) {
        chains.push_back(get_chain_id(i));
    }
    return chains;
}

string Model::get_chain_id(size_t index) const {
    auto extended = extended_chain_.find(index);
    if (extended != extended_chain_.end()) {
        return extended->second;
    }
    if (index >= chain_.size() || chain_[index][0] == '\0' || chain_[index][0] == ' ') {
        return "";
    }
    return string(1, chain_[index][0]);
}

void Model::set_chain_id(size_t index, const string &value) {
    if (index >= chain_.size()) return;
    chain_[index] = {};
    if (!value.empty()) {
        chain_[index][0] = value[0];
    } else {
        chain_[index][0] = ' ';
    }
    if (value.size() > 1) {
        extended_chain_[index] = value;
    } else {
        extended_chain_.erase(index);
    }
}

void Model::set_has_contact(const vector<bool> &values) {
    if (values.size() != size()) {
        throw invalid_argument("has_contact must contain one boolean per atom");
    }
    has_contact_ = values;
}

float Model::distance(size_t i, size_t j) const{
    return calculate_distance(x_[i], y_[i], z_[i], x_[j], y_[j], z_[j]);
}

std::array<float, 3> Model::get_centroid() const {
    if (x_.empty()) {
        throw std::runtime_error("Cannot calculate centroid of empty model");
    }
    
    float sum_x = 0.0f, sum_y = 0.0f, sum_z = 0.0f;
    
    for (size_t i = 0; i < x_.size(); ++i) {
        sum_x += x_[i];
        sum_y += y_[i];
        sum_z += z_[i];
    }
    
    float n = static_cast<float>(x_.size());
    return {sum_x / n, sum_y / n, sum_z / n};
}

std::array<float, 3> Model::get_centroid(const std::vector<int>& indices) const {
    if (indices.empty()) {
        throw std::runtime_error("Cannot calculate centroid of empty selection");
    }
    
    float sum_x = 0.0f, sum_y = 0.0f, sum_z = 0.0f;
    
    for (int idx : indices) {
        if (idx < 0 || static_cast<size_t>(idx) >= x_.size()) {
            throw std::runtime_error("Index out of bounds in centroid calculation");
        }
        sum_x += x_[idx];
        sum_y += y_[idx];
        sum_z += z_[idx];
    }
    
    float n = static_cast<float>(indices.size());
    return {sum_x / n, sum_y / n, sum_z / n};
}