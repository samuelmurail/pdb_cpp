#include <algorithm>
#include <cstdint>
#include <cstring>

// Python bindings for the C++ core. Keep public behavior documented here so
// downstream wrappers and generated help stay easy to inspect.

#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include <pybind11/stl_bind.h>
#include "Model.h"
#include "Coor.h"
#include "TMalign_iface.h"
#include "align.h"
#include "geom.h"
#include "seq_align.h"
#include "format/encode.h"
#include "format/pdb.h"
#include "hbond.h"
#include "sasa.h"

namespace py = pybind11;

static std::string resolve_matrix_file(const std::string &matrix_file) {
    // Fall back to the packaged matrix so Python callers do not need to know
    // the resource path.
    if (!matrix_file.empty()) {
        return matrix_file;
    }
    py::module_ resources = py::module_::import("importlib.resources");
    py::object matrix_path = resources.attr("files")("pdb_cpp.data").attr("joinpath")("blosum62.txt");
    return py::str(matrix_path);
}

// ---------------------------------------------------------------------------
// Per-atom field <-> NumPy helpers.
//
// pybind11's stl.h would turn a std::vector into a Python list (one Python
// object per atom), and fixed-size char arrays into lists of 1-char strings.
// These helpers build NumPy arrays in a single tight loop instead.
// ---------------------------------------------------------------------------

constexpr int kArrayFlags = py::array::c_style | py::array::forcecast;
using IndexArray = py::array_t<int64_t, kArrayFlags>;

// Numeric columns are widened (float -> float64, int -> int64) so values and
// arithmetic match what the previous Python-list getters gave exactly.
template <typename Out, typename In>
static py::array_t<Out> column_to_numpy(const std::vector<In> &values) {
    py::array_t<Out> out(static_cast<py::ssize_t>(values.size()));
    Out *dst = out.mutable_data();
    for (size_t i = 0; i < values.size(); ++i) {
        dst[i] = static_cast<Out>(values[i]);
    }
    return out;
}

static py::array_t<double> to_numpy(const std::vector<float> &v) { return column_to_numpy<double>(v); }
static py::array_t<int64_t> to_numpy(const std::vector<int> &v) { return column_to_numpy<int64_t>(v); }
static py::array_t<bool> to_numpy(const std::vector<bool> &v) { return column_to_numpy<bool>(v); }

// Fixed-size char fields -> NumPy bytes array (dtype S<N>), each entry cut at
// its first NUL like the Python-side string conversion does.
template <size_t N>
static py::array chars_to_numpy(const std::vector<std::array<char, N>> &values) {
    py::array out(py::dtype("S" + std::to_string(N)),
                  std::vector<py::ssize_t>{static_cast<py::ssize_t>(values.size())});
    char *dst = static_cast<char *>(out.mutable_data());
    std::memset(dst, 0, values.size() * N);
    for (size_t i = 0; i < values.size(); ++i) {
        const auto &v = values[i];
        const auto len = static_cast<size_t>(std::find(v.begin(), v.end(), '\0') - v.begin());
        std::memcpy(dst + i * N, v.data(), len);
    }
    return out;
}

// Write values[k] at indices[k]; a single value is broadcast to all indices.
// Calls the object's own per-index setter, so behaviour matches set_<field>.
template <typename Obj>
static void check_bulk_args(const Obj &obj, const IndexArray &indices, size_t n_values) {
    const auto n = static_cast<size_t>(indices.size());
    if (n_values != 1 && n_values != n) {
        throw py::value_error("Value length must match indexed selection length");
    }
    const int64_t *idx = indices.data();
    const auto size = static_cast<int64_t>(obj.size());
    for (size_t k = 0; k < n; ++k) {
        if (idx[k] < 0 || idx[k] >= size) {
            throw py::index_error("Index " + std::to_string(idx[k]) +
                                  " out of range for field of length " + std::to_string(size));
        }
    }
}

// An (n, 3) array, or an empty one when n == 0.
static void require_xyz(const py::array_t<double, kArrayFlags> &array, size_t n, const char *name) {
    const bool empty_ok = n == 0 && array.size() == 0;
    if (!empty_ok && (array.ndim() != 2 || array.shape(1) != 3 || static_cast<size_t>(array.shape(0)) != n)) {
        throw py::value_error(std::string(name) + " must have shape (" + std::to_string(n) + ", 3)");
    }
}

static py::array_t<double> vector_to_numpy(const std::vector<double> &values) {
    py::array_t<double> out(static_cast<py::ssize_t>(values.size()));
    if (!values.empty()) {
        std::memcpy(out.mutable_data(), values.data(), values.size() * sizeof(double));
    }
    return out;
}

// Flattened xyz triplets -> (n, 3) array.
static py::array_t<double> xyz_to_numpy(const std::vector<double> &flat) {
    py::array_t<double> out({static_cast<py::ssize_t>(flat.size() / 3), static_cast<py::ssize_t>(3)});
    if (!flat.empty()) {
        std::memcpy(out.mutable_data(), flat.data(), flat.size() * sizeof(double));
    }
    return out;
}

template <typename Obj, typename T>
static auto bulk_setter(void (Obj::*setter)(size_t, T)) {
    return [setter](Obj &obj, const IndexArray &indices, const py::array_t<T, kArrayFlags> &values) {
        const auto n_values = static_cast<size_t>(values.size());
        check_bulk_args(obj, indices, n_values);
        const int64_t *idx = indices.data();
        const T *val = values.data();
        for (py::ssize_t k = 0; k < indices.size(); ++k) {
            (obj.*setter)(static_cast<size_t>(idx[k]), val[n_values == 1 ? 0 : k]);
        }
    };
}

template <typename Obj>
static auto bulk_str_setter(void (Obj::*setter)(size_t, const std::string &)) {
    return [setter](Obj &obj, const IndexArray &indices, const std::vector<std::string> &values) {
        check_bulk_args(obj, indices, values.size());
        const int64_t *idx = indices.data();
        for (py::ssize_t k = 0; k < indices.size(); ++k) {
            (obj.*setter)(static_cast<size_t>(idx[k]), values[values.size() == 1 ? 0 : k]);
        }
    };
}

PYBIND11_MODULE(core, m) {
    py::module_ format_module = m.def_submodule("format", "Coordinate file format helpers");
    py::module_ pdb_module = format_module.def_submodule("pdb", "PDB format helpers");
    pdb_module.def(
        "get_pdb_string",
        &get_pdb_string,
        py::arg("coor"),
        "Serialize a Coor object to a PDB-formatted string"
    );

    // Model exposes the atom arrays for the active frame and in-place setters.
    py::class_<Model>(m, "Model")
        .def(py::init<>())
        .def("clear", &Model::clear)
        .def("size", &Model::size)
        .def("addAtom", &Model::addAtom)
        .def("select_atoms", &Model::select_atoms)
        // Numeric getters return NumPy arrays (float64 / int64 / bool copies).
        .def("get_x", [](const Model &m) { return to_numpy(m.get_x()); })
        .def("get_y", [](const Model &m) { return to_numpy(m.get_y()); })
        .def("get_z", [](const Model &m) { return to_numpy(m.get_z()); })
        .def("get_occ", [](const Model &m) { return to_numpy(m.get_occ()); })
        .def("get_beta", [](const Model &m) { return to_numpy(m.get_beta()); })
        .def("get_num", [](const Model &m) { return to_numpy(m.get_num()); })
        .def("get_resid", [](const Model &m) { return to_numpy(m.get_resid()); })
        .def("get_uniqresid", [](const Model &m) { return to_numpy(m.get_uniqresid()); })
        .def("get_field", [](const Model &m) { return to_numpy(m.get_field()); })
        .def("get_has_contact", [](const Model &m) { return to_numpy(m.get_has_contact()); })
        // Char fields: lists of characters (legacy) and NumPy bytes arrays (fast).
        .def("get_name", &Model::get_name)
        .def("get_resname", &Model::get_resname)
        .def("get_chain", &Model::get_chain)
        .def("get_chain_str", &Model::get_chain_str)
        .def("get_alterloc", &Model::get_alterloc)
        .def("get_insertres", &Model::get_insertres)
        .def("get_elem", &Model::get_elem)
        .def("get_name_array", [](const Model &m) { return chars_to_numpy(m.get_name()); })
        .def("get_resname_array", [](const Model &m) { return chars_to_numpy(m.get_resname()); })
        .def("get_elem_array", [](const Model &m) { return chars_to_numpy(m.get_elem()); })
        .def("get_chain_array", [](const Model &m) { return chars_to_numpy(m.get_chain()); })
        .def("get_alterloc_array", [](const Model &m) { return chars_to_numpy(m.get_alterloc()); })
        .def("get_insertres_array", [](const Model &m) { return chars_to_numpy(m.get_insertres()); })
        // Bulk setters: (indices, values), a single value is broadcast.
        .def("set_x_many", bulk_setter(&Model::set_x), py::arg("indices"), py::arg("values"))
        .def("set_y_many", bulk_setter(&Model::set_y), py::arg("indices"), py::arg("values"))
        .def("set_z_many", bulk_setter(&Model::set_z), py::arg("indices"), py::arg("values"))
        .def("set_beta_many", bulk_setter(&Model::set_beta), py::arg("indices"), py::arg("values"))
        .def("set_occ_many", bulk_setter(&Model::set_occ), py::arg("indices"), py::arg("values"))
        .def("set_num_many", bulk_setter(&Model::set_num), py::arg("indices"), py::arg("values"))
        .def("set_resid_many", bulk_setter(&Model::set_resid), py::arg("indices"), py::arg("values"))
        .def("set_uniqresid_many", bulk_setter(&Model::set_uniqresid), py::arg("indices"), py::arg("values"))
        .def("set_has_contact_at_many",
             bulk_setter(static_cast<void (Model::*)(size_t, bool)>(&Model::set_has_contact)),
             py::arg("indices"), py::arg("values"))
        .def("set_name_many", bulk_str_setter(&Model::set_name), py::arg("indices"), py::arg("values"))
        .def("set_resname_many", bulk_str_setter(&Model::set_resname), py::arg("indices"), py::arg("values"))
        .def("set_elem_many", bulk_str_setter(&Model::set_elem), py::arg("indices"), py::arg("values"))
        .def("set_chain_many", bulk_str_setter(&Model::set_chain), py::arg("indices"), py::arg("values"))
        .def("set_alterloc_many", bulk_str_setter(&Model::set_alterloc), py::arg("indices"), py::arg("values"))
        .def("set_insertres_many", bulk_str_setter(&Model::set_insertres), py::arg("indices"), py::arg("values"))
        .def("set_x", &Model::set_x)
        .def("set_y", &Model::set_y)
        .def("set_z", &Model::set_z)
        .def("set_num", &Model::set_num)
        .def("set_beta", &Model::set_beta)
        .def("set_occ", &Model::set_occ)
        .def("set_resid", &Model::set_resid)
        .def("set_uniqresid", &Model::set_uniqresid)
        .def("set_name", &Model::set_name)
        .def("set_resname", &Model::set_resname)
        .def("set_elem", &Model::set_elem)
        .def("set_chain", &Model::set_chain)
        .def("set_has_contact", static_cast<void (Model::*)(const std::vector<bool> &)>(&Model::set_has_contact))
        .def("set_has_contact_at", static_cast<void (Model::*)(size_t, bool)>(&Model::set_has_contact))
        .def("set_alterloc", &Model::set_alterloc)
        .def("set_insertres", &Model::set_insertres)
        .def("get_centroid", static_cast<std::array<float, 3> (Model::*)() const>(&Model::get_centroid),
             "Calculate centroid of all atoms in the model")
        .def("get_centroid", static_cast<std::array<float, 3> (Model::*)(const std::vector<int>&) const>(&Model::get_centroid),
             py::arg("indices"), "Calculate centroid of atoms at specified indices")
        // Additional Model methods should be bound here as the Python API grows.
        ;
    // Coor owns multiple frames and mirrors the selection/alignment API.
    py::class_<Coor>(m, "Coor")
        .def_property("active_model", &Coor::get_active_model, &Coor::set_active_model)
        .def(py::init<>())
        .def(py::init(
            [](const std::string &filename, const std::string &format) {
                Coor c;
                c.read(filename, format);
                return c;
            }),
            py::arg("filename"), py::arg("format") = "",
            "Construct a Coor from a file; format can be 'pdb', 'cif', 'pqr', or 'gro' (default: infer from extension)")
        .def("read", &Coor::read,
            py::arg("filename"), py::arg("format") = "",
            "Read a structure file; format can be 'pdb', 'cif', 'pqr', or 'gro' (default: infer from extension)")
        .def("write", &Coor::write)
        .def("clear", &Coor::clear)
        .def("size", &Coor::size)
        .def("add_Model", &Coor::add_Model)
        .def("remove_model", &Coor::remove_model, py::arg("index"),
             "Remove a model by zero-based index. Raises IndexError if out of range.")
        .def("get_Models", &Coor::get_Models)
        .def("get_all_Models", &Coor::get_all_Models)
        .def("model_size", &Coor::model_size)
        // Per-atom getters; frame=-1 (default) means the active model.
        // Numeric getters return NumPy arrays (float64 / int64 / bool copies).
        .def("get_x",         [](const Coor &c, long f) { return to_numpy(c.get_x(f)); },         py::arg("frame") = -1)
        .def("get_y",         [](const Coor &c, long f) { return to_numpy(c.get_y(f)); },         py::arg("frame") = -1)
        .def("get_z",         [](const Coor &c, long f) { return to_numpy(c.get_z(f)); },         py::arg("frame") = -1)
        .def("get_beta",      [](const Coor &c, long f) { return to_numpy(c.get_beta(f)); },      py::arg("frame") = -1)
        .def("get_occ",       [](const Coor &c, long f) { return to_numpy(c.get_occ(f)); },       py::arg("frame") = -1)
        .def("get_num",       [](const Coor &c, long f) { return to_numpy(c.get_num(f)); },       py::arg("frame") = -1)
        .def("get_resid",     [](const Coor &c, long f) { return to_numpy(c.get_resid(f)); },     py::arg("frame") = -1)
        .def("get_uniqresid", [](const Coor &c, long f) { return to_numpy(c.get_uniqresid(f)); }, py::arg("frame") = -1)
        .def("get_has_contact", [](const Coor &c, long f) { return to_numpy(c.get_has_contact(f)); }, py::arg("frame") = -1)
        // Char fields: lists of characters (legacy) and NumPy bytes arrays (fast).
        .def("get_name",      static_cast<const std::vector<std::array<char, 5>> &(Coor::*)(long) const>(&Coor::get_name),      py::arg("frame") = -1)
        .def("get_resname",   static_cast<const std::vector<std::array<char, 5>> &(Coor::*)(long) const>(&Coor::get_resname),   py::arg("frame") = -1)
        .def("get_elem",      static_cast<const std::vector<std::array<char, 5>> &(Coor::*)(long) const>(&Coor::get_elem),      py::arg("frame") = -1)
        .def("get_chain",     static_cast<const std::vector<std::array<char, 2>> &(Coor::*)(long) const>(&Coor::get_chain),     py::arg("frame") = -1)
        .def("get_chain_str", &Coor::get_chain_str, py::arg("frame") = -1)
        .def("get_alterloc",  static_cast<const std::vector<std::array<char, 2>> &(Coor::*)(long) const>(&Coor::get_alterloc),  py::arg("frame") = -1)
        .def("get_insertres", static_cast<const std::vector<std::array<char, 2>> &(Coor::*)(long) const>(&Coor::get_insertres), py::arg("frame") = -1)
        .def("get_name_array",      [](const Coor &c, long f) { return chars_to_numpy(c.get_name(f)); },      py::arg("frame") = -1)
        .def("get_resname_array",   [](const Coor &c, long f) { return chars_to_numpy(c.get_resname(f)); },   py::arg("frame") = -1)
        .def("get_elem_array",      [](const Coor &c, long f) { return chars_to_numpy(c.get_elem(f)); },      py::arg("frame") = -1)
        .def("get_chain_array",     [](const Coor &c, long f) { return chars_to_numpy(c.get_chain(f)); },     py::arg("frame") = -1)
        .def("get_alterloc_array",  [](const Coor &c, long f) { return chars_to_numpy(c.get_alterloc(f)); },  py::arg("frame") = -1)
        .def("get_insertres_array", [](const Coor &c, long f) { return chars_to_numpy(c.get_insertres(f)); }, py::arg("frame") = -1)
        // Bulk setters on the active model: (indices, values), a single value is broadcast.
        .def("set_x_many",         bulk_setter(&Coor::set_x),         py::arg("indices"), py::arg("values"))
        .def("set_y_many",         bulk_setter(&Coor::set_y),         py::arg("indices"), py::arg("values"))
        .def("set_z_many",         bulk_setter(&Coor::set_z),         py::arg("indices"), py::arg("values"))
        .def("set_beta_many",      bulk_setter(&Coor::set_beta),      py::arg("indices"), py::arg("values"))
        .def("set_occ_many",       bulk_setter(&Coor::set_occ),       py::arg("indices"), py::arg("values"))
        .def("set_num_many",       bulk_setter(&Coor::set_num),       py::arg("indices"), py::arg("values"))
        .def("set_resid_many",     bulk_setter(&Coor::set_resid),     py::arg("indices"), py::arg("values"))
        .def("set_uniqresid_many", bulk_setter(&Coor::set_uniqresid), py::arg("indices"), py::arg("values"))
        .def("set_has_contact_at_many", bulk_setter(&Coor::set_has_contact_at), py::arg("indices"), py::arg("values"))
        .def("set_name_many",      bulk_str_setter(&Coor::set_name),      py::arg("indices"), py::arg("values"))
        .def("set_resname_many",   bulk_str_setter(&Coor::set_resname),   py::arg("indices"), py::arg("values"))
        .def("set_elem_many",      bulk_str_setter(&Coor::set_elem),      py::arg("indices"), py::arg("values"))
        .def("set_chain_many",     bulk_str_setter(&Coor::set_chain),     py::arg("indices"), py::arg("values"))
        .def("set_alterloc_many",  bulk_str_setter(&Coor::set_alterloc),  py::arg("indices"), py::arg("values"))
        .def("set_insertres_many", bulk_str_setter(&Coor::set_insertres), py::arg("indices"), py::arg("values"))
        // Per-atom setters for the active model; these mutate the underlying storage.
        .def("set_x",         &Coor::set_x)
        .def("set_y",         &Coor::set_y)
        .def("set_z",         &Coor::set_z)
        .def("set_beta",      &Coor::set_beta)
        .def("set_occ",       &Coor::set_occ)
        .def("set_num",       &Coor::set_num)
        .def("set_resid",     &Coor::set_resid)
        .def("set_uniqresid", &Coor::set_uniqresid)
        .def("set_name",      &Coor::set_name)
        .def("set_resname",   &Coor::set_resname)
        .def("set_elem",      &Coor::set_elem)
        .def("set_chain",     &Coor::set_chain)
        .def("set_has_contact", &Coor::set_has_contact)
        .def("set_has_contact_at", &Coor::set_has_contact_at)
        .def("set_alterloc",  &Coor::set_alterloc)
        .def("set_insertres", &Coor::set_insertres)
        .def_readwrite("conect", &Coor::conect)
        .def_readwrite("crystal_pack", &Coor::crystal_pack,
            "Access crystallographic data (CRYST1 records) for this structure")
        .def("select_atoms", &Coor::select_atoms, 
            py::arg("selection"), py::arg("frame") = 0, // Specify default value for `frame`
            "Select atoms based on a selection string and an optional frame index")
        .def("get_index_select", &Coor::get_index_select,
            py::arg("selection"), py::arg("frame") = 0, // Specify default value for `frame`
            "Get indices of atoms based on a selection string and an optional frame index")
        .def("select_bool_index", &Coor::select_bool_index)
        .def("get_uniq_chain", &Coor::get_uniq_chain)
        .def("get_uniq_chain_str", &Coor::get_uniq_chain_str)
        .def("get_aa_sequences", &Coor::get_aa_sequences, 
            py::arg("gap_in_seq") = true, py::arg("frame") = 0, // Specify default values for `gap_in_seq` and `frame`
            "Get the amino acid sequence, optionally including gaps and specifying a frame index")
        .def("get_aa_sequences_dl", &Coor::get_aa_sequences_dl,
            py::arg("gap_in_seq") = true, py::arg("frame") = 0,
            "Get the amino acid sequence with D-residues encoded as lowercase")
        .def("get_aa_seq", &Coor::get_aa_seq,
            py::arg("gap_in_seq") = true, py::arg("frame") = 0,
            "Get amino-acid sequences per chain")
        .def("get_aa_DL_seq", &Coor::get_aa_DL_seq,
            py::arg("gap_in_seq") = true, py::arg("frame") = 0,
            "Get amino-acid sequences with D-residues encoded as lowercase")
        .def("get_aa_na_seq", &Coor::get_aa_na_seq,
            py::arg("gap_in_seq") = true, py::arg("frame") = 0,
            "Get amino-acid and nucleic-acid sequences per chain")
        .def("remove_incomplete_backbone_residues", &Coor::remove_incomplete_backbone_residues,
            py::arg("back_atom") = std::vector<std::string>{"CA", "C", "N", "O"},
            "Remove residues with incomplete backbone atoms")
        // Selection and sequence helpers are intentionally bound close to the core.
        ;

    m.def("distance_matrix",
        [](py::array_t<float, py::array::c_style | py::array::forcecast> a,
           py::array_t<float, py::array::c_style | py::array::forcecast> b) {
            if (a.ndim() != 2 || b.ndim() != 2 || a.shape(1) != 3 || b.shape(1) != 3) {
                throw std::runtime_error("Inputs must be 2D arrays with shape (N, 3) and (M, 3)");
            }
            const auto n = static_cast<size_t>(a.shape(0));
            const auto m = static_cast<size_t>(b.shape(0));
            py::array_t<float> out({n, m});
            const float *a_ptr = static_cast<const float *>(a.data());
            const float *b_ptr = static_cast<const float *>(b.data());
            float *out_ptr = static_cast<float *>(out.mutable_data());
            distance_matrix(a_ptr, n, b_ptr, m, out_ptr);
            return out;
        },
        py::arg("xyz_a"),
        py::arg("xyz_b"),
        "Compute a pairwise distance matrix between two coordinate sets");

    m.def("compute_dihedrals",
        [](py::array_t<float, py::array::c_style | py::array::forcecast> pts) {
            if (pts.ndim() != 2 || pts.shape(1) != 3)
                throw std::runtime_error("Input must be a 2D array with shape (N, 3)");
            const auto n = static_cast<size_t>(pts.shape(0));
            if (n < 4) return py::array_t<float>(py::array::ShapeContainer{0});
            py::array_t<float> out(py::array::ShapeContainer{n - 3});
            compute_dihedrals(pts.data(), n, out.mutable_data());
            return out;
        },
        py::arg("pts"),
        R"doc(
Compute all consecutive dihedral angles from an ordered (N, 3) float array.

Parameters
----------
pts : ndarray, shape (N, 3)
    Ordered 3-D coordinates (e.g. consecutive CA positions).

Returns
-------
ndarray, shape (N-3,)
    Dihedral angles in degrees.  Returns an empty array when N < 4.
)doc");

    m.def(
        "compute_sasa",
        [](const Model &model,
           float probe_radius,
           std::size_t n_points,
           bool include_hydrogen,
           bool by_atom,
           int n_threads) {
            SasaResult result;
            {
                py::gil_scoped_release release;
                result = compute_sasa(model, probe_radius, n_points, include_hydrogen, n_threads);
            }

            py::dict out;
            out["total"] = result.total;
            out["probe_radius"] = probe_radius;
            out["n_points"] = n_points;
            out["include_hydrogen"] = include_hydrogen;
            if (by_atom) {
                py::array_t<double> atom_areas(result.atom_areas.size());
                std::memcpy(
                    atom_areas.mutable_data(),
                    result.atom_areas.data(),
                    result.atom_areas.size() * sizeof(double));
                out["atom_areas"] = atom_areas;
            }
            return out;
        },
        py::arg("model"),
        py::arg("probe_radius") = 1.4f,
        py::arg("n_points") = 960,
        py::arg("include_hydrogen") = false,
        py::arg("by_atom") = false,
        py::arg("n_threads") = 0,
        "Compute solvent-accessible surface area for one Model with a Shrake-Rupley sampler. "
        "n_threads <= 0 uses PDB_CPP_NUM_THREADS or all hardware threads.");

    m.def(
        "surface_dots",
        [](py::array_t<double, kArrayFlags> coords,
           py::array_t<double, kArrayFlags> radii,
           double dots_per_sq_angstrom,
           int n_threads) {
            const auto atom_count = static_cast<size_t>(radii.size());
            require_xyz(coords, atom_count, "coords");
            SurfaceDots dots;
            {
                py::gil_scoped_release release;
                dots = compute_surface_dots(coords.data(), radii.data(), atom_count,
                                            dots_per_sq_angstrom, n_threads);
            }
            return py::make_tuple(
                xyz_to_numpy(dots.points), xyz_to_numpy(dots.normals), vector_to_numpy(dots.weights));
        },
        py::arg("coords"), py::arg("radii"), py::arg("dots_per_sq_angstrom"), py::arg("n_threads") = 0,
        "Accessible surface dots of spheres: returns (points (n, 3), normals (n, 3), weights (n,))");

    m.def(
        "surface_interface_mask",
        [](py::array_t<double, kArrayFlags> points,
           py::array_t<double, kArrayFlags> blocker_coords,
           py::array_t<double, kArrayFlags> blocker_radii) {
            const auto point_count = static_cast<size_t>(points.size() / 3);
            const auto blocker_count = static_cast<size_t>(blocker_radii.size());
            require_xyz(points, point_count, "points");
            require_xyz(blocker_coords, blocker_count, "blocker_coords");
            std::vector<std::uint8_t> mask;
            {
                py::gil_scoped_release release;
                mask = surface_interface_mask(points.data(), point_count, blocker_coords.data(),
                                              blocker_radii.data(), blocker_count);
            }
            py::array_t<bool> out(static_cast<py::ssize_t>(mask.size()));
            std::copy(mask.begin(), mask.end(), out.mutable_data());
            return out;
        },
        py::arg("points"), py::arg("blocker_coords"), py::arg("blocker_radii"),
        "Boolean mask of points lying strictly inside any blocker sphere");

    m.def(
        "nearest_surface_scores",
        [](py::array_t<double, kArrayFlags> source_points,
           py::array_t<double, kArrayFlags> source_normals,
           py::array_t<double, kArrayFlags> source_weights,
           py::array_t<double, kArrayFlags> target_points,
           py::array_t<double, kArrayFlags> target_normals,
           double search_radius) {
            const auto source_count = static_cast<size_t>(source_weights.size());
            const auto target_count = static_cast<size_t>(target_points.size() / 3);
            require_xyz(source_points, source_count, "source_points");
            require_xyz(source_normals, source_count, "source_normals");
            require_xyz(target_points, target_count, "target_points");
            require_xyz(target_normals, target_count, "target_normals");
            SurfaceScores scores;
            {
                py::gil_scoped_release release;
                scores = nearest_surface_scores(
                    source_points.data(), source_normals.data(), source_weights.data(), source_count,
                    target_points.data(), target_normals.data(), target_count, search_radius);
            }
            return py::make_tuple(vector_to_numpy(scores.scores), vector_to_numpy(scores.weights),
                                  vector_to_numpy(scores.distances));
        },
        py::arg("source_points"), py::arg("source_normals"), py::arg("source_weights"),
        py::arg("target_points"), py::arg("target_normals"), py::arg("search_radius"),
        "Score each source dot against its nearest target dot within search_radius: "
        "returns (scores, weights, distances)");
    // Bind the TM-align secondary-structure helper.
    m.def("compute_SS",
        static_cast<std::vector<std::vector<std::string>>(*)(const Coor&, bool)>(&compute_SS),
        py::arg("coor"),
        py::arg("gap_in_seq") = false,
        "Compute secondary structure for all models in a Coor object");

    // Result object returned by the TM-align wrapper.
    py::class_<TMalignResult>(m, "TMalignResult")
        .def_readonly("TM1", &TMalignResult::TM1)
        .def_readonly("TM2", &TMalignResult::TM2)
        .def_readonly("TM_ali", &TMalignResult::TM_ali)
        .def_readonly("rmsd", &TMalignResult::rmsd)
        .def_readonly("L_ali", &TMalignResult::L_ali)
        .def_readonly("Liden", &TMalignResult::Liden)
        .def_readonly("seqM", &TMalignResult::seqM)
        .def_readonly("seqxA", &TMalignResult::seqxA)
        .def_readonly("seqyA", &TMalignResult::seqyA)
        .def_readonly("translation", &TMalignResult::translation)
        .def_readonly("rotation", &TMalignResult::rotation);

    // Bind the TM-align based CA alignment helper.
    m.def("tmalign_ca",
        &tmalign_CA,
        py::arg("coor_1"),
        py::arg("coor_2"),
        py::arg("chain_1") = std::vector<std::string>{"A"},
        py::arg("chain_2") = std::vector<std::string>{"A"},
        py::arg("mm") = 0,
        py::arg("include_transform") = false,
        "Align CA atoms of selected chains using the TM-align core from USalign");

    // Alignment structure returned by the sequence-alignment helpers.
    py::class_<Alignment_cpp>(m, "Alignment_cpp")
        .def(py::init<>())  // Default constructor
        .def_readwrite("seq1", &Alignment_cpp::seq1, "Aligned sequence 1")
        .def_readwrite("seq2", &Alignment_cpp::seq2, "Aligned sequence 2")
        .def_readwrite("score", &Alignment_cpp::score, "Alignment score");

    // Bind the align function
    m.def("sequence_align",
        [](const std::string &seq1,
           const std::string &seq2,
           const std::string &matrix_file,
           int gap_cost,
           int gap_ext) {
            return sequence_align(seq1, seq2, resolve_matrix_file(matrix_file), gap_cost, gap_ext);
        },
        py::arg("seq1"),
        py::arg("seq2"),
        py::arg("matrix_file") = "",
        py::arg("GAP_COST") = -11,
        py::arg("GAP_EXT") = -1,
        py::return_value_policy::take_ownership,  // Python takes ownership of the returned pointer
        "Align two sequences using a substitution matrix and gap penalties");

    m.def("sequence_align_nucleic",
        &sequence_align_nucleic,
        py::arg("seq1"),
        py::arg("seq2"),
        py::arg("match_score") = 5.0,
        py::arg("mismatch_score") = 0.0,
        py::arg("gap_open") = -4.0,
        py::arg("gap_extend") = -0.5,
        py::return_value_policy::take_ownership,
        "Align nucleotide sequences with DockQ-compatible affine-gap scoring");

    // Bind the get_common_atoms function
    m.def("get_common_atoms",
        [](const Coor &coor_1,
           const Coor &coor_2,
           const std::vector<std::string> &chain_1,
           const std::vector<std::string> &chain_2,
           const std::vector<std::string> &back_names,
           const std::string &matrix_file,
           bool identical_only) {
            return get_common_atoms(
                coor_1,
                coor_2,
                chain_1,
                chain_2,
                back_names,
                resolve_matrix_file(matrix_file),
                identical_only
            );
        },
        py::arg("coor_1"),
        py::arg("coor_2"),
        py::arg("chain_1") = std::vector<std::string>{"A"},
        py::arg("chain_2") = std::vector<std::string>{"A"},
        py::arg("back_names") = std::vector<std::string>{"C", "N", "O", "CA"},
        py::arg("matrix_file") = "",
        py::arg("identical_only") = false,
        "Get common atoms between two Coor objects based on sequence alignment");

    // Bind the coor_align function
    m.def("coor_align",
        &coor_align,
        py::arg("coor_1"),
        py::arg("coor_2"),
        py::arg("index_1"),
        py::arg("index_2"),
        py::arg("frame_ref") = 0,
        "Align two coordinate structures using quaternion-based rotation");

    m.def("rmsd",
        [](const Coor &coor_1,
           const Coor &coor_2,
           const std::vector<int> &index_1,
           const std::vector<int> &index_2,
           int frame_ref) {
            if (frame_ref < 0 || static_cast<size_t>(frame_ref) >= coor_2.model_size()) {
                throw std::runtime_error(
                    "Reference frame index is larger than the number of frames in the reference structure"
                );
            }
            if (index_1.empty() || index_2.empty()) {
                throw std::runtime_error("No atoms selected for RMSD calculation");
            }
            if (index_1.size() != index_2.size()) {
                throw std::runtime_error("Index lists must have the same length");
            }

            const Model ref_model = coor_2.get_Models(frame_ref);
            std::vector<float> rmsd_values;
            rmsd_values.reserve(coor_1.model_size());
            for (size_t model_index = 0; model_index < coor_1.model_size(); ++model_index) {
                const Model model = coor_1.get_Models(static_cast<int>(model_index));
                rmsd_values.push_back(::rmsd(model, ref_model, index_1, index_2));
            }
            return rmsd_values;
        },
        py::arg("coor_1"),
        py::arg("coor_2"),
        py::arg("index_1"),
        py::arg("index_2"),
        py::arg("frame_ref") = 0,
        "Compute RMSD values for all models in coor_1 against one reference model in coor_2.");
    
    m.def("align_seq_based",
        [](Coor &coor_1,
           const Coor &coor_2,
           const std::vector<std::string> &chain_1,
           const std::vector<std::string> &chain_2,
           const std::vector<std::string> &back_names,
           const std::string &matrix_file,
           int frame_ref,
           bool identical_only) {
            return align_seq_based(
                coor_1,
                coor_2,
                chain_1,
                chain_2,
                back_names,
                resolve_matrix_file(matrix_file),
                frame_ref,
                identical_only
            );
        },
        py::arg("coor_1"),
        py::arg("coor_2"),
        py::arg("chain_1") = std::vector<std::string>{"A"},
        py::arg("chain_2") = std::vector<std::string>{"A"},
        py::arg("back_names") = std::vector<std::string>{"C", "N", "O", "CA"},
        py::arg("matrix_file") = "",
        py::arg("frame_ref") = 0,
        py::arg("identical_only") = false,
        "Align two coordinate structures using sequence based alignment; "
        "with identical_only=True only identical aligned residues are used");

    m.def("align_index_based",
        [](Coor &coor_1,
           const Coor &coor_2,
           const std::vector<int> &index_1,
           const std::vector<int> &index_2,
           int frame_ref) {
            return align_index_based(
                coor_1,
                coor_2,
                index_1,
                index_2,
                frame_ref
            );
        },
        py::arg("coor_1"),
        py::arg("coor_2"),
        py::arg("index_1"),
        py::arg("index_2"),
        py::arg("frame_ref") = 0,
        "Align two coordinate structures using pre-computed atom index pairs, "
        "skipping the sequence-alignment step. Accepts non-sequential / "
        "non-contiguous index lists. Returns (rmsds, index_1, index_2).");

    m.def("align_chain_permutation",
        [](const Coor &coor_1,
           const Coor &coor_2,
           const std::vector<std::string> &back_names,
           const std::string &matrix_file,
           int frame_ref) {
            return align_chain_permutation(
                coor_1,
                coor_2,
                back_names,
                resolve_matrix_file(matrix_file),
                frame_ref
            );
        },
        py::arg("coor_1"),
        py::arg("coor_2"),
        py::arg("back_names") = std::vector<std::string>{"C", "N", "O", "CA"},
        py::arg("matrix_file") = "",
        py::arg("frame_ref") = 0,
        "Align structures by permuting chain order and selecting the best RMSD.");

    m.def("hy36encode",
        &hy36encode,
        py::arg("width"),
        py::arg("value"),
        "Encode a number using hybrid-36 with fixed width.");
    m.def("hy36decode",
        &hy36decode,
        py::arg("width"),
        py::arg("value"),
        "Decode a hybrid-36 string with fixed width.");

    // HBond result struct
    py::class_<HBond>(m, "HBond")
        .def_readonly("donor_resid",       &HBond::donor_resid)
        .def_readonly("donor_resname",     &HBond::donor_resname)
        .def_readonly("donor_chain",       &HBond::donor_chain)
        .def_readonly("donor_heavy_name",  &HBond::donor_heavy_name)
        .def_readonly("donor_h_name",      &HBond::donor_h_name)
        .def_readonly("donor_heavy_xyz",   &HBond::donor_heavy_xyz)
        .def_readonly("donor_h_xyz",       &HBond::donor_h_xyz)
        .def_readonly("acceptor_resid",    &HBond::acceptor_resid)
        .def_readonly("acceptor_resname",  &HBond::acceptor_resname)
        .def_readonly("acceptor_chain",    &HBond::acceptor_chain)
        .def_readonly("acceptor_name",     &HBond::acceptor_name)
        .def_readonly("acceptor_xyz",      &HBond::acceptor_xyz)
        .def_readonly("dist_DA",           &HBond::dist_DA)
        .def_readonly("dist_HA",           &HBond::dist_HA)
        .def_readonly("angle_DHA",         &HBond::angle_DHA)
        .def("__repr__", [](const HBond &hb) {
            return "<HBond " +
                hb.donor_chain + ":" + hb.donor_resname + std::to_string(hb.donor_resid) +
                " " + hb.donor_heavy_name + "-H···" +
                hb.acceptor_chain + ":" + hb.acceptor_resname + std::to_string(hb.acceptor_resid) +
                " " + hb.acceptor_name +
                " DA=" + std::to_string(hb.dist_DA).substr(0,5) +
                " HA=" + std::to_string(hb.dist_HA).substr(0,5) +
                " ang=" + std::to_string(hb.angle_DHA).substr(0,5) + ">";
        });

    // compute_hbonds: donors and acceptors are Model objects (sub-selections);
    // full_model is the complete frame needed for backbone H reconstruction.
    m.def("compute_hbonds",
        [](const Model &donor_model,
           const Model &acceptor_model,
           const Model &full_model,
           float dist_DA_cutoff,
           float dist_HA_cutoff,
           float angle_cutoff) {
            return compute_hbonds(donor_model, acceptor_model, full_model,
                                  dist_DA_cutoff, dist_HA_cutoff, angle_cutoff);
        },
        py::arg("donor_model"),
        py::arg("acceptor_model"),
        py::arg("full_model"),
        py::arg("dist_DA_cutoff") = 3.5f,
        py::arg("dist_HA_cutoff") = 2.5f,
        py::arg("angle_cutoff")   = 90.0f,
        R"doc(
Compute hydrogen bonds between two selections using Baker & Hubbard geometric criteria.

Parameters
----------
donor_model : Model
    Model containing potential donor atoms (a subselection of a frame).
acceptor_model : Model
    Model containing potential acceptor atoms (a subselection of a frame).
full_model : Model
    The complete frame used to reconstruct backbone N-H positions.
dist_DA_cutoff : float, optional
    Maximum donor-heavy to acceptor distance in Å (default 3.5).
dist_HA_cutoff : float, optional
    Maximum hydrogen to acceptor distance in Å (default 2.5).
angle_cutoff : float, optional
    Minimum D-H···A angle in degrees (default 90).

Returns
-------
list[HBond]
    List of detected hydrogen bonds with full geometry information.
)doc");

    // CrystalPack class for handling crystallographic metadata (CRYST1 records)
    py::class_<CrystalPack>(m, "CrystalPack")
        .def(py::init<>())
        .def("set_CRYST1_pdb", &CrystalPack::set_CRYST1_pdb,
            py::arg("line"),
            "Parse and set crystallographic data from a PDB CRYST1 record line")
        .def("get_pdb_crystal_pack", &CrystalPack::get_pdb_crystal_pack,
            "Generate a PDB CRYST1 record string from the stored crystallographic data")
        .def("clear", &CrystalPack::clear,
            "Clear all crystallographic data")
        .def("set_cell", &CrystalPack::set_cell,
            py::arg("a"), py::arg("b"), py::arg("c"),
            py::arg("alpha"), py::arg("beta"), py::arg("gamma"),
            py::arg("space_group") = "P 1", py::arg("z") = 1,
            "Set the unit cell (lengths in Angstrom, angles in degrees)")
        .def("has_cell", &CrystalPack::has_cell,
            "True when a complete unit cell is stored")
        .def_property_readonly("a", &CrystalPack::a)
        .def_property_readonly("b", &CrystalPack::b)
        .def_property_readonly("c", &CrystalPack::c)
        .def_property_readonly("alpha", &CrystalPack::alpha)
        .def_property_readonly("beta", &CrystalPack::beta)
        .def_property_readonly("gamma", &CrystalPack::gamma)
        .def_property_readonly("z", &CrystalPack::z)
        .def_property_readonly("space_group", &CrystalPack::space_group);

}
