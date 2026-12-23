# The `Coor` and `Model` objects

A `Coor` object holds one or more `Model` frames (for example the models of
an NMR ensemble or the frames of a trajectory). Only one model is *active* at
a time; most `Coor` properties return data for the active model.

## `Coor` properties

| Property          | Type            | Description                                   |
|-------------------|-----------------|-----------------------------------------------|
| `len`             | `int`           | Number of atoms in the active model           |
| `model_num`       | `int`           | Number of models                              |
| `models`          | `list[Model]`   | All models                                    |
| `active_model`    | `int`           | Index of the active model (read/write)        |
| `conect`          | `dict[int, list[int]]` | Bond records (atom number → bonded atom numbers), see [Bond records](io.md#bond-records-conect-struct-conn) |

## `Coor` methods

| Method                              | Returns        | Description                                       |
|-------------------------------------|----------------|---------------------------------------------------|
| `select_atoms(selection)`           | `Coor`         | Select atoms by string query (see [Atom selection](selection.md)) |
| `select_bool_index(bool_array)`     | `Coor`         | Select atoms by boolean mask (one bool per atom)  |
| `get_index_select(selection)`       | `list[int]`    | Atom indices matching a selection string          |
| `read(filename)`                    | `bool`         | Read a file into an existing `Coor` object        |
| `write(filename)`                   | —              | Write to PDB/mmCIF/PQR/GRO (by extension)         |
| `add_Model(model)`                  | —              | Append a `Model` to this `Coor`                   |
| `remove_model(index)`               | —              | Remove one model (zero-based index)               |
| `clear()`                           | —              | Remove all models                                 |
| `get_uniq_chain()`                  | `list`         | Unique chain IDs (char arrays)                    |
| `get_uniq_chain_str()`              | `list[str]`    | Unique chain IDs as Python strings                |
| `get_aa_seq(gap_in_seq=True)`       | `dict`         | Amino acid sequences per chain (see [Sequences](sequence.md)) |
| `get_aa_DL_seq()`                   | `dict`         | D/L amino acid sequences (D as lowercase)         |
| `get_aa_na_seq()`                   | `dict`         | Amino acid + nucleic acid sequences               |
| `remove_incomplete_backbone_residues()` | `Coor`     | Remove residues missing backbone atoms            |

## `Model` methods

| Method                              | Returns         | Description                                      |
|-------------------------------------|-----------------|--------------------------------------------------|
| `select_atoms(selection)`           | `list[bool]`    | Boolean mask of atoms matching selection         |
| `sasa(...)`                         | `dict`          | SASA total with optional per-atom/per-residue data |
| `addAtom(...)`                      | `bool`          | Add a single atom (see below)                    |
| `clear()`                           | —               | Remove all atoms from this model                 |
| `get_centroid(indices=None)`        | `ndarray(3,)`   | Centroid of all atoms, or of given indices       |

```{note}
`Model.select_atoms()` returns a **boolean mask**, unlike
`Coor.select_atoms()` which returns a new `Coor`.
```

`Model.addAtom()` takes positional arguments:
`num, name, resname, resid, chain, x, y, z, occ, beta, altloc, elem, insertres, field, uniq_resid`.

## Per-atom properties

These properties exist on both `Coor` and `Model`. On `Coor` they return
data for the active model.

| Property        | Type            | Description                              |
|-----------------|-----------------|------------------------------------------|
| `x`, `y`, `z`   | field (float64) | Cartesian coordinates                    |
| `xyz`           | `ndarray(N,3)`  | Coordinates as a NumPy array             |
| `name`          | `list`          | Atom names (fixed-length char arrays)    |
| `name_str`      | `list[str]`     | Atom names as Python strings             |
| `resname`       | `list`          | Residue names (char arrays)              |
| `resname_str`   | `list[str]`     | Residue names as strings                 |
| `resid`         | field (int64)   | Residue sequence numbers                 |
| `uniq_resid`    | field (int64)   | Unique (0-based) residue identifiers     |
| `chain`         | `list`          | Chain identifiers (char arrays)          |
| `chain_str`     | `list[str]`     | Chain identifiers as strings             |
| `has_contact`   | field (bool)    | Optional per-atom contact annotation     |
| `num`           | field (int64)   | Atom serial numbers                      |
| `beta`          | field (float64) | B-factors (temperature factors)          |
| `occ`           | field (float64) | Occupancies                              |
| `elem_str`      | `list[str]`     | Element symbols                          |
| `alterloc_str`  | `list[str]`     | Alternate location indicators            |
| `insertres_str` | `list[str]`     | Residue insertion codes                  |

Numeric fields behave like NumPy arrays: `np.asarray(coor.x)` and slices such
as `coor.x[:5]` return `ndarray`s, while a single element (`coor.x[0]`) is a
plain Python number. Assignments are applied in one call to the C++ core, so
bulk updates are cheap:

```python
coor.beta[:] = 0.0                    # broadcast a scalar
coor.x[[0, 1]] = [1.0, 2.0]           # assign a sequence
coor.chain[mask] = "B"                # boolean mask
```

The underlying getters (`get_x()`, `get_resid()`, ...) return NumPy array
copies. For string fields, `get_name_array()`, `get_resname_array()`,
`get_elem_array()`, `get_chain_array()`, `get_alterloc_array()` and
`get_insertres_array()` return fixed-width bytes arrays, which are much faster
than the list-of-characters `get_name()`-style getters.

```python
from pdb_cpp import Coor

coor = Coor("tests/input/1y0m.cif")

# Access via Coor (delegates to active model)
print(coor.x[:5])
print(coor.chain_str[:5])
print(coor.xyz.shape)

# Access a specific model directly
model_0 = coor.models[0]
print(model_0.name_str[:5])
print(model_0.beta[:5])
```

## Multi-model structures

```python
coor = Coor("tests/input/2rri.pdb")
print(coor.model_num)   # e.g. 20 models (NMR ensemble)

# Switch active model
coor.active_model = 5
print(coor.x[:3])       # coordinates from model 5

# Iterate over all models
for i, model in enumerate(coor.models):
    print(f"Model {i}: {model.len} atoms")
```

### Removing a model

```python
coor.remove_model(1)  # Remove the second model (zero-based index)
```

An invalid index raises `IndexError`. If the active model is removed, the next
model becomes active, or the previous one if it was the last model. Removing
the final model resets the active index to 0. Structure metadata is retained.

## Building and merging structures

Models can be appended from another `Coor`, or everything cleared:

```python
from pdb_cpp import Coor

coor_1 = Coor("tests/input/1y0m.cif")
coor_2 = Coor("tests/input/1y0m.cif")

# Append all models from coor_2 into coor_1
for model in coor_2.models:
    coor_1.add_Model(model)

print(coor_1.model_num)  # doubled

# Clear everything
coor_1.clear()
print(coor_1.model_num)  # 0
```

## Centroid

```python
model = coor.models[0]

# Centroid of all atoms
centroid = model.get_centroid()

# Centroid of specific atom indices
ca_indices = coor.get_index_select("name CA")
centroid_ca = model.get_centroid(ca_indices)
```

## See also

- [Atom selection](selection.md)
- [Analyze an NMR ensemble](../cookbook/multi_model_analysis.md)
