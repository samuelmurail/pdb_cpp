# Atom selection

`coor.select_atoms(selection_string)` returns a new `Coor` containing only
the matching atoms, in every model.

## Selection syntax

### Field selectors

| Keyword    | Matches                          | Example                          |
|------------|----------------------------------|----------------------------------|
| `name`     | Atom name                        | `name CA`                        |
| `resname`  | Residue name                     | `resname ALA GLY`                |
| `chain`    | Chain identifier                 | `chain A B`                      |
| `resid`    | Residue sequence number          | `resid 1 2 3`                    |
| `residue`  | Unique residue index (0-based)   | `residue >= 10 and residue < 50` |
| `altloc`   | Alternate location indicator     | `not altloc B C D`               |
| `elem`     | Element symbol                   | `elem S`, `not elem H`           |
| `x`, `y`, `z` | Coordinate value              | `x >= 20.0`                      |
| `beta`     | B-factor                         | `beta < 50.0`                    |
| `occ`, `occupancy` | Occupancy                | `occ > 0.5`                      |
| `num`      | Atom serial number               | `num 1:100`                      |

Several values after a keyword are combined with *or*: `chain A B` selects
chain A or chain B.

### Shortcut keywords

| Keyword        | Equivalent to                                  |
|----------------|------------------------------------------------|
| `protein`      | Standard amino acid residue names              |
| `backbone`     | `name CA C N O` within protein residues        |
| `noh`          | Non-hydrogen atoms                             |
| `nucleic`      | RNA and DNA residue names                      |
| `rna`          | RNA residue names (`A U G C`)                  |
| `dna`          | DNA residue names (`DA DC DG DT`)              |
| `nucleic_back` | `name P O5' C5' C4' C3' O3'` within nucleic residues |
| `water`        | `resname HOH WAT DOD SOL TIP3 TIP4`            |
| `ions`         | `resname NA CL CA MG ZN MN FE CU CO NI CD K`   |

### Logical operators

- `and`: intersection
- `or`: union
- `not`: negation

### Comparison operators

`==`, `!=`, `<`, `<=`, `>`, `>=`, used with numeric fields (`resid`,
`residue`, `x`, `y`, `z`, `beta`, `occ`).

### Spatial queries

```text
within <distance> of <sub-selection>
```

Selects atoms within `distance` Å of any atom matching the sub-selection.

## Examples

```python
from pdb_cpp import Coor

coor = Coor("tests/input/1rxz.pdb")

# Chain selection
chain_a = coor.select_atoms("chain A")

# Backbone of a residue range
seg = coor.select_atoms("backbone and chain A and residue >= 6 and residue <= 58")

# Interface: atoms of A within 5 Å of B
interface = coor.select_atoms("chain A and within 5.0 of chain B")

# Exclude water and alternate locations
clean = coor.select_atoms("protein and not altloc B C D and not resname HOH")

# Numeric coordinate filter
slab = coor.select_atoms("name CA and x >= 10.0 and x <= 30.0")
```

## Getting indices instead of a new `Coor`

```python
indices = coor.get_index_select("name CA and chain A")
# Returns list[int] of atom indices in the active model
```

## Selecting with a boolean mask

When you already have a boolean array (for example from NumPy operations),
use `select_bool_index` instead of building a string query:

```python
import numpy as np
from pdb_cpp import Coor

coor = Coor("tests/input/1y0m.cif")
mask = np.array(coor.beta) < 30.0          # low B-factor atoms
low_b = coor.select_bool_index(mask.tolist())
print(f"{low_b.len} atoms with B < 30")
```

## Frame-specific selections

For multi-model structures, spatial queries use the active model by default.
Pass `frame` to evaluate the selection on another model:

```python
sel = coor.select_atoms("within 5.0 of chain A", frame=3)
```

## Removing incomplete backbone residues

Residues missing any backbone atom (CA, C, N, O by default) can be removed.
This is recommended before structural alignment to avoid mismatches.

```python
from pdb_cpp import select

clean_coor = select.remove_incomplete_backbone_residues(coor)

# Or with a custom backbone definition
clean_coor = select.remove_incomplete_backbone_residues(
    coor, back_atom=["CA", "C", "N"]
)
```

## See also

- [Characterize a protein–protein interface](../cookbook/characterize_interface.md)
