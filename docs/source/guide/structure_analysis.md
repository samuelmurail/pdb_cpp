# Structure analysis

Per-structure properties: secondary structure, solvent accessibility and
geometry. For properties of an interface between two partners, see
[Interfaces](interfaces.md).

## Secondary structure

Secondary structure is assigned with the TM-align algorithm (DSSP-like).

```python
from pdb_cpp import Coor, TMalign

coor = Coor("tests/input/1y0m.cif")
ss_list = TMalign.compute_secondary_structure(coor)

for chain_id, ss_string in ss_list[0].items():
    print(f"Chain {chain_id}: {ss_string}")
```

`compute_secondary_structure` returns a list (one entry per model) of
dictionaries mapping chain ID to a secondary structure string:

- Full chain IDs, including multi-character mmCIF IDs, are preserved.
- Only chains with CA atoms are included.
- Alternate locations B through G are excluded, as in `get_aa_seq()`.
- Each string has one code per selected CA atom; set `gap_in_seq=True` to
  include `-` for missing residue numbers, matching
  `get_aa_seq(gap_in_seq=True)`.

| Code | Meaning          |
|------|------------------|
| `H`  | Helix            |
| `E`  | Strand (sheet)   |
| `T`  | Turn             |
| `C`  | Coil / other     |

### Low-level: `core.compute_SS`

`TMalign.compute_secondary_structure()` wraps the C++ function
`core.compute_SS()`, which returns the strings directly:

```python
from pdb_cpp import Coor, core

coor = Coor("tests/input/1y0m.cif")
ss = core.compute_SS(coor, gap_in_seq=False)
# Returns list[list[str]]: SS strings in order of first selected CA per chain
```

## Solvent-accessible surface area (SASA)

`sasa.sasa()` computes the SASA of each model in a `Coor` object. It returns
one dictionary per model, each with at least `total`, `polar`, and `apolar`,
and optionally `atom_areas` and `residue_areas`.

```python
from pdb_cpp import Coor
from pdb_cpp.analysis import sasa

coor = Coor("tests/input/1a2k.pdb")
result = sasa.sasa(coor, selection="chain A", by_residue=True)[0]
print(f"Total SASA: {result['total']:.2f} A^2")
print(f"Polar SASA: {result['polar']:.2f} A^2")
print(f"Apolar SASA: {result['apolar']:.2f} A^2")
print(result["residue_areas"][:3])
```

The polar/apolar split is FreeSASA-like: atom areas are partitioned using a
simple element-based classifier, with `N`, `O`, `S`, `P`, and `Se` treated as
polar. Residue entries contain `polar_area` and `apolar_area`.

For buried surface area between two partners, see
[Interface surface area](interfaces.md#buried-and-interface-surface-area).

## Geometry

### Distance matrix

`geom.distance_matrix` takes two `(N, 3)` and `(M, 3)` coordinate arrays and
returns an `(N, M)` float32 NumPy array of Euclidean distances:

```python
from pdb_cpp import Coor, geom

coor = Coor("tests/input/1y0m.cif")
ca = coor.select_atoms("name CA")

dmat = geom.distance_matrix(ca.xyz, ca.xyz)
print(dmat.shape)  # (N_ca, N_ca)
```

### Dihedral angles

`geom.compute_dihedrals` returns all consecutive dihedral angles (degrees) of
an ordered `(N, 3)` array, for example the CA pseudo-torsions of a chain:

```python
angles = geom.compute_dihedrals(ca.xyz)   # shape (N - 3,)
```

### Rigid-body transform

`geom.apply_transform(coords, rotation, translation)` applies `x' = R x + t`
to an `(N, 3)` array. See [TM-align](superposition.md#tm-align-and-tm-score)
for a typical use.
