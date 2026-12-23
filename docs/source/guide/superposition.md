# Superposition, RMSD and TM-score

pdb_cpp offers two families of structural comparison:

- **Sequence-based superposition**: residues are matched by sequence
  alignment, then superposed to minimize RMSD.
- **TM-align**: sequence-independent structural alignment that reports the
  length-normalized TM-score.

## Sequence-based superposition

### One step

`core.align_seq_based()` finds common atoms by sequence alignment, superposes
the first structure onto the second (in place), and returns the RMSD:

```python
from pdb_cpp import Coor, core

coor_1 = Coor("tests/input/1u85.pdb")
coor_2 = Coor("tests/input/1ubd.pdb")

rmsd_list, align_idx_1, align_idx_2 = core.align_seq_based(
    coor_1, coor_2,
    chain_1=["A"], chain_2=["C"],
)
print(f"RMSD: {rmsd_list[0]:.3f} Å")
```

### Step by step

The same operation split into its three stages, useful when you want to reuse
the matched atom indices:

```python
from pdb_cpp import Coor, core, analysis

coor_1 = Coor("tests/input/1u85.pdb")
coor_2 = Coor("tests/input/1ubd.pdb")

# 1. Find common atoms by sequence alignment
idx_1, idx_2 = core.get_common_atoms(
    coor_1, coor_2,
    chain_1=["A"], chain_2=["C"],
    back_names=["C", "N", "O", "CA"],  # backbone atoms
)

# 2. Superpose coor_1 onto coor_2 (modifies coor_1 in place)
core.coor_align(coor_1, coor_2, idx_1, idx_2, frame_ref=0)

# 3. Compute RMSD
rmsd_values = analysis.rmsd(coor_1, coor_2, index_list=[idx_1, idx_2])
print(f"RMSD: {rmsd_values[0]:.3f} Å")
```

### Unknown chain mapping

When the chain correspondence between two complexes is unknown (for example a
predicted model with different chain IDs), `align_chain_permutation` tries all
chain pairings and returns the best RMSD:

```python
from pdb_cpp import Coor, alignment

coor_1 = Coor("tests/input/1rxz_colabfold_model_1.pdb")
coor_2 = Coor("tests/input/1rxz.pdb")

rmsds, mappings = alignment.align_chain_permutation(coor_1, coor_2)
print(f"Best RMSD: {rmsds[0]:.3f} Å")
print("Returned mapping tuple lengths:", len(mappings[0]), len(mappings[1]))
```

### Nucleic acid chains

`core.align_seq_based()` detects whether the selected chains are protein or
nucleic. Nucleic chains are aligned with the
[nucleic acid scoring](sequence.md#nucleic-acid-sequence-alignment) using
one-letter DNA/RNA codes; aligned residues are matched on nucleic backbone
atoms:

```python
from pdb_cpp import Coor, core

model = Coor("model.cif")
native = Coor("native.cif")
nucleic_backbone = ["P", "O5'", "C5'", "C4'", "C3'", "O3'"]

rmsd_list, model_indices, native_indices = core.align_seq_based(
    model,
    native,
    chain_1=["A"],
    chain_2=["B"],
    back_names=nucleic_backbone,
)
```

Only atoms present in both aligned residues are included, so terminal or
incomplete nucleotides do not need every backbone atom. Protein and nucleic
chains cannot be aligned together in one call; align each polymer type
separately.

## RMSD without superposition

`analysis.rmsd()` computes RMSD on the current coordinates, one value per
model:

```python
from pdb_cpp import analysis

# RMSD using a selection string
rmsd_values = analysis.rmsd(coor_1, coor_2, selection="name CA")

# RMSD with explicit index lists (no re-selection)
rmsd_values = analysis.rmsd(coor_1, coor_2, index_list=[idx_1, idx_2])

# Reference frame of coor_2 to compare against
rmsd_values = analysis.rmsd(coor_1, coor_2, selection="name CA", frame_ref=0)
```

## TM-align and TM-score

TM-align provides length-independent structural similarity scoring via the
bundled USalign implementation.

```python
from pdb_cpp import Coor, geom
from pdb_cpp.core import tmalign_ca

coor_1 = Coor("tests/input/1y0m.cif")
coor_2 = Coor("tests/input/1ubd.pdb")

result = tmalign_ca(
    coor_1, coor_2,
    chain_1=["A"], chain_2=["C"],
    mm=0,
    include_transform=True,
)
print(f"L_ali={result.L_ali}, RMSD={result.rmsd:.3f}, "
      f"TM1={result.TM1:.4f}, TM2={result.TM2:.4f}")

# Apply x' = R x + t to all atoms of the mobile structure
coor_1.xyz = geom.apply_transform(coor_1.xyz, result.rotation, result.translation)
```

### `TMalignResult` fields

| Field         | Type                | Description                                         |
|---------------|---------------------|-----------------------------------------------------|
| `TM1`         | `float`             | TM-score normalized by length of structure 1        |
| `TM2`         | `float`             | TM-score normalized by length of structure 2        |
| `TM_ali`      | `float`             | TM-score normalized by aligned length               |
| `rmsd`        | `float`             | RMSD of aligned residues                            |
| `L_ali`       | `int`               | Number of aligned residues                          |
| `Liden`       | `int`               | Number of identical aligned residues                |
| `seqxA`       | `str`               | Aligned sequence of structure 1                     |
| `seqyA`       | `str`               | Aligned sequence of structure 2                     |
| `seqM`        | `str`               | Alignment match string (`:` aligned, `.` close, ` ` far) |
| `rotation`    | `list[list[float]]` | 3x3 rotation matrix (when `include_transform=True`) |
| `translation` | `list[float]`       | Length-3 translation vector (when `include_transform=True`) |

### The `mm` parameter

| Value | Meaning                  |
|-------|--------------------------|
| 0     | Monomer TM-align         |
| 1     | Monomer TM-align (same)  |

### Multi-chain alignment

For multi-chain alignment with chain pairing, pass multiple chains:

```python
result = tmalign_ca(
    coor_1, coor_2,
    chain_1=["A", "B"], chain_2=["A", "B"],
    mm=0,
)
```

```{admonition} Citation
If you use TM-align, please also cite the original method; see
[How to cite](../citing.md#third-party-methods).
```

## See also

- [Compare a predicted model with the experimental structure](../cookbook/model_vs_experimental.md)
- [DockQ](dockq.md) for interface-specific model quality
