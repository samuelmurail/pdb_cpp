# Compare a predicted model with the experimental structure

**Goal:** given a predicted complex (for example from AlphaFold or ColabFold)
and the experimental structure, measure how good the model is globally and at
the interface.

**Uses:** [I/O](../guide/io.md) · [Selection](../guide/selection.md) ·
[Superposition](../guide/superposition.md) · [DockQ](../guide/dockq.md)

## 1. Load and clean both structures

```python
from pdb_cpp import Coor, select

model = Coor("tests/input/1rxz_colabfold_model_1.pdb")
native = Coor("tests/input/1rxz.pdb")

# Keep protein atoms, first alternate location only
native = native.select_atoms("protein and not altloc B C D")

# Drop residues with missing backbone atoms so residue matching is clean
model = select.remove_incomplete_backbone_residues(model)
native = select.remove_incomplete_backbone_residues(native)

print("Model chains :", model.get_uniq_chain_str())
print("Native chains:", native.get_uniq_chain_str())
```

## 2. Global RMSD, without knowing the chain mapping

Predicted models often use different chain IDs. `align_chain_permutation`
tries every pairing and keeps the best:

```python
from pdb_cpp import alignment

rmsds, mappings = alignment.align_chain_permutation(model, native)
print(f"Best global RMSD: {rmsds[0]:.2f} Å")
```

## 3. TM-score of one chain

TM-score is less sensitive than RMSD to a few badly placed regions. Here model
chain B corresponds to native chain A:

```python
from pdb_cpp.core import tmalign_ca

tm = tmalign_ca(model, native, chain_1=["B"], chain_2=["A"], mm=0)
print(f"TM-score (normalized by native): {tm.TM2:.3f}")
print(f"Aligned residues: {tm.L_ali}, RMSD: {tm.rmsd:.2f} Å")
```

## 4. Interface quality with DockQ

```python
from pdb_cpp import analysis

scores = analysis.dockQ(
    model, native,
    rec_chains=["B"], lig_chains=["C"],
    native_rec_chains=["A"], native_lig_chains=["B"],
)

dockq = scores["DockQ"][0]
quality = ("Incorrect" if dockq < 0.23 else
           "Acceptable" if dockq < 0.49 else
           "Medium" if dockq < 0.80 else "High")

print(f"DockQ: {dockq:.3f} ({quality})")
print(f"Fnat: {scores['Fnat'][0]:.3f}  "
      f"iRMSD: {scores['iRMSD'][0]:.2f} Å  LRMSD: {scores['LRMSD'][0]:.2f} Å")
```

## 5. Save the superposed model

`align_seq_based` superposes the model onto the native in place, so the
written file can be opened next to the native in a molecular viewer:

```python
from pdb_cpp import core

core.align_seq_based(model, native, chain_1=["B"], chain_2=["A"])
model.write("model_superposed.pdb")
```

## Scoring many models

For larger complexes, or to score a whole directory of models, the
`pdb_cpp_dockq` command finds the chain mapping automatically:

```bash
for f in models/*.pdb; do
    pdb_cpp_dockq "$f" native.pdb
done
```
