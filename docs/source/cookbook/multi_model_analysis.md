# Analyze an NMR ensemble

**Goal:** superpose the models of a multi-model file, then measure how much
the structure varies across models.

**Uses:** [`Coor` and `Model`](../guide/coor_model.md) ·
[Superposition](../guide/superposition.md) ·
[Structure analysis](../guide/structure_analysis.md) ·
[Interfaces](../guide/interfaces.md)

## 1. Load the ensemble

```python
from pdb_cpp import Coor

coor = Coor("tests/input/2rri.pdb")
print(f"{coor.model_num} models, {coor.len} atoms per model")
```

## 2. Superpose every model onto model 0

`core.coor_align` superposes **all** models of the first `Coor` onto one frame
of the reference:

```python
from pdb_cpp import core, analysis

ref = Coor("tests/input/2rri.pdb")
ca_idx = coor.get_index_select("name CA")

core.coor_align(coor, ref, ca_idx, ca_idx, frame_ref=0)

rmsd_values = analysis.rmsd(coor, ref, index_list=[ca_idx, ca_idx], frame_ref=0)
for i, r in enumerate(rmsd_values):
    print(f"Model {i:2d}: CA RMSD to model 0 = {r:.2f} Å")
```

## 3. Per-residue flexibility (RMSF)

```python
import numpy as np

ca_xyz = np.array([model.xyz[ca_idx] for model in coor.models])  # (n_models, n_ca, 3)
mean_xyz = ca_xyz.mean(axis=0)
rmsf = np.sqrt(((ca_xyz - mean_xyz) ** 2).sum(axis=2).mean(axis=0))

ca = coor.select_atoms("name CA")
for resid, resname, value in zip(ca.resid, ca.resname_str, rmsf):
    print(f"{resid:>4} {resname}  {value:.2f} Å")
```

## 4. Secondary structure across models

```python
from pdb_cpp import TMalign

ss_per_model = TMalign.compute_secondary_structure(coor)
for i, ss in enumerate(ss_per_model[:5]):
    print(i, ss)
```

## 5. Per-model SASA and hydrogen bonds

Analysis functions return one result per model:

```python
from pdb_cpp.analysis import sasa, hbonds

areas = sasa.sasa(coor)
bonds = hbonds.hbonds(coor)

for i, (area, hb) in enumerate(zip(areas, bonds)):
    print(f"Model {i:2d}: SASA {area['total']:7.0f} Å²  H-bonds {len(hb)}")
```

## 6. Keep a subset of models

```python
# Remove the last model
coor.remove_model(coor.model_num - 1)
coor.write("ensemble_trimmed.pdb")

# Make model 3 the active one for per-model properties (coor.xyz, coor.beta, ...)
coor.active_model = 3
```
