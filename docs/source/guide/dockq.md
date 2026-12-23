# DockQ

DockQ evaluates the quality of a docking or predicted model by combining the
fraction of native contacts in the predicted interface ($f_{nat}$), the
ligand RMSD ($LRMSD$), and the interface RMSD ($iRMSD$) into a single score:

$$DockQ = \frac{1}{3} \left(f_{nat} + \frac{1}{1 + (\frac{iRMSD}{1.5}) ^2} +  \frac{1}{1 + (\frac{LRMSD}{8.5}) ^2} \right) $$

## Basic usage

With no chain arguments, receptor and ligand chains are inferred
automatically:

```python
from pdb_cpp import Coor, analysis

model = Coor("tests/input/1rxz_colabfold_model_1.pdb")
native = Coor("tests/input/1rxz.pdb")

scores = analysis.dockQ(model, native)
print(f"DockQ: {scores['DockQ'][0]:.3f}")
print(f"Fnat: {scores['Fnat'][0]:.3f}, Fnonnat: {scores['Fnonnat'][0]:.3f}")
print(f"LRMSD: {scores['LRMSD'][0]:.3f}, iRMSD: {scores['iRMSD'][0]:.3f}")
```

## Explicit chain roles

```python
scores = analysis.dockQ(
    model, native,
    rec_chains=["B"],
    lig_chains=["C"],
    native_rec_chains=["A"],
    native_lig_chains=["B"],
)
```

## Command line (multimers)

The installed `pdb_cpp_dockq` executable runs `analysis.dockQ_multimer()`,
including automatic native-to-model chain-map discovery when `--chain-map` is
omitted:

```bash
pdb_cpp_dockq tests/input/1a2k_model.pdb tests/input/1a2k.pdb
```

To provide an explicit mapping, pass `native:model` pairs:

```bash
pdb_cpp_dockq tests/input/1a2k_model.pdb tests/input/1a2k.pdb --chain-map A:B,B:A,C:C
```

## Output

| Key        | Type          | Description                          |
|------------|---------------|--------------------------------------|
| `DockQ`    | `list[float]` | Combined DockQ score (0–1)           |
| `Fnat`     | `list[float]` | Fraction of native contacts          |
| `Fnonnat`  | `list[float]` | Fraction of non-native contacts      |
| `LRMSD`    | `list[float]` | Ligand RMSD (Å)                      |
| `iRMSD`    | `list[float]` | Interface RMSD (Å)                   |
| `rRMSD`    | `list[float]` | Receptor RMSD (Å)                    |
| `clashes`  | `list[int]`   | Number of receptor–ligand clashes    |

Each value is a list with one entry per model in the input `Coor`.

### Quality thresholds

| DockQ range | Quality    |
|-------------|------------|
| 0.00 – 0.23 | Incorrect  |
| 0.23 – 0.49 | Acceptable |
| 0.49 – 0.80 | Medium     |
| 0.80 – 1.00 | High       |

## Individual metrics

```python
# Fraction of native / non-native contacts
fnat_list, fnonnat_list = analysis.native_contact(
    model, native,
    rec_chains=["A"], lig_chains=["B"],
    native_rec_chains=["A"], native_lig_chains=["B"],
    cutoff=5.0,
)

# Interface RMSD
irmsd_list = analysis.interface_rmsd(
    model, native,
    rec_chains_native=["A"],
    lig_chains_native=["B"],
    cutoff=10.0,
)
```

### `native_contact` parameters

| Parameter                | Default | Description                                        |
|--------------------------|---------|----------------------------------------------------|
| `coor`                   | —       | Model `Coor`                                       |
| `native_coor`            | —       | Native `Coor`                                      |
| `rec_chains`             | —       | Model receptor chain IDs                           |
| `lig_chains`             | —       | Model ligand chain IDs                             |
| `native_rec_chains`      | —       | Native receptor chain IDs                          |
| `native_lig_chains`      | —       | Native ligand chain IDs                            |
| `cutoff`                 | `5.0`   | Contact distance cutoff (Å)                        |
| `residue_id_map`         | `None`  | `dict[int, int]` mapping model residue IDs to a shared ID space |
| `native_residue_id_map`  | `None`  | `dict[int, int]` mapping native residue IDs to the same shared ID space |

The `residue_id_map` parameters are useful when model and native use
different residue numbering: provide dictionaries that map each residue
`uniq_resid` to a common numbering scheme.

### `interface_rmsd` notes

`interface_rmsd` returns a list of floats with one entry per model. Entries
are `None` when no interface residues are found within the cutoff distance.

```{admonition} Citation
If you use DockQ scoring, please also cite the original DockQ papers; see
[How to cite](../citing.md#third-party-methods).
```

## See also

- [Compare a predicted model with the experimental structure](../cookbook/model_vs_experimental.md)
