# Quickstart

A five-minute tour of the core workflow: load, inspect, select, write,
compare.

## Load a structure

```python
from pdb_cpp import Coor

# Local file (PDB, mmCIF, PQR, or GRO, detected from the extension)
coor = Coor("tests/input/1y0m.cif")

# Or fetch from the PDB (downloaded as mmCIF and cached locally)
coor = Coor(pdb_id="1y0m")
```

For biological assemblies and download options, see
[Reading and writing structures](guide/io.md).

## Inspect it

```python
print(coor.model_num)              # number of models
print(coor.len)                    # number of atoms in the active model
print(coor.get_uniq_chain_str())   # chain IDs

print(coor.xyz[:5])                # coordinates, shape (N, 3)
print(coor.name_str[:5])           # ['N', 'CA', 'C', 'O', 'CB']
print(coor.resname_str[:5])        # ['THR', 'THR', ...]
print(coor.resid[:5])              # residue numbers
print(coor.beta[:5])               # B-factors
```

All properties are listed in [The `Coor` and `Model` objects](guide/coor_model.md).

## Select atoms

```python
chain_a = coor.select_atoms("chain A")
backbone = coor.select_atoms("protein and backbone")
interface = coor.select_atoms("chain A and within 5.0 of chain B")
```

The full syntax is in [Atom selection](guide/selection.md).

## Write output

```python
chain_a.write("chain_A.pdb")
chain_a.write("chain_A.cif")
```

## Compare two structures

```python
from pdb_cpp import core

coor_1 = Coor("tests/input/1u85.pdb")
coor_2 = Coor("tests/input/1ubd.pdb")

# Sequence-based superposition of coor_1 onto coor_2, then RMSD
rmsd_list, _, _ = core.align_seq_based(coor_1, coor_2, chain_1=["A"], chain_2=["C"])
print(f"RMSD: {rmsd_list[0]:.3f} Å")
```

## Next steps

- One-line answers to common tasks: [Cheat sheet](cheat_sheet.md)
- Each feature in depth: the **User guide** pages, starting with
  [Reading and writing structures](guide/io.md)
- Complete worked examples: the **Cookbook**, for example
  [Compare a predicted model with the experimental structure](cookbook/model_vs_experimental.md)
- Every function and parameter: [API reference](api.rst)
