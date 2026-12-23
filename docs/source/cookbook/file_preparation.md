# Prepare files for downstream tools

**Goal:** fetch or load a structure, keep only what you need, clean it, and
write it in the format another program expects, without losing bond records.

**Uses:** [I/O](../guide/io.md) · [Selection](../guide/selection.md)

## 1. Get the right file from RCSB

```python
from pdb_cpp import rcsb

# The biologically relevant assembly, not the asymmetric unit
coor = rcsb.load("5a9z", structure="biological_assembly", assembly_id=1)
print(coor.get_uniq_chain_str())
```

## 2. Keep what you need

```python
# Protein chains of interest, without waters and alternate locations
clean = coor.select_atoms("protein and not altloc B C D and not resname HOH")
```

## 3. Remove incomplete residues

Many tools (and sequence-based superposition) fail on residues with missing
backbone atoms:

```python
from pdb_cpp import select

clean = select.remove_incomplete_backbone_residues(clean)
```

## 4. Write in the target format

```python
clean.write("prepared.cif")   # mmCIF: keeps multi-character chain IDs
clean.write("prepared.pdb")   # PDB: one-character chain IDs only
clean.write("prepared.gro")   # GROMACS (nm units)
clean.write("prepared.pqr")   # PQR (charge / radius columns)
```

Writing PDB or PQR raises an error if a chain ID is longer than one
character; write mmCIF instead, or select a subset of chains first.

## Convert PDB to mmCIF while keeping bonds

Covalent bonds (`CONECT` in PDB, `_struct_conn` in mmCIF) are carried through
selection, renumbering, and format conversion:

```python
from pdb_cpp import Coor

coor = Coor("tests/input/1u85.pdb")
print(f"Atoms with bonds: {len(coor.conect)}")

coor.write("1u85.cif")
print(f"After round-trip: {len(Coor('1u85.cif').conect)}")

# Ligand and ions only, with their bonds
coor.select_atoms("not protein").write("ligand_only.pdb")
```

## Files with a wrong or missing extension

```python
coor = Coor("download.dat", format="cif")
```
