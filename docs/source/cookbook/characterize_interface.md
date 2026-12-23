# Characterize a protein–protein interface

**Goal:** describe the interface between two chains of a complex: which
residues are in contact, how much surface is buried, and which hydrogen bonds
and salt bridges hold it together.

**Uses:** [Selection](../guide/selection.md) ·
[Interfaces](../guide/interfaces.md)

## 1. Load the complex and define the partners

```python
from pdb_cpp import Coor

coor = Coor("tests/input/1a2k.pdb")
coor = coor.select_atoms("protein and not altloc B C D")

receptor_sel = "chain A"
ligand_sel = "chain B"
```

## 2. Extract the interface residues

```python
iface = coor.select_atoms(
    f"({receptor_sel} and within 5.0 of {ligand_sel}) or "
    f"({ligand_sel} and within 5.0 of {receptor_sel})"
)

residues = sorted(set(zip(iface.chain_str, iface.resid, iface.resname_str)))
print(f"{len(residues)} interface residues")

iface.write("interface.pdb")
```

## 3. Buried surface area

```python
from pdb_cpp.analysis import sasa

bsa = sasa.buried_surface_area(
    coor, receptor_sel=receptor_sel, ligand_sel=ligand_sel, by_residue=True
)[0]

print(f"Interface area: {bsa['interface_area']:.0f} Å²  "
      f"(polar {bsa['interface_polar_area']:.0f}, "
      f"apolar {bsa['interface_apolar_area']:.0f})")

# Residues contributing most to the interface
hot = sorted(bsa["residue_buried_surface"], key=lambda r: r["buried_area"], reverse=True)
for r in hot[:10]:
    print(f"{r['chain']}{r['resid']:>4} {r['resname']}  {r['buried_area']:6.1f} Å²")
```

## 4. Shape complementarity

```python
sc = sasa.shape_complementarity(
    coor, receptor_sel=receptor_sel, ligand_sel=ligand_sel
)[0]
print(f"Shape complementarity: {sc['shape_complementarity']:.2f}")
```

```{warning}
Shape complementarity is experimental; see
[Shape complementarity](../guide/interfaces.md#shape-complementarity).
```

## 5. Hydrogen bonds across the interface

Donors and acceptors are directional, so compute both directions:

```python
from pdb_cpp.analysis import hbonds

hb = (hbonds.hbonds(coor, donor_sel=receptor_sel, acceptor_sel=ligand_sel)[0]
      + hbonds.hbonds(coor, donor_sel=ligand_sel, acceptor_sel=receptor_sel)[0])

print(f"{len(hb)} interface hydrogen bonds")
for b in sorted(hb, key=lambda b: b.dist_DA):
    print(f"{b.donor_chain}{b.donor_resid} {b.donor_resname} {b.donor_heavy_name} → "
          f"{b.acceptor_chain}{b.acceptor_resid} {b.acceptor_resname} {b.acceptor_name}"
          f"  {b.dist_DA:.2f} Å")
```

## 6. Salt bridges across the interface

```python
from pdb_cpp.analysis import salt_bridge

sb = (salt_bridge.salt_bridges(coor, cation_sel=receptor_sel, anion_sel=ligand_sel)[0]
      + salt_bridge.salt_bridges(coor, cation_sel=ligand_sel, anion_sel=receptor_sel)[0])

print(f"{len(sb)} interface salt bridges")
for s in sb:
    print(f"{s.cation_chain}{s.cation_resid} {s.cation_resname} – "
          f"{s.anion_chain}{s.anion_resid} {s.anion_resname}  {s.distance:.2f} Å")
```

## Protein–nucleic acid interfaces

The same steps work for protein–RNA/DNA complexes by changing the selections,
for example `receptor_sel = "protein"` and `ligand_sel = "nucleic"`. Salt
bridges then pick up Arg/Lys contacts with phosphate oxygens.
