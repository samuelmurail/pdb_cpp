# Interfaces

Tools that describe the contact between two partners of a complex:
buried surface area, shape complementarity, hydrogen bonds, and salt bridges.
All of them take selection strings for each partner, so they work equally for
protein–protein, protein–nucleic acid, or chain-group interfaces.

| Function | Module | Measures |
|----------|--------|----------|
| `buried_surface_area()` | `pdb_cpp.analysis.sasa` | Buried and interface surface area |
| `shape_complementarity()` | `pdb_cpp.analysis.sasa` | Lawrence–Colman style shape complementarity |
| `hbonds()` | `pdb_cpp.analysis.hbonds` | Hydrogen bonds (Baker & Hubbard) |
| `salt_bridges()` | `pdb_cpp.analysis.salt_bridge` | Ionic contacts |

To select the atoms at an interface, see
[Spatial queries](selection.md#spatial-queries).

## Buried and interface surface area

`sasa.buried_surface_area()` computes three SASA values internally (receptor
alone, ligand alone, and receptor + ligand together) and derives:

- `buried_surface = sasa_receptor + sasa_ligand - sasa_complex`
- `interface_area = buried_surface / 2`

```python
from pdb_cpp import Coor
from pdb_cpp.analysis import sasa

coor = Coor("tests/input/1a2k.pdb")

interface = sasa.buried_surface_area(
    coor,
    receptor_sel="chain A",
    ligand_sel="chain B",
    by_residue=True,
)[0]

print(f"Complex SASA   : {interface['complex_sasa']:.2f} A^2")
print(f"Receptor SASA  : {interface['receptor_sasa']:.2f} A^2")
print(f"Ligand SASA    : {interface['ligand_sasa']:.2f} A^2")
print(f"Buried surface : {interface['buried_surface']:.2f} A^2")
print(f"Interface area : {interface['interface_area']:.2f} A^2")
```

### Returned keys

| Key | Description |
|-----|-------------|
| `complex_sasa`, `complex_polar_sasa`, `complex_apolar_sasa` | SASA of the complex |
| `receptor_sasa`, `ligand_sasa` | SASA of each isolated partner |
| `buried_surface`, `buried_polar_surface`, `buried_apolar_surface` | Total buried area |
| `interface_area`, `interface_polar_area`, `interface_apolar_area` | Buried area / 2 |
| `residue_buried_surface` | Per-residue burial (when `by_residue=True`) |

Each entry of `residue_buried_surface` covers one residue of the receptor or
ligand selection, with `partner`, `chain`, `resname`, `resid`, and:

- `isolated_area`: SASA of the residue in the isolated partner
- `complex_area`: SASA of the residue in the full complex
- `buried_area`: difference between the two
- `buried_polar_area`, `buried_apolar_area`: polar/apolar split

```python
for residue in interface["residue_buried_surface"]:
    if residue["buried_area"] > 0:
        print(residue["partner"], residue["chain"], residue["resname"],
              residue["resid"], residue["buried_area"])
```

## Shape complementarity

`sasa.shape_complementarity()` estimates a Lawrence–Colman style shape
complementarity score from rolling-probe surface dots and opposing surface
normals. Each accessible interface-facing dot on one partner is matched to its
nearest dot on the other partner within `search_radius` (using a voxel hash),
and the score aggregates `dot(n_a, -n_b)` over the matched dots.

```{warning}
`shape_complementarity()` is experimental and has not yet been validated
against established reference implementations or benchmark datasets. Use
this score with caution for quantitative conclusions.
```

```python
from pdb_cpp import Coor
from pdb_cpp.analysis import sasa

coor = Coor("tests/input/1a2k.pdb")

sc = sasa.shape_complementarity(
    coor,
    receptor_sel="chain A",
    ligand_sel="chain B",
    dots_per_sq_angstrom=12.0,
    search_radius=1.5,
)[0]

print(f"Sc: {sc['shape_complementarity']:.3f}")
print(f"Receptor Sc: {sc['receptor_shape_complementarity']:.3f}")
print(f"Ligand Sc: {sc['ligand_shape_complementarity']:.3f}")
print(f"Interface dot pairs: {sc['interface_dot_pairs']}")
print(f"Mean paired distance: {sc['mean_interface_distance']:.3f} A")
```

Scores are bounded to `[-1, 1]`; values closer to `1` indicate more
complementary surfaces.

| Parameter | Description |
|-----------|-------------|
| `dots_per_sq_angstrom` | Sampling density of the rolling-probe surface |
| `search_radius` | Maximum nearest-dot pairing distance across the interface |
| `reducer` | `"trimmed_mean"` (default) or `"median"` to aggregate dot scores |
| `trim_fraction` | Fraction removed from each tail when `reducer="trimmed_mean"` |

## Hydrogen bonds

`hbonds.hbonds()` detects hydrogen bonds with a purely geometric approach
(Baker & Hubbard, 1984). For structures without explicit hydrogens, backbone
NH and side-chain hydrogen positions are reconstructed algebraically. All
standard L/D amino acids and RNA/DNA nucleotides are covered.

```python
from pdb_cpp import Coor
from pdb_cpp.analysis import hbonds

coor = Coor("tests/input/2rri.cif")

# All protein–protein H-bonds, one list per model
all_bonds = hbonds.hbonds(coor)

bonds_model0 = all_bonds[0]
print(f"Model 0: {len(bonds_model0)} hydrogen bonds")
for b in bonds_model0[:3]:
    print(b)
```

### Parameters

```python
hbonds.hbonds(
    coor,
    donor_sel      = "protein",
    acceptor_sel   = "protein",
    dist_DA_cutoff = 3.5,   # D···A distance cutoff (Å)
    dist_HA_cutoff = 2.5,   # H···A distance cutoff (Å)
    angle_cutoff   = 90.0,  # D−H···A angle cutoff (°)
) -> list[list[HBond]]
```

| Parameter        | Default     | Description                                           |
|------------------|-------------|-------------------------------------------------------|
| `donor_sel`      | `"protein"` | Selection string for donor-containing atoms           |
| `acceptor_sel`   | `"protein"` | Selection string for acceptor-containing atoms        |
| `dist_DA_cutoff` | `3.5`       | Maximum heavy-atom donor–acceptor distance (Å)        |
| `dist_HA_cutoff` | `2.5`       | Maximum hydrogen–acceptor distance (Å)                |
| `angle_cutoff`   | `90.0`      | Minimum D−H···A angle (°)                             |

The defaults reproduce the original Baker & Hubbard criteria:

$$
d(\text{D}{\cdots}\text{A}) \leq 3.5~\text{Å}, \quad
d(\text{H}{\cdots}\text{A}) \leq 2.5~\text{Å}, \quad
\angle(\text{D{-}H}{\cdots}\text{A}) \geq 90°
$$

A stricter angle of 120° (`angle_cutoff=120`) is closer to the values used by
biotite and is recommended when comparing with other tools.

### `HBond` attributes

| Attribute            | Type    | Description                                        |
|----------------------|---------|----------------------------------------------------|
| `donor_resid`        | `int`   | Donor residue sequence number                      |
| `donor_resname`      | `str`   | Donor residue name                                 |
| `donor_chain`        | `str`   | Donor chain identifier                             |
| `donor_heavy_name`   | `str`   | Donor heavy-atom name (e.g. `N`, `OG`)             |
| `donor_h_name`       | `str`   | Donor hydrogen atom name (e.g. `H`, `HG`)          |
| `donor_heavy_xyz`    | `tuple` | Donor heavy-atom coordinates (x, y, z)             |
| `donor_h_xyz`        | `tuple` | Donor hydrogen coordinates (x, y, z)               |
| `acceptor_resid`     | `int`   | Acceptor residue sequence number                   |
| `acceptor_resname`   | `str`   | Acceptor residue name                              |
| `acceptor_chain`     | `str`   | Acceptor chain identifier                          |
| `acceptor_name`      | `str`   | Acceptor atom name (e.g. `O`, `OD1`)               |
| `acceptor_xyz`       | `tuple` | Acceptor atom coordinates (x, y, z)                |
| `dist_DA`            | `float` | D···A distance (Å)                                 |
| `dist_HA`            | `float` | H···A distance (Å)                                 |
| `angle_DHA`          | `float` | D−H···A angle (°)                                  |

### Filtering examples

```python
bonds = hbonds.hbonds(coor)[0]

# Backbone–backbone H-bonds only
bb_names = {"N", "O"}
bb_bonds = [b for b in bonds
            if b.donor_heavy_name in bb_names and b.acceptor_name in bb_names]

# Inter-chain H-bonds
inter = [b for b in bonds if b.donor_chain != b.acceptor_chain]

# Sorted by D–A distance
for b in sorted(bonds, key=lambda b: b.dist_DA)[:5]:
    print(f"{b.donor_chain}{b.donor_resid}{b.donor_resname:>4} {b.donor_heavy_name} → "
          f"{b.acceptor_chain}{b.acceptor_resid}{b.acceptor_resname:>4} {b.acceptor_name}"
          f"  d(DA)={b.dist_DA:.2f} Å  angle={b.angle_DHA:.1f}°")
```

### Between two selections

`donor_sel` and `acceptor_sel` accept any selection string:

```python
# Protein donors to nucleic acid acceptors
rna_contacts = hbonds.hbonds(coor, donor_sel="protein", acceptor_sel="nucleic")

# Chain A donors to chain B acceptors
ab_bonds = hbonds.hbonds(coor, donor_sel="chain A", acceptor_sel="chain B")
```

Donors and acceptors are directional: to count all H-bonds between A and B,
call it both ways (`A → B` and `B → A`).

## Salt bridges

`salt_bridge.salt_bridges()` detects ionic contacts between explicitly typed
charged heavy atoms using a distance cutoff. It returns one list of
`SaltBridge` objects per model.

```python
from pdb_cpp import Coor
from pdb_cpp.analysis import salt_bridge

coor = Coor("tests/input/1A0A.cif")

# Protein cations to nucleic acid phosphate anions
bridges = salt_bridge.salt_bridges(coor, cation_sel="protein", anion_sel="nucleic")
print(f"Model 0: {len(bridges[0])} salt bridges")

for sb in bridges[0][:5]:
    print(f"{sb.cation_chain}{sb.cation_resid} {sb.cation_resname} {sb.cation_name} – "
          f"{sb.anion_chain}{sb.anion_resid} {sb.anion_resname} {sb.anion_name}"
          f"  {sb.distance:.2f} Å")
```

| Parameter    | Default     | Description                          |
|--------------|-------------|--------------------------------------|
| `cation_sel` | `"protein"` | Selection containing cationic atoms  |
| `anion_sel`  | `"protein"` | Selection containing anionic atoms   |
| `cutoff`     | `4.0`       | Maximum cation–anion distance (Å)    |

Charged atoms considered:

| Charge   | Residue | Atoms |
|----------|---------|-------|
| Cation   | ARG     | `NE`, `NH1`, `NH2` |
| Cation   | LYS     | `NZ` |
| Cation   | HIP, HSP (protonated His) | `ND1`, `NE2` |
| Anion    | ASP     | `OD1`, `OD2` |
| Anion    | GLU     | `OE1`, `OE2` |
| Anion    | Nucleotides (A U G C DA DT DC DG) | `OP1`, `OP2`, `O1P`, `O2P` |

Pairs within the same residue are ignored. Each `SaltBridge` exposes
`cation_*` and `anion_*` fields (`resid`, `resname`, `chain`, `name`, `xyz`)
and `distance`.

## See also

- [Characterize a protein–protein interface](../cookbook/characterize_interface.md)
- [DockQ](dockq.md) to compare a model interface with a reference
