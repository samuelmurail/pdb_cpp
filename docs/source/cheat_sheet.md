# Cheat sheet

One line per task. Follow the link for options and details.

```python
from pdb_cpp import Coor, core, analysis, alignment, select, geom, rcsb, TMalign
from pdb_cpp.analysis import sasa, hbonds, salt_bridge
```

## Load and write

| Task | Code | Details |
|------|------|---------|
| Load a local file | `coor = Coor("file.cif")` | [I/O](guide/io.md#loading-from-a-local-file) |
| Force the format | `Coor("file.dat", format="pdb")` | [I/O](guide/io.md#forcing-the-format) |
| Fetch from the PDB | `Coor(pdb_id="1y0m")` | [I/O](guide/io.md#fetching-from-the-rcsb-pdb) |
| Fetch a biological assembly | `rcsb.load("5a9z", structure="biological_assembly", assembly_id=1)` | [I/O](guide/io.md#asymmetric-unit-or-biological-assembly-with-pdb-cpp-rcsb) |
| Write (format from extension) | `coor.write("out.pdb")` | [I/O](guide/io.md#writing-output) |
| Inspect covalent bonds | `coor.conect` | [I/O](guide/io.md#bond-records-conect-struct-conn) |

## Inspect

| Task | Code | Details |
|------|------|---------|
| Number of atoms / models | `coor.len`, `coor.model_num` | [Coor](guide/coor_model.md#coor-properties) |
| Coordinates as NumPy | `coor.xyz` | [Coor](guide/coor_model.md#per-atom-properties) |
| Atom / residue / chain names | `coor.name_str`, `coor.resname_str`, `coor.chain_str` | [Coor](guide/coor_model.md#per-atom-properties) |
| Chain list | `coor.get_uniq_chain_str()` | [Coor](guide/coor_model.md#coor-methods) |
| Switch model | `coor.active_model = 5` | [Coor](guide/coor_model.md#multi-model-structures) |
| Remove a model | `coor.remove_model(1)` | [Coor](guide/coor_model.md#removing-a-model) |

## Select

| Task | Code | Details |
|------|------|---------|
| Select atoms | `coor.select_atoms("chain A and backbone")` | [Selection](guide/selection.md) |
| Residue / atom ranges | `coor.select_atoms("resid 1:10 20 to 30")` | [Selection](guide/selection.md#ranges) |
| Interface atoms | `coor.select_atoms("chain A and within 5.0 of chain B")` | [Selection](guide/selection.md#spatial-queries) |
| Atom indices | `coor.get_index_select("name CA")` | [Selection](guide/selection.md#getting-indices-instead-of-a-new-coor) |
| Boolean mask | `coor.select_bool_index(mask)` | [Selection](guide/selection.md#selecting-with-a-boolean-mask) |
| Remove incomplete residues | `select.remove_incomplete_backbone_residues(coor)` | [Selection](guide/selection.md#removing-incomplete-backbone-residues) |

## Sequences

| Task | Code | Details |
|------|------|---------|
| Protein sequences | `coor.get_aa_seq()` | [Sequences](guide/sequence.md#amino-acid-sequences) |
| Protein + nucleic sequences | `coor.get_aa_na_seq()` | [Sequences](guide/sequence.md#amino-acid-and-nucleic-acid-sequences) |
| Align two sequences | `alignment.align_seq(seq_1, seq_2)` | [Sequences](guide/sequence.md#protein-sequence-alignment) |

## Compare structures

| Task | Code | Details |
|------|------|---------|
| Superpose + RMSD | `core.align_seq_based(c1, c2, chain_1=["A"], chain_2=["A"])` | [Superposition](guide/superposition.md#one-step) |
| Unknown chain mapping | `alignment.align_chain_permutation(c1, c2)` | [Superposition](guide/superposition.md#unknown-chain-mapping) |
| RMSD only | `analysis.rmsd(c1, c2, selection="name CA")` | [Superposition](guide/superposition.md#rmsd-without-superposition) |
| TM-score | `core.tmalign_ca(c1, c2, chain_1=["A"], chain_2=["A"])` | [Superposition](guide/superposition.md#tm-align-and-tm-score) |
| DockQ | `analysis.dockQ(model, native)` | [DockQ](guide/dockq.md) |
| DockQ (command line) | `pdb_cpp_dockq model.pdb native.pdb` | [DockQ](guide/dockq.md#command-line-multimers) |

## Analyze

| Task | Code | Details |
|------|------|---------|
| Secondary structure | `TMalign.compute_secondary_structure(coor)` | [Structure](guide/structure_analysis.md#secondary-structure) |
| SASA | `sasa.sasa(coor, selection="chain A")` | [Structure](guide/structure_analysis.md#solvent-accessible-surface-area-sasa) |
| Distance matrix | `geom.distance_matrix(a.xyz, b.xyz)` | [Structure](guide/structure_analysis.md#distance-matrix) |
| Buried surface area | `sasa.buried_surface_area(coor, "chain A", "chain B")` | [Interfaces](guide/interfaces.md#buried-and-interface-surface-area) |
| Shape complementarity | `sasa.shape_complementarity(coor, "chain A", "chain B")` | [Interfaces](guide/interfaces.md#shape-complementarity) |
| Hydrogen bonds | `hbonds.hbonds(coor, donor_sel="chain A", acceptor_sel="chain B")` | [Interfaces](guide/interfaces.md#hydrogen-bonds) |
| Salt bridges | `salt_bridge.salt_bridges(coor, cation_sel="protein", anion_sel="nucleic")` | [Interfaces](guide/interfaces.md#salt-bridges) |

Analysis functions return **one result per model**: use `[0]` for a
single-model structure.
