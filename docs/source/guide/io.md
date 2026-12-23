# Reading and writing structures

This page covers loading structures from disk or from the RCSB PDB, writing
them back out, and the bond records (`CONECT` / `_struct_conn`) that travel
with them.

## Supported formats

| Format | Extension | Read | Write | Notes                                    |
|--------|-----------|------|-------|------------------------------------------|
| PDB    | `.pdb`    | yes  | yes   | One-character chain IDs; bonds via `CONECT` |
| mmCIF  | `.cif`    | yes  | yes   | Multi-character chain IDs; bonds via `_struct_conn` |
| PQR    | `.pqr`    | yes  | yes   | Charge in `occ`, radius in `beta` slot   |
| GRO    | `.gro`    | yes  | yes   | GROMACS format; coordinates converted nm ↔ Å |

## Loading from a local file

```python
from pdb_cpp import Coor

coor = Coor("structure.cif")   # auto-detects format by extension
coor = Coor("structure.pdb")
```

### Forcing the format

The format can be forced with the `format` keyword. This is useful when the
file extension is absent or misleading, for example when a pipeline writes to
a generic filename:

```python
from pdb_cpp import Coor

# Via the constructor
coor = Coor("structure.dat", format="pdb")   # treat as PDB
coor = Coor("structure.dat", format="cif")   # treat as mmCIF
coor = Coor("structure.dat", format="pqr")   # treat as PQR
coor = Coor("structure.dat", format="gro")   # treat as GROMACS GRO

# Via read() on an existing object
coor = Coor()
coor.read("structure.dat", format="cif")
```

Accepted `format` values: `"pdb"`, `"cif"`, `"pqr"`, `"gro"`. The default,
`""`, infers the format from the file extension.

## Fetching from the RCSB PDB

### Quick fetch with `Coor(pdb_id=...)`

```python
coor = Coor(pdb_id="1y0m")    # downloads mmCIF, caches in a per-user temp folder
```

The cached file is reused on subsequent calls with the same PDB ID.

### Asymmetric unit or biological assembly with `pdb_cpp.rcsb`

The `pdb_cpp.rcsb` module gives explicit control over which RCSB coordinate
file is downloaded.

```python
from pdb_cpp import rcsb

# Deposited asymmetric unit
asym_unit = rcsb.load("1y0m", structure="asymmetric_unit")

# Biological assembly 1 in mmCIF format
assembly_1 = rcsb.load("5a9z", structure="biological_assembly", assembly_id=1)

# Download without loading, using a custom cache directory
local_path = rcsb.download(
    "5a9z",
    structure="biological_assembly",
    assembly_id=1,
    cache_dir="/tmp/pdb_cpp_rcsb",
)
```

Supported `structure` values are:

- `"asymmetric_unit"`: the deposited entry file, for example `1y0m.cif`
- `"biological_assembly"`: an assembly-specific RCSB file, for example `5a9z-assembly1.cif`

Supported `file_format` values are `"cif"` and `"pdb"`. For biological
assemblies, the RCSB URL pattern differs by format:

- mmCIF: `<pdb_id>-assembly<assembly_id>.cif`
- PDB: `<pdb_id>.pdb<assembly_id>`

`Coor(pdb_id="...")` accepts the same RCSB options as keyword arguments:

```python
from pdb_cpp import Coor

coor = Coor(
    pdb_id="5a9z",
    rcsb_structure="biological_assembly",
    assembly_id=1,
    cache_dir="/tmp/pdb_cpp_rcsb",
    force_download=False,
)
```

```{note}
Assemblies are read from the files published by RCSB. pdb_cpp does not build
assemblies locally from `_pdbx_struct_assembly_gen`.
```

## Writing output

The output format is determined by the file extension:

```python
coor.write("output.pdb")      # PDB format
coor.write("output.cif")      # mmCIF format
coor.write("output.pqr")      # PQR format
coor.write("output.gro")      # GRO format
```

Selections can be written directly:

```python
sel = coor.select_atoms("chain A")
sel.write("chain_A.pdb")
```

To get PDB-formatted text without writing a file, use the PDB format helper:

```python
from pdb_cpp import Coor, format

coor = Coor("structure.pdb")
pdb_text = format.pdb.get_pdb_string(coor)
```

### Long chain identifiers

mmCIF chain identifiers are retained in full. Use `chain_str` or
`get_chain_str()` to read them, and use normal selection syntax such as
`coor.select_atoms("chain AA")`. The legacy `chain`/`get_chain()` field is a
fixed-size character-array API kept for compatibility; for an extended mmCIF
identifier it exposes only the first character.

PDB and PQR have one-character chain fields, so writing a structure containing
a longer chain ID raises an error instead of silently merging chains. Write
such structures as mmCIF.

### Contact annotations

Per-atom contact annotations are optional and are not written until set.
`has_contact` is a boolean list for the active model; assignment requires one
value per atom. Selection preserves the aligned values:

```python
coor = Coor("assembly.cif")
coor.has_contact = [False] * coor.len
coor.has_contact[3] = True
coor.select_atoms("chain AA").write("chain_AA.cif")
```

mmCIF output stores these values in the custom
`_pdbx_pdb_cpp_atom_annotation` loop, keyed by `atom_site_id` and
`pdbx_PDB_model_num`. Files without annotations are written without this
category. Other applications may ignore this pdb_cpp-specific category; PDB,
PQR, and GRO do not serialize contact annotations.

## Bond records (CONECT / `_struct_conn`)

Covalent bonds are stored in `coor.conect`, a dictionary mapping atom serial
numbers to lists of bonded atom serial numbers. Bond topology is read from and
written to both PDB and mmCIF:

- **PDB**: `CONECT` lines (hybrid-36 encoded atom serial numbers)
- **mmCIF**: `_struct_conn` loop (any `conn_type_id` is accepted on read;
  `covale` is written on output)

```python
from pdb_cpp import Coor

# Load a structure with covalent bonds (ligands, zinc coordination, etc.)
coor = Coor("tests/input/1u85.pdb")

# Inspect bonds
for atom_num, bonded in list(coor.conect.items())[:3]:
    print(f"Atom {atom_num} bonded to {bonded}")

# Bonds survive PDB and mmCIF round-trips
coor.write("output_with_conect.pdb")   # writes CONECT lines
coor.write("output_with_conect.cif")   # writes _struct_conn loop
```

Bonds are also preserved after atom selection and renumbering.

```{note}
mmCIF files distributed by the PDB typically store only inter-residue bonds
in `_struct_conn` (disulfides, metal coordination, covalent cross-links).
Intra-ligand bonds may be absent unless the file was produced by pdb_cpp.
```

## Hybrid-36 encoding

PDB format uses hybrid-36 encoding for atom and residue numbers that do not
fit in the fixed-width columns (atom numbers > 99999). pdb_cpp applies it
automatically when reading and writing; the helpers are also exposed:

```python
from pdb_cpp.core import hy36encode, hy36decode

encoded = hy36encode(5, 100000)   # "A0000"
decoded = hy36decode(5, "A0000")  # 100000
```

## See also

- [The `Coor` and `Model` objects](coor_model.md) for what a loaded structure contains
- [Prepare files for downstream tools](../cookbook/file_preparation.md)
