[![Documentation Status](https://readthedocs.org/projects/pdb-cpp/badge/?version=latest)](https://pdb-cpp.readthedocs.io/en/latest/?badge=latest)
[![codecov](https://codecov.io/gh/samuelmurail/pdb_cpp/graph/badge.svg?token=QWFM35BX2N)](https://codecov.io/gh/samuelmurail/pdb_cpp)
[![CI](https://github.com/samuelmurail/pdb_cpp/actions/workflows/ci.yml/badge.svg)](https://github.com/samuelmurail/pdb_cpp/actions/workflows/ci.yml)
[![PyPI - Version](https://img.shields.io/pypi/v/pdb-cpp)](https://pypi.org/project/pdb-cpp/)
[![Downloads](https://static.pepy.tech/badge/pdb-cpp)](https://pepy.tech/project/pdb-cpp)
[![License: GPL v2](https://img.shields.io/badge/License-GPL%20v2-blue.svg)](https://www.gnu.org/licenses/old-licenses/gpl-2.0.html)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22710672.svg)](https://doi.org/10.5281/zenodo.22710672)
[![Bioinformatics](https://img.shields.io/badge/Bioinformatics-10.1093/bioinformatics/btag872-blue)](https://doi.org/10.1093/bioinformatics/btag872)

# pdb_cpp

<img src="https://raw.githubusercontent.com/samuelmurail/pdb_cpp/main/docs/source/logo.png" alt="pdb_cpp logo" width="300"/>

`pdb_cpp` is a structural bioinformatics toolkit with a C++ core and a Python
API for fast PDB/mmCIF parsing, atom selection, sequence/structure alignment,
TM-score, interface analysis, and DockQ evaluation.

## Features

- Read and write `.pdb`, `.cif`, `.pqr`, and `.gro` files
- Atom, residue, and chain selections, including geometric `within` queries
- Sequence extraction and pairwise sequence alignment
- Sequence-based structural superposition and chain-permutation alignment
- TM-align / TM-score through the bundled USalign core
- DockQ metrics (`DockQ`, `Fnat`, `Fnonnat`, `LRMS`, `iRMS`, `rRMS`)
- Hydrogen bond detection (Baker & Hubbard geometric method, no explicit H required)
- Solvent-accessible surface area (Shrake-Rupley), buried surface area, and shape complementarity
- Secondary structure assignment
- Geometric helpers such as distance matrices

## Installation

```bash
python -m pip install pdb-cpp
```

From source:

```bash
git clone https://github.com/samuelmurail/pdb_cpp
cd pdb_cpp
python -m pip install -e .
```

See the [installation guide](https://pdb-cpp.readthedocs.io/en/latest/installation.html) for build notes.

## Quick start

```python
from pdb_cpp import Coor

# Load a local file (format detected from the extension)
coor = Coor("tests/input/1y0m.cif")

# Or fetch from the PDB (downloaded as mmCIF and cached)
coor = Coor(pdb_id="1y0m")

print(coor.model_num)      # number of models
print(coor.get_aa_seq())   # {chain: sequence}

# Select atoms and write them out
chain_a = coor.select_atoms("chain A")
chain_a.write("chain_A.pdb")
```

Biological assemblies are available through the RCSB helper:

```python
from pdb_cpp import rcsb

assembly = rcsb.load("5a9z", structure="biological_assembly", assembly_id=1)
```

## Documentation

Full documentation: **https://pdb-cpp.readthedocs.io**

- [Quickstart](https://pdb-cpp.readthedocs.io/en/latest/quickstart.html)
- [Cheat sheet](https://pdb-cpp.readthedocs.io/en/latest/cheat_sheet.html)
- [User guide](https://pdb-cpp.readthedocs.io/en/latest/guide/io.html), one page per topic
- [Cookbook](https://pdb-cpp.readthedocs.io/en/latest/cookbook/model_vs_experimental.html), end-to-end workflows
- [API reference](https://pdb-cpp.readthedocs.io/en/latest/api.html)

## Contributing

Set up a development environment and run the tests:

```bash
python -m pip install -r requirements.txt
python -m pip install -e . --no-build-isolation
pytest
```

To add a C++ feature:

1. Add the implementation in `src/pdb_cpp/_core/`
2. Register the new sources in `setup.py`
3. Expose the bindings in `src/pdb_cpp/_core/pybind.cpp`
4. Reinstall the extension and run the tests

More details in the [contributing guide](https://pdb-cpp.readthedocs.io/en/latest/contributing.html).

## Citing

If you use `pdb_cpp`, please cite:

> Murail S. pdb_cpp: a C++ library with Python bindings for fast parsing,
> interface analysis and docking evaluation of macromolecular complexes.
> *Bioinformatics* (2026). doi: [10.1093/bioinformatics/btag872](https://doi.org/10.1093/bioinformatics/btag872)

```bibtex
@article{murail_pdb_cpp_2026,
    author = {Murail, Samuel},
    title = {pdb\_cpp: a C++ library with Python bindings for fast parsing, interface analysis and docking evaluation of macromolecular complexes},
    journal = {Bioinformatics},
    volume = {42},
    number = {12},
    pages = {btag872},
    year = {2026},
    month = {12},
    issn = {1367-4811},
    doi = {10.1093/bioinformatics/btag872},
    url = {https://doi.org/10.1093/bioinformatics/btag872},
}
```

## License

GPL v2. See [LICENSE](LICENSE).
