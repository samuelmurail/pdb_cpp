# How to cite

If you use `pdb_cpp` in your work, please cite:

> Murail S. pdb_cpp: a C++ library with Python bindings for fast parsing,
> interface analysis and docking evaluation of macromolecular complexes.
> *Bioinformatics* (2026). doi:
> [10.1093/bioinformatics/btag872](https://doi.org/10.1093/bioinformatics/btag872)

```bibtex
@article{murail_pdb_cpp_2026,
    author  = {Murail, Samuel},
    title   = {pdb\_cpp: a C++ library with Python bindings for fast parsing, interface analysis and docking evaluation of macromolecular complexes},
    journal = {Bioinformatics},
    volume  = {42},
    number  = {12},
    pages   = {btag872},
    year    = {2026},
    month   = {12},
    issn    = {1367-4811},
    doi     = {10.1093/bioinformatics/btag872},
    url     = {https://doi.org/10.1093/bioinformatics/btag872},
}
```

To cite a specific release of the software, use the Zenodo archive:
[10.5281/zenodo.22710672](https://doi.org/10.5281/zenodo.22710672).

## Third-party methods

Some features re-implement or bundle published methods. If you use them,
please also cite the original work.

| Feature | Please also cite |
|---------|------------------|
| [TM-align / TM-score](guide/superposition.md#tm-align-and-tm-score) and [secondary structure](guide/structure_analysis.md#secondary-structure) (bundled USalign) | Zhang C., Shine M., Pyle A.M., Zhang Y. (2022) US-align: universal structure alignments of proteins, nucleic acids, and macromolecular complexes. *Nat Methods* 19(9), 1109–1115. <br> Zhang C., Pyle A.M. (2022) A unified approach to sequential and non-sequential structure alignment of proteins, RNAs, and DNAs. *iScience* 25(10), 105218. |
| [DockQ](guide/dockq.md) | Basu S., Wallner B. (2016) DockQ: a quality measure for protein-protein docking models. *PLOS One*. doi: [10.1371/journal.pone.0161879](https://doi.org/10.1371/journal.pone.0161879) <br> Mirabello C., Wallner B. (2024) DockQ v2: improved automatic quality measure for protein multimers, nucleic acids, and small molecules. *Bioinformatics*. doi: [10.1093/bioinformatics/btae586](https://doi.org/10.1093/bioinformatics/btae586) |
| [Hydrogen bonds](guide/interfaces.md#hydrogen-bonds) | Baker E.N., Hubbard R.E. (1984) Hydrogen bonding in globular proteins. *Prog Biophys Mol Biol* 44(2), 97–179. |
