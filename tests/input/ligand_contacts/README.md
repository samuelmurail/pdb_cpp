# Protein–ligand contacts

Run `python -m pytest -q tests/test_ligand_contacts.py` from the repository root.
The 27 rows cover 24 PDB entries. The tests read local, revision-specific mmCIF
excerpts and require no network access or additional packages.

## Reading the table

Each row checks one pair in the first model of the asymmetric unit. Atom IDs
are the original `_atom_site.id` values. Names use the label chain, label
component, author residue number, label atom name and optional alternate
location, following the [example in issue #1](https://github.com/samuelmurail/pdb_cpp/issues/1#issuecomment-8012107438).
Distances in angstroms were calculated from deposited Cartesian coordinates
and rounded to three decimal places.

- `recorded` means the pair is within the example's element-specific cutoff
  and has a matching `covale` row in `_struct_conn`.
- `missing_record` means the pair is within the cutoff and has no matching
  connection. A short distance alone does not establish a chemical bond.
- `no_bond` means the specified atoms are outside the cutoff and unlinked.
  All five negative controls also gave zero hits in the full-entry screen.

The labels describe the named pair and revision only. Each excerpt retains
the selected atom rows and all connections between them. Unused columns
and unrelated atoms were dropped. The tests compare parsed atom identities,
distances and both directions of connectivity against fixed expectations.

## Cases worth checking

- **6T5V** has identical coordinates in revisions 1.2 and 1.3. Both retain
  a Ser17–Mg connection. Only 1.2 records Cys12 SG–MKZ C at 1.816 Å.
- **8D6L** records Lys108 NZ–RH6 C16 and has no link for Cys51 SG–RH6 C14
  on that same ligand. A ligand-level lookup would conflate these pairs.
- **5V9U** has two Cys12 SG alternate locations linked to a shared ligand atom.
- **6JX0 and 4ZAU** have the same Cys797 SG–YY3 C9 labels. One is recorded
  at 1.795 Å and the other is outside the cutoff at 3.350 Å.

## Sources

The 12 short unlinked pairs are from Michael T. Varman's
[485-site table](https://doi.org/10.5281/zenodo.24153895).
The recorded Cys controls were selected using his
[named drug contact table](https://github.com/MTVarman/pdb-data-audits/blob/fbf7256f1d04e6240f8e726dd25cab1180ee9d40/unrecorded-covalent/cys-ligand-sites/tables/named_drug_contacts.tsv).
The source tables were subset and adapted to the labels and identifiers
above under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

Coordinates and connection records come from the [wwPDB](https://www.wwpdb.org/).
Each filename gives the PDB ID and the revision from
`_pdbx_audit_revision_history`. Files came from
`https://files.rcsb.org/download/{ID}.cif` on 2026-12-25, except
[6T5V revision 1.2](https://pdbsnapshots.s3.amazonaws.com/20250101/pub/pdb/data/structures/divided/mmCIF/t5/6t5v.cif.gz)
from the January 2025 archive snapshot. The full files were checked before
extracting the fragments. The inputs are frozen so later archive revisions
do not change the test results.
