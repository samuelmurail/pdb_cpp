# Sequences and sequence alignment

## Extracting sequences

### Amino acid sequences

```python
from pdb_cpp import Coor

coor = Coor("tests/input/1y0m.cif")

seqs = coor.get_aa_seq()
# Returns dict[str, str]: chain ID -> one-letter sequence
print(seqs["A"])
```

Missing residues (gaps in residue numbering) are shown as `-` by default:

```python
seqs = coor.get_aa_seq(gap_in_seq=True)    # default: gaps inserted
seqs = coor.get_aa_seq(gap_in_seq=False)   # no gap characters
```

### D/L amino acid sequences

```python
dl_seqs = coor.get_aa_DL_seq()
# D-amino acids are returned as lowercase letters
```

### Amino acid and nucleic acid sequences

```python
all_seqs = coor.get_aa_na_seq()
# Includes both protein and nucleic acid chains
```

### Via the `sequence` module

```python
from pdb_cpp import sequence

seqs = sequence.get_aa_seq(coor)
dl_seqs = sequence.get_aa_DL_seq(coor)
```

## Protein sequence alignment

`pdb_cpp.alignment` provides pairwise sequence alignment using a BLOSUM62
substitution matrix and affine gap penalties.

```python
from pdb_cpp import alignment

seq_1 = "ACDEFGHIKLMNPQRSTVWY"
seq_2 = "ACDFGHIKLMNPQRSTVWY"   # missing E

aln_1, aln_2, score = alignment.align_seq(seq_1, seq_2)
print(aln_1)
print(aln_2)
print(f"Score: {score}")

# Pretty-print with identity/similarity stats
alignment.print_align_seq(aln_1, aln_2)
```

Aligning two chains taken from structures:

```python
from pdb_cpp import Coor, alignment

seq_1 = Coor("tests/input/1u85.pdb").get_aa_seq()["A"]
seq_2 = Coor("tests/input/1ubd.pdb").get_aa_seq()["C"]

aln_1, aln_2, score = alignment.align_seq(seq_1, seq_2)
alignment.print_align_seq(aln_1, aln_2)
```

### Parameters

| Parameter     | Default | Description                        |
|---------------|---------|------------------------------------|
| `gap_cost`    | -11     | Gap opening penalty                |
| `gap_ext`     | -1      | Gap extension penalty              |
| `matrix_file` | `None`  | Custom substitution matrix file; defaults to bundled BLOSUM62 |

### Low-level C++ alignment: `core.sequence_align`

`alignment.align_seq()` is a Python wrapper around the C++
`core.sequence_align()` function, which returns an `Alignment_cpp` object:

```python
from pdb_cpp import core

result = core.sequence_align("ACDEFG", "ACDEG")
print(result.seq1)    # aligned sequence 1 (with gaps)
print(result.seq2)    # aligned sequence 2 (with gaps)
print(result.score)   # alignment score (int)
```

| `Alignment_cpp` field | Type  | Description                      |
|-----------------------|-------|----------------------------------|
| `seq1`                | `str` | Aligned sequence 1 (with gaps)   |
| `seq2`                | `str` | Aligned sequence 2 (with gaps)   |
| `score`               | `int` | Raw alignment score              |

## Nucleic acid sequence alignment

DNA and RNA sequences use a separate global affine-gap alignment implemented
in the C++ core. It follows the scoring used by DockQ:

| Parameter     | Value  |
|---------------|--------|
| Match         | `+5`   |
| Mismatch      | `0`    |
| Gap opening   | `-4`   |
| Gap extension | `-0.5` |

```python
from pdb_cpp import core

result = core.sequence_align_nucleic("ACGTT", "ACGT")
print(result.seq1)  # ACGTT
print(result.seq2)  # ACG-T
```

For structure superposition of nucleic acid chains, see
[Nucleic acid chains](superposition.md#nucleic-acid-chains).

## Reference data (`pdb_cpp.data`)

The `pdb_cpp.data` subpackage provides the BLOSUM62 matrix and residue
dictionaries used internally by the alignment routines.

### BLOSUM62 matrix

```python
from pdb_cpp.data.blosum import BLOSUM62

# Substitution score for two amino acids
print(BLOSUM62[("A", "A")])   # 4
print(BLOSUM62[("A", "W")])   # -3

# Load a custom matrix from file
from pdb_cpp.data.blosum import load_blosum
custom = load_blosum("/path/to/matrix.txt")
```

`BLOSUM62` is a lazy-loaded dictionary mapping `(aa1, aa2)` tuples to
integer substitution scores.

### Residue dictionaries

```python
from pdb_cpp.data.res_dict import AA_DICT, AA_DICT_D, NA_DICT, AA_NA_DICT

print(AA_DICT["ALA"])    # "A"  (3-letter to 1-letter)
print(AA_DICT_D["DAL"])  # "A"  (D-amino acid)
print(NA_DICT["DA"])     # "A"  (nucleotide)
```

| Dictionary   | Contents                                    |
|--------------|---------------------------------------------|
| `AA_DICT_L`  | Standard L-amino acids (31 entries incl. protonation variants) |
| `AA_DICT_D`  | D-amino acids (22 entries)                  |
| `AA_DICT`    | Combined L + D amino acids                  |
| `NA_DICT`    | DNA nucleotides (DA, DT, DC, DG)            |
| `AA_NA_DICT` | Combined amino acids + nucleotides          |
