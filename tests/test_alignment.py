#!/usr/bin/env python3
# coding: utf-8

"""
Tests for _alignment functions
"""

from .datafiles import (
    PDB_1Y0M,
    PDB_2RRI,
    PDB_1U85,
    PDB_1UBD,
    PDB_2MUS,
    PDB_2MUS_MODEL,
    CIF_1A0A,
    CIF_FOLD_2026_DNAPROT_MODEL,
    PDB_9B0L_RNA_NATIVE,
    PDB_9B0L_RNA_MODEL,
)
from pdb_cpp import Coor, alignment, core

import logging
import pytest


def test_get_aa_seq():
    test = Coor(PDB_1Y0M)
    sequence = test.get_aa_seq()
    assert (
        sequence["A"] == "TFKSAVKALFDYKAQREDELTFTKSAIIQNVEKQDGGWWRGDYGGKKQLWFPSNYVEEMIN"
    )

    test = Coor(PDB_2RRI)
    sequence = test.get_aa_seq()
    assert sequence["A"] == "HSDAVFTDNYTRLRKQMAVKKYLNSILNG"
    sequence = test.get_aa_seq(frame=10)
    assert sequence["A"] == "HSDAVFTDNYTRLRKQMAVKKYLNSILNG"


def test_get_aa_DL_seq():
    test = Coor(PDB_1Y0M)
    sequence = test.get_aa_DL_seq()
    assert (
        sequence["A"] == "TFKSAVKALFDYKAQREDELTFTKSAIIQNVEKQDGGWWRGDYGGKKQLWFPSNYVEEMIN"
    )

    test = Coor(PDB_2RRI)
    sequence = test.get_aa_DL_seq()
    assert sequence["A"] == "HSDAVFTDNYTRLRKQMAVKKYLNSILNG"
    sequence = test.get_aa_DL_seq(frame=10)
    assert sequence["A"] == "HSDAVFTDNYTRLRKQMAVKKYLNSILNG"

    test = Coor(pdb_id="6be9")
    sequence = test.get_aa_DL_seq()
    assert sequence["A"] == "TkNDTnp"
    sequence = test.get_aa_DL_seq(frame=10)
    assert sequence["A"] == "TkNDTnp"


def test_seq_align(capsys):
    """Test seq_align function."""

    seq_1 = (
        "AQDMVSPPPPIADEPLTVNTGIYLIECYSLDDKAETFKVNAFLSLSWKDRRLAFDPV"
        "RSGVRVKTYEPEAIWIPEIRFVNVENARDADVVDISVSPDGTVQYLERFSARVLSPLDFRRYPFDSQTLHIYLIVRSV"
        "DTRNIVLAVDLEKVGKNDDVFLTGWDIESFTAVVKPANFALEDRLESKLDYQLRISRQYFSYIPNIILPMLFILFISW"
        "TAFWSTSYEANVTLVVSTLIAHIAFNILVETNLPKTPYMTYTGAIIFMIYLFYFVAVIEVTVQHYLKVESQPARAASI"
        "TRASRIAFPVVFLLANIILAFLFFGF"
    )
    seq_2 = (
        "APSEFLDKLMGKVSGYDARIRPNFKGPPVNVTCNIFINSFGSIAETTMDYRVNIFLR"
        "QQWNDPRLAYSEYPDDSLDLDPSMLDSIWKPDLFFANEKGANFHEVTTDNKLLRISKNGNVLYSIRITLVLACPMDLK"
        "NFPMDVQTCIMQLESFGYTMNDLIFEWDEKGAVQVADGLTLPQFILKEEKDLRYCTKHYNTGKFTCIEARFHLERQMG"
        "YYLIQMYIPSLLIVILSWVSFWINMDAAPARVGLGITTVLTMTTQSSGSRASLPKVSYVKAIDIWMAVCLLFVFSALL"
        "EYAAVNFIARAGTKLFISRAKRIDTVSRVAFPLVFLIFNIFYWITYKLVPR"
    )

    align_seq_1, align_seq_2, score = alignment.align_seq(seq_1, seq_2)
    # Optimal affine-gap score (gap open -11, extend -1, free end gaps),
    # checked against an independent reference implementation.
    assert score == 218
    alignment.print_align_seq(align_seq_1, align_seq_2, line_len=80)
    # captured = caplog.records
    captured = capsys.readouterr().out.split("\n")[:-1]

    print("captured", captured)

    assert captured[-4] == "Identity seq1: 24.61%"
    assert captured[-3] == "Identity seq2: 22.81%"
    assert captured[-2] == "Similarity seq1: 59.94%"
    assert captured[-1] == "Similarity seq2: 55.56%"

    seq_1 = "AQDMVSPPPPIADEPLTVNTGIYLIECYSLDDKAETFKVNAFLSLSWKDRRLAFDPV"
    seq_2 = "AQDMVSPPPPIADEPLTVN"

    align_seq_1, align_seq_2, score = alignment.align_seq(seq_1, seq_2)
    assert score == 101
    alignment.print_align_seq(align_seq_1, align_seq_2, line_len=80)
    captured = capsys.readouterr().out.split("\n")[:-1]

    assert captured[-4] == "Identity seq1: 33.33%"
    assert captured[-3] == "Identity seq2: 100.00%"
    assert captured[-2] == "Similarity seq1: 33.33%"
    assert captured[-1] == "Similarity seq2: 100.00%"

    seq_1 = "AQDMVSPPPPIADEPLTVNTGIYLIECYSLDDKAETFKVNAFLSLSWKDRRLAFDPV"
    seq_2 = "TFKVNAFLSLSWKDRRLAF"

    align_seq_1, align_seq_2, score = alignment.align_seq(seq_1, seq_2)
    assert score == 98
    alignment.print_align_seq(align_seq_1, align_seq_2, line_len=80)
    captured = capsys.readouterr().out.split("\n")[:-1]

    assert captured[-4] == "Identity seq1: 33.33%"
    assert captured[-3] == "Identity seq2: 100.00%"
    assert captured[-2] == "Similarity seq1: 33.33%"
    assert captured[-1] == "Similarity seq2: 100.00%"

    seq_1 = "TFKVNAFLSLSWKDRRLAF"
    seq_2 = "AQDMVSPPPPIADEPLTVNTGIYLIECYSLDDKAETFKVNAFLSLSWKDRRLAFDPV"

    align_seq_1, align_seq_2, score = alignment.align_seq(seq_1, seq_2)
    assert score == 98
    alignment.print_align_seq(align_seq_1, align_seq_2, line_len=80)
    captured = capsys.readouterr().out.split("\n")[:-1]

    assert captured[-4] == "Identity seq1: 100.00%"
    assert captured[-3] == "Identity seq2: 33.33%"
    assert captured[-2] == "Similarity seq1: 100.00%"
    assert captured[-1] == "Similarity seq2: 33.33%"

    seq_1 = "AQDMVSPPPPIADEPLTVN"
    seq_2 = "AQDMVSPPPPIADEPLTVNTGIYLIECYSLDDKAETFKVNAFLSLSWKDRRLAFDPV"

    align_seq_1, align_seq_2, score = alignment.align_seq(seq_1, seq_2)
    assert score == 101
    alignment.print_align_seq(align_seq_1, align_seq_2, line_len=80)
    captured = capsys.readouterr().out.split("\n")[:-1]

    assert captured[-4] == "Identity seq1: 100.00%"
    assert captured[-3] == "Identity seq2: 33.33%"
    assert captured[-2] == "Similarity seq1: 100.00%"
    assert captured[-1] == "Similarity seq2: 33.33%"

    seq_1 = "AQDMVSPPPPIADEPLTVNSLSWKDRRL"
    seq_2 = "AQDMVSPPPPIADEPLTVNTGIYLIECYSLDDKAETFKVNAFLSLSWKDRRLAFDPV"

    align_seq_1, align_seq_2, score = alignment.align_seq(seq_1, seq_2)
    assert score == 115
    alignment.print_align_seq(align_seq_1, align_seq_2, line_len=80)
    captured = capsys.readouterr().out.split("\n")[:-1]

    assert captured[-4] == "Identity seq1: 100.00%"
    assert captured[-3] == "Identity seq2: 49.12%"
    assert captured[-2] == "Similarity seq1: 100.00%"
    assert captured[-1] == "Similarity seq2: 49.12%"


def test_nucleic_sequence_align_with_insertion():
    """Nucleotide alignment must place an insertion in a gap."""
    result = core.sequence_align_nucleic("ACGT", "ACGTT")

    assert result.seq1 == "ACG-T"
    assert result.seq2 == "ACGTT"
    assert result.score == 16


def test_nucleic_sequence_align_dockq_gap_pattern():
    """Nucleotide alignment must reproduce DockQ's affine-gap alignment."""
    model_sequence = "CGGCCCAATAACAAGGAGGTGGCTGCCCCGACCGTCGCTCGGGCGTCG"
    native_sequence = "AGGAGGTGGCTGCCCCGACCGTC"
    result = core.sequence_align_nucleic(model_sequence, native_sequence)

    assert result.seq1 == model_sequence
    assert result.seq2 == "-------------AGGAGGTGGCTGCCCCGACCGTC------------"
    assert result.score == 95


def test_align_seq_based_nucleic_chain():
    """The core coordinate alignment must support a DNA chain."""
    model = Coor(CIF_FOLD_2026_DNAPROT_MODEL).select_atoms("chain C")
    native = Coor(CIF_1A0A).select_atoms("chain A")
    nucleic_backbone = ["P", "O5'", "C5'", "C4'", "C3'", "O3'"]

    rmsds, model_indices, native_indices = core.align_seq_based(
        model,
        native,
        chain_1=["C"],
        chain_2=["A"],
        back_names=nucleic_backbone,
    )

    assert len(model_indices) == len(native_indices)
    assert len(model_indices) > 0
    assert len(model_indices) // len(nucleic_backbone) == 16
    assert rmsds[0] == pytest.approx(0.4016, abs=0.001)


def test_align_seq_based_rna_chain():
    """The core coordinate alignment must support a real RNA chain."""
    model = Coor(PDB_9B0L_RNA_MODEL, format="pdb").select_atoms("chain 0")
    native = Coor(PDB_9B0L_RNA_NATIVE).select_atoms("chain E")
    nucleic_backbone = ["P", "O5'", "C5'", "C4'", "C3'", "O3'"]

    rmsds, model_indices, native_indices = core.align_seq_based(
        model,
        native,
        chain_1=["0"],
        chain_2=["E"],
        back_names=nucleic_backbone,
    )

    assert len(model_indices) == len(native_indices)
    assert len(model_indices) // len(nucleic_backbone) == 117
    assert rmsds[0] == pytest.approx(31.9641, abs=0.001)


def test_align_seq_based():
    coor_1 = Coor(PDB_1U85)
    coor_2 = Coor(PDB_1UBD)

    rmsds, _, _ = core.align_seq_based(coor_1, coor_2, chain_1=["A"], chain_2=["C"])

    print(rmsds)

    expected_rmsds = [
        3.730306625366211,
        2.632805347442627,
        2.3918142318725586,
        2.3678622245788574,
        2.3711602687835693,
        3.579862594604492,
        4.118250846862793,
        2.615689992904663,
        2.676740884780884,
        3.395883083343506,
        4.015347957611084,
        4.086382865905762,
        3.015001058578491,
        3.0728092193603516,
        4.045001029968262,
        3.7603445053100586,
        3.944469451904297,
        2.4214069843292236,
        2.8174052238464355,
        2.896934747695923,
    ]

    for expected_rmsd, rmsd in zip(expected_rmsds, rmsds):
        assert rmsd == pytest.approx(expected_rmsd, 0.0001)


def test_multi_chain_permutation():
    coor_1 = Coor(PDB_2MUS_MODEL)
    coor_1 = coor_1.select_atoms("chain B C D E F")
    coor_2 = Coor(PDB_2MUS)

    rmsds, index = core.align_chain_permutation(
        coor_1, coor_2, back_names=["CA", "C", "N", "O"]
    )

    assert 5.320970606442723 == pytest.approx(rmsds[0], 0.0001)
    assert len(index[0]) == 1420


def test_self_align_seq_based():
    coor_1 = Coor(PDB_1U85)

    rmsds, _, _ = core.align_seq_based(
        coor_1, coor_1, chain_1=["A"], chain_2=["A"], frame_ref=0
    )

    print(rmsds)

    expected_rmsds = [
        0.0,
        2.3182899585640366,
        2.3075097449212567,
        2.360763668085646,
        2.2500438059098347,
        1.987593666983373,
        2.5210490787227355,
        2.7232533346646095,
        2.8109778389456785,
        2.2583253028081964,
        1.5410353971079527,
        1.8541399853326963,
        2.4422697110638802,
        1.918646453266716,
        2.662795232966386,
        2.9313306779629027,
        1.8188446734337205,
        2.37029484039453,
        2.127321445579551,
        2.255572952793963,
    ]

    for expected_rmsd, rmsd in zip(expected_rmsds, rmsds):
        assert rmsd == pytest.approx(expected_rmsd, 0.0001)

    rmsds, _, _ = core.align_seq_based(
        coor_1, coor_1, chain_1=["A"], chain_2=["A"], frame_ref=10
    )

    print(rmsds)

    expected_rmsds = [
        1.5410353971077149,
        2.5717560823283434,
        2.8534105524539686,
        2.846761185490669,
        2.895556238979121,
        1.8980714373780552,
        1.710680079133781,
        2.907562785073643,
        3.12576890288743,
        1.6710257366631398,
        0.0,
        1.5943742366650597,
        2.209647513772835,
        1.9021408514397944,
        2.322784281548357,
        2.4462491976596366,
        1.2169671541649016,
        2.7952768449042247,
        2.1940292945466258,
        2.477113534908977,
    ]

    for expected_rmsd, rmsd in zip(expected_rmsds, rmsds):
        assert rmsd == pytest.approx(expected_rmsd, 0.0001)


def _reference_alignment_score(seq_1, seq_2, open_gap=-11, extend_gap=-1):
    """Plain Gotoh reference: affine gaps, free leading/trailing gaps."""
    from pdb_cpp.data.blosum import load_blosum

    blosum = load_blosum()

    def score(a, b):
        a, b = a.upper(), b.upper()
        a = a if (a, a) in blosum else "X"
        b = b if (b, b) in blosum else "X"
        return blosum[a, b] if (a, b) in blosum else blosum[b, a]

    neg = float("-inf")
    n, m = len(seq_1), len(seq_2)
    M = [[0.0] * (m + 1) for _ in range(n + 1)]
    X = [[neg] * (m + 1) for _ in range(n + 1)]
    Y = [[neg] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            M[i][j] = max(M[i - 1][j - 1], X[i - 1][j - 1], Y[i - 1][j - 1]) + score(
                seq_1[i - 1], seq_2[j - 1]
            )
            X[i][j] = max(M[i - 1][j] + open_gap, X[i - 1][j] + extend_gap, Y[i - 1][j] + open_gap)
            Y[i][j] = max(M[i][j - 1] + open_gap, Y[i][j - 1] + extend_gap, X[i][j - 1] + open_gap)
    best = lambda i, j: max(M[i][j], X[i][j], Y[i][j])
    ends = [best(n, j) for j in range(m + 1)] + [best(i, m) for i in range(n + 1)]
    return max(ends)


def _rescore(align_1, align_2, open_gap=-11, extend_gap=-1):
    """Score an alignment, ignoring leading/trailing overhangs."""
    from pdb_cpp.data.blosum import load_blosum

    blosum = load_blosum()
    pairs = [k for k in range(len(align_1)) if "-" not in (align_1[k], align_2[k])]
    total, previous = 0, None
    for k in range(pairs[0], pairs[-1] + 1):
        a, b = align_1[k].upper(), align_2[k].upper()
        if a != "-" and b != "-":
            a = a if (a, a) in blosum else "X"
            b = b if (b, b) in blosum else "X"
            total += blosum[a, b] if (a, b) in blosum else blosum[b, a]
            previous = None
        else:
            kind = "x" if b == "-" else "y"
            total += extend_gap if previous == kind else open_gap
            previous = kind
    return total


@pytest.mark.parametrize(
    "seq_1, seq_2",
    [
        ("ACDEFGHIKLMNPQRSTVWY", "ACDEFGHIKSTVWY"),
        ("AQDMVSPPPPIADEPLTVNSLSWKDRRL", "AQDMVSPPPPIADEPLTVNTGIYLIECYSLDDKAETFKVNAFLSLSWKDRRLAFDPV"),
        ("AXAUAB", "AXAUAZ"),
        ("TkNDTnp", "TKNDTNP"),
        ("MKTAYIAKQRQISFVKSHFSRQ", "MKTAYIAKQRQISFVKSHFSRQ"),
        ("GGGGWWWWGGGG", "WWWW"),
    ],
)
def test_sequence_align_is_optimal_and_consistent(seq_1, seq_2):
    """Reported score must be optimal and match the returned alignment."""
    align_1, align_2, score = alignment.align_seq(seq_1, seq_2)
    assert align_1.replace("-", "") == seq_1
    assert align_2.replace("-", "") == seq_2
    assert len(align_1) == len(align_2)
    assert score == _reference_alignment_score(seq_1, seq_2)
    assert _rescore(align_1, align_2) == score
    # Must be deterministic.
    assert alignment.align_seq(seq_1, seq_2) == (align_1, align_2, score)


def test_sequence_align_errors_raise_instead_of_exiting(tmp_path):
    with pytest.raises(ValueError):
        alignment.align_seq("AC1D", "ACD")
    with pytest.raises(ValueError):
        alignment.align_seq("AC-D", "ACD")
    with pytest.raises(RuntimeError):
        alignment.align_seq("ACD", "ACD", matrix_file=str(tmp_path / "missing.txt"))


def test_print_align_seq_handles_unknown_residues(capsys):
    alignment.print_align_seq("AUk-", "AUK-")
    alignment.print_align_seq("---", "---")
    out = capsys.readouterr().out
    assert "Identity seq1" in out
