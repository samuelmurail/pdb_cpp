#!/usr/bin/env python3
# coding: utf-8

"""TM-align and secondary-structure regression tests."""

from __future__ import annotations

import pytest

from .datafiles import (
    DOCKQ_MODEL,
    DOCKQ_NATIVE,
    PDB_1JD4,
    PDB_1RXZ,
    PDB_1RXZ_Colabfold,
    PDB_1UBD,
    PDB_1U85,
    PDB_1Y0M,
    PDB_2RRI,
    PDB_5M6N,
)
from pdb_cpp import Coor, TMalign
from pdb_cpp.core import compute_SS, tmalign_ca


def _write_ca_cif(path, records):
    header = (
        "data_ss\n#\nloop_\n"
        "_atom_site.group_PDB\n_atom_site.id\n_atom_site.type_symbol\n"
        "_atom_site.label_atom_id\n_atom_site.label_alt_id\n_atom_site.label_comp_id\n"
        "_atom_site.label_asym_id\n_atom_site.label_entity_id\n_atom_site.label_seq_id\n"
        "_atom_site.pdbx_PDB_ins_code\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n"
        "_atom_site.Cartn_z\n_atom_site.occupancy\n_atom_site.B_iso_or_equiv\n"
        "_atom_site.pdbx_formal_charge\n_atom_site.auth_seq_id\n_atom_site.auth_comp_id\n"
        "_atom_site.auth_asym_id\n_atom_site.auth_atom_id\n_atom_site.pdbx_PDB_model_num\n"
    )
    rows = []
    for atom_id, (model, chain, name, alt, resid, x) in enumerate(records, 1):
        rows.append(
            f"ATOM {atom_id} C {name} {alt} ALA {chain} 1 {resid} ? "
            f"{x} 0 0 1 20 ? {resid} ALA {chain} {name} {model}\n"
        )
    path.write_text(header + "".join(rows) + "#\n", encoding="utf-8")


def test_tmalign_matches_usalign_self_alignment():
    coor = Coor(PDB_1Y0M)

    result = tmalign_ca(coor, coor, chain_1=["A"], chain_2=["A"], mm=1)

    assert result.L_ali == 61
    assert result.rmsd == pytest.approx(0.0, abs=1e-6)
    assert sorted([result.TM1, result.TM2]) == pytest.approx([1.0, 1.0], abs=1e-6)


def test_tmalign_matches_usalign_nontrivial_pair():
    coor_1 = Coor(PDB_1Y0M)
    coor_2 = Coor(PDB_1UBD)

    result = tmalign_ca(coor_1, coor_2, chain_1=["A"], chain_2=["C"], mm=1)

    assert result.L_ali == 26
    assert result.rmsd == pytest.approx(3.62, abs=5e-2)
    assert sorted([result.TM1, result.TM2]) == pytest.approx(
        sorted([0.21408, 0.14362]), abs=2e-4
    )


def test_tmalign_matches_usalign_multimodel_first_frame():
    coor_1 = Coor(PDB_1Y0M)
    coor_2 = Coor(PDB_2RRI)

    result = tmalign_ca(coor_1, coor_2, chain_1=["A"], chain_2=["A"], mm=1)

    assert result.L_ali == 11
    assert result.rmsd == pytest.approx(1.88, abs=5e-2)
    assert sorted([result.TM1, result.TM2]) == pytest.approx(
        sorted([0.17387, 0.13299]), abs=2e-4
    )


def test_tmalign_alignment_strings_consistent():
    coor_1 = Coor(PDB_1Y0M)
    coor_2 = Coor(PDB_2RRI)

    result = tmalign_ca(coor_1, coor_2, chain_1=["A"], chain_2=["A"], mm=1)

    assert len(result.seqM) == len(result.seqxA) == len(result.seqyA)


def test_tmalign_can_return_transform():
    coor_1 = Coor(PDB_1Y0M)
    coor_2 = Coor(PDB_1UBD)

    result = tmalign_ca(
        coor_1,
        coor_2,
        chain_1=["A"],
        chain_2=["C"],
        include_transform=True,
    )

    assert len(result.translation) == 3
    assert len(result.rotation) == 3
    assert all(len(row) == 3 for row in result.rotation)


@pytest.mark.parametrize(
    "coor_1_path, coor_2_path, chain_1, chain_2, expected_L, expected_rmsd, expected_tm1, expected_tm2",
    [
        (PDB_1JD4, PDB_5M6N, "A", "A", 89, 1.1911595829841628, 0.8425104304046533, 0.875839308266838),
        (PDB_1JD4, PDB_5M6N, "B", "B", 89, 1.408638270685818, 0.9060533678097049, 0.8702330973770631),
        (DOCKQ_MODEL, DOCKQ_NATIVE, "A", "A", 373, 1.120731020605673, 0.9735593880908936, 0.9735593880908936),
        (DOCKQ_MODEL, DOCKQ_NATIVE, "B", "B", 228, 0.9834864903175197, 0.9770609735605671, 0.9770609735605671),
        (PDB_1RXZ_Colabfold, PDB_1RXZ, "B", "A", 245, 0.6864002147683985, 0.9864055216049585, 0.9864055216049585),
        (PDB_1RXZ_Colabfold, PDB_1RXZ, "C", "B", 11, 0.4321917408923342, 0.6843953715215304, 0.6843953715215304),
    ],
)
def test_tmalign_additional_complex_references(
    coor_1_path,
    coor_2_path,
    chain_1,
    chain_2,
    expected_L,
    expected_rmsd,
    expected_tm1,
    expected_tm2,
):
    coor_1 = Coor(coor_1_path)
    coor_2 = Coor(coor_2_path)

    result = tmalign_ca(coor_1, coor_2, chain_1=[chain_1], chain_2=[chain_2], mm=1)

    assert result.L_ali == expected_L
    assert result.rmsd == pytest.approx(expected_rmsd, abs=1e-6)
    assert result.TM1 == pytest.approx(expected_tm1, abs=1e-6)
    assert result.TM2 == pytest.approx(expected_tm2, abs=1e-6)


def test_compute_secondary_structure_single_model_reference():
    coor = Coor(PDB_1Y0M)

    ss_list = TMalign.compute_secondary_structure(coor)
    seqs = coor.get_aa_seq()

    assert len(ss_list) == len(seqs)
    assert len(ss_list[0]["A"]) == len(seqs["A"])
    assert (
        ss_list[0]["A"]
        == "CCEEEEEECCEECCCTTCCEEECTCCEECCCEEECHCCEEEECTTCCCEEECTHCCEEECC"
    )


def test_compute_secondary_structure_multimodel_reference():
    coor = Coor(PDB_1U85)

    ss_list = TMalign.compute_secondary_structure(coor)

    ss_expected = [
        "CCCCECTCECCHTCEECCCTHHHHHHHHHHCCC",
        "CCECCCTCECCHTCEECCCTHHHHHHHHHCCCC",
        "CCCCCCTCECCHTCCECCCTHHHHHHHHHHTCC",
        "CCECCCTCECCHTCCECCCTHHHHHHHHHHTCC",
        "CCCCCCTCECCHTCCECCCTHHHHHHHHHHTCC",
        "CCCCCCTCECCHTCCECCCTHHHHHHHHHCCCC",
        "CCEEECTCEECHTCCECCCTHHHHHHHHHCCCC",
        "CCECCCTCEECHTCEECCCTHHHHHHHHHCCCC",
        "CCCHCCTCECCHTCCECCCTHHHHHHHHHHTCC",
        "CCHCECTCECCHTCCECCCTHHHHHHHHHHTCC",
        "CCCCECTCECCHTCCECCCTHHHHHHHHHCTCC",
        "CCCCECTCEECHTCEECCCTHHHHHHCHHHCCC",
        "CCHHCCTCECCHTCEEECCTHHHHHHHHHCCCC",
        "CCCHCCTCECCHTCCECCCTHHHHHHHHHHHCC",
        "CCCCCCTCECCHTCEEECCTHHHHHHHHHHTCC",
        "CCEEECTCECCHTCEEECCTHHHHHHHHHCCCC",
        "CCCEECTCECCHTCCECCCTHHHHHHHHHHCCC",
        "CCECCCTCECCHTCEECCCTHHHHHHHHHHTCC",
        "CCCCCCTCECCHTCCECCCTHHHHHHHHHHHCC",
        "CCCHCCTCEECHTCEEECCTHHHHHHHHHCHCC",
    ]

    assert len(ss_list) == len(ss_expected)
    for index, expected in enumerate(ss_expected):
        assert ss_list[index]["A"] == expected


def test_secondary_structure_multichar_chains_and_models(tmp_path):
    path = tmp_path / "chains.cif"
    records = [(1, "W", "O", ".", 1, 0)]
    for i, resid in enumerate([1, 2, 4, 5, 6, 7]):
        records.extend([
            (1, "A", "CA", ".", resid, i),
            (1, "AA", "CA", ".", resid, i * 3.25),
        ])
    records.extend((1, "AB", "CA", ".", i, i) for i in range(1, 4))
    records.append((1, "AA", "CA", "B", 7, 100))
    records.extend((2, "AB", "CA", ".", i, i) for i in range(1, 5))
    records.extend((2, "AA", "CA", ".", i, i * 3.25) for i in range(1, 7))
    _write_ca_cif(path, records)
    coor = Coor(str(path))

    ss = TMalign.compute_secondary_structure(coor)
    assert ss == [{"A": "CCTTCC", "AA": "CCEECC", "AB": "CCC"},
                  {"AB": "CCCC", "AA": "CCEECC"}]
    assert compute_SS(coor) == [list(frame.values()) for frame in ss]
    for frame, result in enumerate(ss):
        sequences = coor.get_aa_seq(gap_in_seq=False, frame=frame)
        assert result.keys() == sequences.keys()
        assert all(len(value) == len(sequences[chain]) for chain, value in result.items())

    gapped = TMalign.compute_secondary_structure(coor, gap_in_seq=True)
    assert gapped[0] == {"A": "CC-TTCC", "AA": "CC-EECC", "AB": "CCC"}
    for frame, result in enumerate(gapped):
        sequences = coor.get_aa_seq(gap_in_seq=True, frame=frame)
        assert all(len(value) == len(sequences[chain]) for chain, value in result.items())


@pytest.mark.parametrize("count", range(5))
def test_secondary_structure_short_and_missing_ca_chains(tmp_path, count):
    path = tmp_path / "short.cif"
    records = [(1, "W", "O", ".", 1, 0)]
    records.extend((1, "AA", "CA", ".", i, i) for i in range(1, count + 1))
    _write_ca_cif(path, records)

    expected = {"AA": "C" * count} if count else {}
    assert TMalign.compute_secondary_structure(Coor(str(path))) == [expected]


def test_secondary_structure_gaps_at_chain_ends_and_decreasing_numbers(tmp_path):
    path = tmp_path / "gaps.cif"
    records = [(1, "AA", "CA", ".", resid, i)
               for i, resid in enumerate([10, 12, 11, 15])]
    _write_ca_cif(path, records)
    coor = Coor(str(path))

    assert TMalign.compute_secondary_structure(coor, gap_in_seq=True) == [
        {"AA": "C-CC---C"}
    ]
    assert len(coor.get_aa_seq()["AA"]) == len("C-CC---C")


@pytest.mark.parametrize(
    "file_1, file_2, chain_1, chain_2",
    [(PDB_2RRI, PDB_1Y0M, "A", "A"), (PDB_1Y0M, PDB_1UBD, "A", "C")],
)
def test_tmalign_ca_mode_matches_chain_mode_for_single_chains(file_1, file_2, chain_1, chain_2):
    """mm=0 must give TM-align real sequences/secondary structure, like mm=1."""
    coor_1 = Coor(file_1)
    coor_2 = Coor(file_2)
    ca = tmalign_ca(coor_1, coor_2, chain_1=[chain_1], chain_2=[chain_2], mm=0)
    ref = tmalign_ca(coor_1, coor_2, chain_1=[chain_1], chain_2=[chain_2], mm=1)

    assert ca.TM1 == pytest.approx(ref.TM1, abs=1e-6)
    assert ca.TM2 == pytest.approx(ref.TM2, abs=1e-6)
    assert ca.rmsd == pytest.approx(ref.rmsd, abs=1e-6)
    assert ca.L_ali == ref.L_ali
    assert ca.Liden == ref.Liden
    assert ca.seqxA == ref.seqxA
    assert ca.seqyA == ref.seqyA
