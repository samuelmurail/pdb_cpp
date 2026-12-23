#!/usr/bin/env python3
# coding: utf-8

"""RMSD and DockQ tests."""

from .datafiles import (
    DOCKQ_MODEL,
    DOCKQ_NATIVE,
    PDB_1JD4,
    PDB_1RXZ,
    PDB_1RXZ_Colabfold,
    PDB_1U85,
    PDB_1UBD,
    PDB_5M6N,
)
from .dockq_reference_values import DOCKQ_REFERENCES
from pdb_cpp import Coor, alignment, analysis, core
import pytest


def test_analysis_submodule_imports():
    from pdb_cpp.analysis import dockq, hbonds, sasa

    assert dockq.rmsd is analysis.rmsd
    assert sasa.sasa is analysis.sasa.sasa
    assert sasa.shape_complementarity is analysis.shape_complementarity
    assert hbonds.hbonds is not None


def test_measure_rmsd(capsys):
    coor_1 = Coor(PDB_1U85)
    coor_2 = Coor(PDB_1UBD)

    seq_1 = coor_1.get_aa_seq()
    seq_2 = coor_2.get_aa_seq()
    align_seq_1, align_seq_2, _ = alignment.align_seq(seq_1["A"], seq_2["C"])
    alignment.print_align_seq(align_seq_1, align_seq_2, line_len=80)
    _ = capsys.readouterr()

    index_1, index_2 = core.get_common_atoms(
        coor_1, coor_2, chain_1=["A"], chain_2=["C"]
    )

    assert len(index_1) == len(index_2) == 124
    rmsd = analysis.rmsd(coor_1, coor_2, index_list=[index_1, index_2])
    assert rmsd[0] == pytest.approx(71.28709411621094, 0.0001)

    core.coor_align(coor_1, coor_2, index_1, index_2, frame_ref=0)

    rmsds = analysis.rmsd(coor_1, coor_2, index_list=[index_1, index_2])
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

    for expected_rmsd, rmsd_val in zip(expected_rmsds, rmsds):
        assert rmsd_val == pytest.approx(expected_rmsd, 0.0001)


def test_core_rmsd_matches_analysis():
    coor_1 = Coor(PDB_1U85)
    coor_2 = Coor(PDB_1UBD)

    index_1, index_2 = core.get_common_atoms(
        coor_1, coor_2, chain_1=["A"], chain_2=["C"]
    )

    core_rmsds = core.rmsd(coor_1, coor_2, index_1, index_2)
    analysis_rmsds = analysis.rmsd(coor_1, coor_2, index_list=[index_1, index_2])

    assert core_rmsds == pytest.approx(analysis_rmsds, abs=1e-6)


def test_dockq_bad():
    model_coor = Coor(PDB_1JD4)
    native_coor = Coor(PDB_5M6N)
    ref = DOCKQ_REFERENCES["1jd4_vs_5m6n"]

    dockq = analysis.dockQ(model_coor, native_coor)
    assert dockq["Fnat"][0] == pytest.approx(ref["Fnat"], abs=0.001)
    assert dockq["Fnonnat"][0] == pytest.approx(ref["Fnonnat"], abs=0.001)
    assert dockq["LRMSD"][0] == pytest.approx(ref["LRMSD"], abs=2.0)
    assert dockq["iRMSD"][0] == pytest.approx(ref["iRMSD"], abs=2.5)
    assert dockq["DockQ"][0] == pytest.approx(ref["DockQ"], abs=0.005)


def test_dockq_good():
    model_coor = Coor(PDB_1RXZ_Colabfold)
    native_coor = Coor(PDB_1RXZ)
    ref = DOCKQ_REFERENCES["1rxz_colabfold_vs_1rxz"]

    dockq = analysis.dockQ(model_coor, native_coor)

    assert dockq["DockQ"][0] == pytest.approx(ref["DockQ"], abs=0.001)
    assert dockq["Fnat"][0] == pytest.approx(ref["Fnat"], abs=0.001)
    assert dockq["Fnonnat"][0] == pytest.approx(ref["Fnonnat"], abs=0.001)
    assert dockq["LRMSD"][0] == pytest.approx(ref["LRMSD"], abs=0.001)
    assert dockq["iRMSD"][0] == pytest.approx(ref["iRMSD"], abs=0.001)


def test_dockq_model():
    model_coor = Coor(DOCKQ_MODEL)
    native_coor = Coor(DOCKQ_NATIVE)
    ref = DOCKQ_REFERENCES["model_vs_native"]

    dockq = analysis.dockQ(model_coor, native_coor)

    assert dockq["DockQ"][0] == pytest.approx(ref["DockQ"], abs=0.001)
    assert dockq["Fnat"][0] == pytest.approx(ref["Fnat"], abs=0.001)
    assert dockq["Fnonnat"][0] == pytest.approx(ref["Fnonnat"], abs=0.001)
    assert dockq["LRMSD"][0] == pytest.approx(ref["LRMSD"], abs=0.001)
    assert dockq["iRMSD"][0] == pytest.approx(ref["iRMSD"], abs=0.001)


def _renamed_chains(path, mapping):
    model = Coor(path).get_Models(0)
    for i, chain in enumerate(model.get_chain_str()):
        model.set_chain(i, mapping[chain])
    coor = Coor()
    coor.add_Model(model)
    return coor


def test_multi_character_chain_ids_are_kept():
    """Multi-character chain IDs (mmCIF / AF3) must not be truncated."""
    from pdb_cpp.analysis import salt_bridges

    single = Coor(PDB_1RXZ)
    coor = _renamed_chains(PDB_1RXZ, {"A": "AB", "B": "AC"})

    assert sorted(coor.get_aa_DL_seq()) == ["AB", "AC"]
    assert len(coor.get_uniq_chain()) == 2

    bridges = salt_bridges(coor)[0]
    assert bridges
    chains = {b.cation_chain for b in bridges} | {b.anion_chain for b in bridges}
    assert chains <= {"AB", "AC"}
    assert len(bridges) == len(salt_bridges(single)[0])

    hb = analysis.hbonds(coor)[0]
    hb_chains = {h.donor_chain for h in hb} | {h.acceptor_chain for h in hb}
    assert hb_chains <= {"AB", "AC"}

    result = analysis.dockQ_multimer(coor, coor)
    assert result["GlobalDockQ"][0] == pytest.approx(1.0)
    assert set(result["chain_map"]) == {"AB", "AC"}

    tm = core.tmalign_ca(coor, coor, chain_1=["AB"], chain_2=["AB"], mm=1)
    assert tm.TM1 == pytest.approx(1.0)
