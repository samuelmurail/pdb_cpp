#!/usr/bin/env python3
# coding: utf-8

"""
Tests for pdb_manip functions
"""

import os
import pytest
import numpy as np
import logging

from pdb_cpp import Coor
from pdb_cpp import format
from .datafiles import (
    PDB_1Y0M,
    PDB_2RRI,
    PDB_5M6N,
    PDB_SASA_DIMER,
    PDB_SASA_SINGLE,
)  # , PQR_1Y0M, PDB_3FTK


def test_get_pdb(tmp_path):
    """Test get_pdb function."""
    test = Coor(PDB_1Y0M)
    assert test.len == 648
    assert test.model_num == 1

    # assert test.models[0].atom_dict["name_resname_elem"][0, 1] == "THR"
    assert "".join(test.models[0].resname[0]) == "THR\x00\x00"
    assert test.models[0].resid[0] == 791
    assert test.models[0].uniq_resid[0] == 0
    assert test.models[0].name[0][0] == "N"
    assert test.models[0].num[0] == 1
    assert test.models[0].x[0] == pytest.approx(-1.432, 0.000001)
    assert test.models[0].y[0] == pytest.approx(9.759, 0.000001)
    assert test.models[0].z[0] == pytest.approx(11.436, 0.000001)
    # assert (
    #     test.crystal_pack
    #     == "CRYST1   28.748   30.978   29.753  90.00  92.12  90.00 P 1 21 1      2          \n"
    # )


def test_get_pdb_models(tmp_path):
    """Test get_pdb function."""
    test = Coor(PDB_2RRI)

    assert test.model_num == 20

    assert test.len == 479
    assert test.active_model == 0

    assert test.resname[0] == ["H", "I", "S", "\x00", "\x00"]
    assert test.models[0].resname[0] == ["H", "I", "S", "\x00", "\x00"]
    assert test.resid[0] == 1
    assert test.name[0][0] == "N"
    assert test.num[0] == 1
    assert test.x[0] == pytest.approx(-11.432, 0.000001)
    assert test.y[0] == pytest.approx(14.757, 0.000001)
    assert test.z[0] == pytest.approx(-14.63, 0.000001)

    test.active_model = 19
    assert test.active_model == 19

    assert test.resname[0] == ["H", "I", "S", "\x00", "\x00"]
    assert test.models[19].resid[0] == 1
    assert test.models[19].name[0][0] == "N"
    assert test.name[0][0] == "N"
    assert test.models[19].num[0] == 1
    assert test.models[19].x[0] == pytest.approx(1.574, 0.000001)
    assert test.models[19].y[0] == pytest.approx(17.66, 0.000001)
    assert test.models[19].z[0] == pytest.approx(-0.301, 0.000001)
    # assert (
    #     test.crystal_pack
    #     == "CRYST1    1.000    1.000    1.000  90.00  90.00  90.00 P 1           1          \n"
    # )


@pytest.mark.parametrize(
    "active, removed, expected_active, expected_original",
    [(2, 0, 1, 2), (1, 2, 1, 1), (1, 1, 1, 2), (2, 2, 1, 1)],
)
def test_remove_model_updates_active_model(active, removed, expected_active, expected_original):
    coor = Coor(PDB_2RRI)
    original_x = [model.x[0] for model in coor.models[:3]]
    for _ in range(17):
        coor.remove_model(3)

    coor.active_model = active
    coor.remove_model(removed)

    assert coor.model_num == 2
    assert coor.active_model == expected_active
    assert coor.models[coor.active_model].x[0] == pytest.approx(original_x[expected_original])


def test_remove_model_bounds_and_last_model():
    coor = Coor(PDB_1Y0M)
    for index in (-1, 1):
        with pytest.raises(IndexError, match="Model index out of range"):
            coor.remove_model(index)
        assert coor.model_num == 1

    coor.remove_model(0)
    assert coor.model_num == 0
    assert coor.active_model == 0
    with pytest.raises(IndexError, match="Model index out of range"):
        coor.remove_model(0)


def test_remove_model_before_select_and_write(tmp_path):
    coor = Coor(PDB_1Y0M)
    coor.add_Model(Coor(PDB_2RRI).models[0])
    assert coor.models[0].len != coor.models[1].len
    coor.remove_model(1)

    selected = coor.select_atoms("protein")
    output = tmp_path / "selected.pdb"
    assert selected.write(str(output))
    assert Coor(str(output)).len == selected.len > 0


def test_read_write_pdb(tmp_path, caplog):
    """Test read_file function."""

    test = Coor(PDB_1Y0M)
    assert test.len == 648

    test.write(os.path.join(tmp_path, "test.pdb"))
    captured = caplog.records

    test2 = Coor(os.path.join(tmp_path, "test.pdb"))
    assert test2.len == test.len
    # assert test2.crystal_pack.strip() == test.crystal_pack.strip()

    assert test.models[0].x == test2.models[0].x
    assert test.models[0].resname == test2.models[0].resname


def test_get_pdb_string(tmp_path):
    """Serialize a Coor to PDB text through the Python format binding."""
    coor = Coor(PDB_1Y0M)

    pdb_text = format.pdb.get_pdb_string(coor)
    output_path = tmp_path / "serialized.pdb"
    coor.write(str(output_path))

    assert isinstance(pdb_text, str)
    assert pdb_text.endswith("END\n")
    assert pdb_text == output_path.read_text(encoding="utf-8")


@pytest.mark.parametrize(
    "pdb_path, expected_atom_count",
    [(PDB_SASA_SINGLE, 1), (PDB_SASA_DIMER, 2)],
    ids=["single-atom", "two-atom"],
)
def test_get_pdb_string_small_input_files(tmp_path, pdb_path, expected_atom_count):
    """Serialize the smallest PDB fixtures through the Python format binding."""
    coor = Coor(pdb_path)

    pdb_text = format.pdb.get_pdb_string(coor)
    output_path = tmp_path / "serialized.pdb"
    coor.write(str(output_path))

    assert coor.len == expected_atom_count
    assert pdb_text.endswith("END\n")
    assert pdb_text == output_path.read_text(encoding="utf-8")


def test_get_aa_seq_ignores_alternate_location_ca(tmp_path):
    """Alternate-location CA atoms must not add residues to the sequence."""
    pdb_path = tmp_path / "alternate_ca.pdb"
    pdb_path.write_text(
        "\n".join(
            [
                "ATOM      1  CA BGLY A   1       1.000   0.000   0.000  1.00 20.00           C",
                "ATOM      2  CA AALA A   1       0.000   0.000   0.000  1.00 20.00           C",
                "END",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    coor = Coor(str(pdb_path))

    assert coor.get_aa_seq() == {"A": "A"}


def test_read_write_pdb_models(tmp_path):
    """Test read and write pdb function with several models."""
    test = Coor(PDB_2RRI)

    assert test.model_num == 20

    test.write(os.path.join(tmp_path, "test_2rri.pdb"))

    test_2 = Coor(os.path.join(tmp_path, "test_2rri.pdb"))

    assert test_2.model_num == 20

    assert test.models[0].x == test_2.models[0].x
    assert test.models[0].resname == test_2.models[0].resname


def test_pdb_conect(tmp_path):
    test = Coor(PDB_5M6N)

    assert test.len == 2147
    assert test.model_num == 1

    assert len(test.conect) == 191
    for key in test.conect:
        assert len(test.conect[key]) >= 1

    assert test.conect[369] == [1618]
    assert test.conect[1743] == [1755, 1756, 1782, 1783]
    assert test.conect[1800] == [1759]

    assert test.conect[1629] == [1630, 1666, 1667, 1668]

    test_sel = test.select_atoms("protein")

    assert len(test_sel.conect) == 0

    test_sel_2 = test.select_atoms("resname 7H9")

    assert len(test_sel_2.conect) == 156

    for key in test_sel_2.conect:
        assert len(test_sel_2.conect[key]) >= 1

    assert test_sel_2.conect[1] == [2, 38, 39, 40]
    assert test_sel_2.conect[83] == [82, 84, 122, 123]
    assert test_sel_2.conect[156] == [115]

    test_sel_2.write(os.path.join(tmp_path, "test_5m6n_conect.pdb"))

    test_reload = Coor(os.path.join(tmp_path, "test_5m6n_conect.pdb"))
    assert len(test_reload.conect) == 156
    for key in test_reload.conect:
        assert len(test_reload.conect[key]) >= 1
    assert test_reload.conect[1] == [2, 38, 39, 40]
    assert test_reload.conect[83] == [82, 84, 122, 123]
    assert test_reload.conect[155] == [115]


def test_pdb_short_lines_stable_across_reads(tmp_path):
    probe_pdb = os.path.join(tmp_path, "short_lines_probe.pdb")
    with open(probe_pdb, "w", encoding="utf-8") as handle:
        handle.write(
            "\n".join(
                [
                    "ATOM      1  CA  ALA A   1      10.000  11.000  12.000  1.00 36.12",
                    "ATOM      2  P   DA  B   2      13.000  14.000  15.000  1.00 39.41",
                    "HETATM    3  ZN  ZN  C   3      16.000  17.000  18.000  1.00 41.03",
                    "HETATM    4  O1  LIG D   4      19.000  20.000  21.000  1.00 42.34",
                    "END",
                ]
            )
            + "\n"
        )

    selection = "(protein and name CA) or (dna and name P) or ions or (not protein and not dna and noh)"

    before = Coor(probe_pdb)
    before_sel = before.select_atoms(selection)
    before_beta = np.array(before.beta, dtype=float)

    workload = Coor(PDB_1Y0M)
    assert workload.select_atoms("protein and name CA").len > 0

    after = Coor(probe_pdb)
    after_sel = after.select_atoms(selection)
    after_beta = np.array(after.beta, dtype=float)

    assert before_sel.len == 4
    assert after_sel.len == before_sel.len
    assert np.allclose(before_beta, [36.12, 39.41, 41.03, 42.34], atol=1e-6)
    assert np.allclose(after_beta, before_beta, atol=1e-6)
    assert float(np.mean(after_beta)) == pytest.approx(float(np.mean(before_beta)), abs=1e-8)


# def test_get_pdb_bioassembly(tmp_path):
#     """Test get_pdb function."""
#     test = Coor(PDB_3FTK)
#     test.merge_models()

#     assert test.len == 58
#     assert test.model_num == 1

#     assert test.models[0].atom_dict["name_resname_elem"][0, 1] == "ASN"
#     assert test.models[0].resname[0] == "ASN"
#     assert test.models[0].resid[0] == 1
#     assert test.models[0].uniq_resid[0] == 0
#     assert test.models[0].name[0] == "N"
#     assert test.models[0].num[0] == 1
#     assert test.models[0].x[0] == pytest.approx(-8.053, 0.000001)
#     assert test.models[0].y[0] == pytest.approx(2.244, 0.000001)
#     assert test.models[0].z[0] == pytest.approx(10.035, 0.000001)
#     assert (
#         test.models[0].atom_dict["xyz"][0, :]
#         == np.array([-8.053, 2.244, 10.035], dtype=np.float32)
#     ).all()
#     assert (
#         test.crystal_pack
#         == "CRYST1   20.630    4.700   21.009  90.00  92.28  90.00 P 1 21 1      2          \n"
#     )

#     test2 = Coor()
#     test2 = pdb.fetch_BioAssembly("3FTK", index=1)
#     test2.merge_models()
#     test2.compute_chains_CA()

#     assert test2.len == 174
#     assert test2.model_num == 1

#     assert test2.models[0].atom_dict["name_resname_elem"][0, 1] == "ASN"
#     assert test2.models[0].resname[0] == "ASN"
#     assert test2.models[0].resid[0] == 1
#     assert test2.models[0].uniq_resid[0] == 0
#     assert test2.models[0].name[0] == "N"
#     assert test2.models[0].num[0] == 1
#     assert test2.models[0].x[0] == pytest.approx(-8.053, 0.000001)
#     assert test2.models[0].y[0] == pytest.approx(2.244, 0.000001)
#     assert test2.models[0].z[0] == pytest.approx(10.035, 0.000001)

#     assert len(np.unique(test2.models[0].chain)) == 3


# def test_pdb_symmetry_assembly(tmp_path):
#     """Test get_pdb function."""
#     test = Coor(PDB_3FTK)
#     test.merge_models()

#     assert test.len == 58
#     assert test.model_num == 1

#     test = test.add_symmetry()

#     assert test.len == 116
#     assert test.model_num == 1

#     test = test.apply_transformation(index_list=[1, 2])

#     assert test.len == 696
#     assert test.model_num == 1

#     assert len(np.unique(test.chain)) == 1

#     test.compute_chains_CA()

#     assert len(np.unique(test.chain)) == 12

#     test = test.remove_overlap_chain()
#     assert test.len == 431


def test_field_access_follows_active_model():
    """Getters and setters must act on the same (active) model."""
    coor = Coor(PDB_2RRI)
    x0 = list(coor.get_x(0))
    x1 = list(coor.get_x(1))
    assert x0[0] != x1[0]

    coor.active_model = 1
    assert coor.x[0] == pytest.approx(x1[0])
    assert coor.xyz[0, 0] == pytest.approx(x1[0])
    coor.x[0] = 99.0
    assert coor.x[0] == pytest.approx(99.0)
    assert coor.get_x(1)[0] == pytest.approx(99.0)
    assert coor.get_x(0)[0] == pytest.approx(x0[0])


def test_frame_and_index_bounds_are_checked():
    coor = Coor(PDB_1Y0M)
    with pytest.raises(IndexError):
        coor.get_x(7)
    with pytest.raises(IndexError):
        coor.get_Models(5)
    with pytest.raises(IndexError):
        coor.active_model = 3
    with pytest.raises(IndexError):
        Coor().get_x()
    with pytest.raises(IndexError):
        coor.beta[10**6] = 3.0
    with pytest.raises(ValueError):
        coor.select_bool_index([False] * coor.len + [True] * 10)

    coor.beta[-1] = 7.0
    assert coor.beta[coor.len - 1] == pytest.approx(7.0)


def test_field_arrays_keep_their_type():
    coor = Coor(PDB_1Y0M)
    resid = np.asarray(coor.resid)
    assert np.issubdtype(resid.dtype, np.integer)
    names = np.asarray(coor.name)
    assert names.shape == (coor.len,)
    assert names[1] == "CA"
    assert np.asarray(coor.x, dtype=np.float32).dtype == np.float32
