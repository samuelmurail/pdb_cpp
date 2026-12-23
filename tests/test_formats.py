#!/usr/bin/env python3
# coding: utf-8

"""Tests for PQR and GRO format support.

Ported from pdb_numpy's test_gro.py and test_pqr.py, adapted to pdb_cpp API.
"""

import os
import pytest
import numpy as np

from pdb_cpp import Coor
from .datafiles import PDB_1Y0M, MMCIF_1Y0M, PQR_1Y0M, GRO_1Y0M, GRO_2RRI, PDB_1JD4


# ---------------------------------------------------------------------------
# GRO format  (mirrors pdb_numpy/tests/test_gro.py)
# ---------------------------------------------------------------------------


def test_read_gro(tmp_path):
    """Read a multi-model GRO file (2rri, 20 NMR models)."""
    test = Coor(GRO_2RRI)
    assert test.len == 479
    assert test.model_num == 20

    assert test.resname_str[0] == "HIS"
    assert test.resid[0] == 1
    assert test.uniq_resid[0] == 0
    assert test.name_str[0] == "N"
    assert test.num[0] == 1
    assert test.x[0] == pytest.approx(-11.43, abs=1e-2)
    assert test.y[0] == pytest.approx(14.76, abs=1e-2)
    assert test.z[0] == pytest.approx(-14.63, abs=1e-2)
    np.testing.assert_allclose(
        test.xyz[0, :], np.array([-11.43, 14.76, -14.63]), atol=1e-2
    )


def test_read_pdb_write_gro(tmp_path):
    """PDB 1y0m → GRO → read back, check properties and coordinates."""
    test = Coor(PDB_1Y0M)
    test.write(os.path.join(tmp_path, "test.gro"))

    test_gro = Coor(os.path.join(tmp_path, "test.gro"))

    assert test.len == test_gro.len
    assert test.model_num == test_gro.model_num

    assert test_gro.resname_str[0] == "THR"
    assert test_gro.resid[0] == 791
    assert test_gro.uniq_resid[0] == 0
    assert test_gro.name_str[0] == "N"
    assert test_gro.num[0] == 1
    assert test_gro.x[0] == pytest.approx(-1.43, abs=1e-2)
    assert test_gro.y[0] == pytest.approx(9.76, abs=1e-2)
    assert test_gro.z[0] == pytest.approx(11.44, abs=1e-2)

    np.testing.assert_allclose(test.xyz, test_gro.xyz, atol=1e-2)


def test_read_mmcif_write_gro(tmp_path):
    """mmCIF 1y0m → GRO → read back, check properties and coordinates."""
    test = Coor(MMCIF_1Y0M)
    assert test.len == 648

    assert test.resname_str[0] == "THR"
    assert test.resid[0] == 791
    assert test.uniq_resid[0] == 0
    assert test.name_str[0] == "N"
    assert test.num[0] == 1
    assert test.x[0] == pytest.approx(-1.43, abs=1e-2)
    assert test.y[0] == pytest.approx(9.76, abs=1e-2)
    assert test.z[0] == pytest.approx(11.44, abs=1e-2)

    test.write(os.path.join(tmp_path, "test.gro"))
    test_gro = Coor(os.path.join(tmp_path, "test.gro"))

    assert test_gro.resname_str[0] == "THR"
    assert test_gro.resid[0] == 791
    assert test_gro.uniq_resid[0] == 0
    assert test_gro.name_str[0] == "N"
    assert test_gro.num[0] == 1
    assert test_gro.x[0] == pytest.approx(-1.43, abs=1e-2)
    assert test_gro.y[0] == pytest.approx(9.76, abs=1e-2)
    assert test_gro.z[0] == pytest.approx(11.44, abs=1e-2)


def test_read_gro_write_mmcif(tmp_path):
    """GRO 2rri → mmCIF → read back, verify multi-model and coordinates."""
    test_gro = Coor(GRO_2RRI)
    test_gro.write(os.path.join(tmp_path, "test_2RRI.cif"))
    test_cif = Coor(os.path.join(tmp_path, "test_2RRI.cif"))

    assert test_cif.len == 479
    assert test_cif.model_num == 20

    assert test_cif.resname_str[0] == "HIS"
    assert test_cif.resid[0] == 1
    assert test_cif.uniq_resid[0] == 0
    assert test_cif.name_str[0] == "N"
    assert test_cif.num[0] == 1
    assert test_cif.x[0] == pytest.approx(-11.43, abs=1e-2)
    assert test_cif.y[0] == pytest.approx(14.76, abs=1e-2)
    assert test_cif.z[0] == pytest.approx(-14.63, abs=1e-2)
    np.testing.assert_allclose(
        test_cif.xyz[0, :], np.array([-11.43, 14.76, -14.63]), atol=1e-2
    )

    np.testing.assert_allclose(test_cif.xyz, test_gro.xyz, atol=1e-2)


# ---------------------------------------------------------------------------
# PQR format  (mirrors pdb_numpy/tests/test_pqr.py)
# ---------------------------------------------------------------------------


def test_read_write_pqr(tmp_path):
    """Read PQR (with hydrogens), write PQR+PDB, compare non-H atoms."""
    test_pqr = Coor(PQR_1Y0M)
    assert test_pqr.len == 1362

    test_pqr.write(os.path.join(tmp_path, "test_2.pqr"))
    test_pqr.write(os.path.join(tmp_path, "test_2.pdb"))

    test_pdb = Coor(PDB_1Y0M)

    test_pdb_no_altloc = test_pdb.select_atoms("not altloc B C D")
    test_pqr_noh = test_pqr.select_atoms("not name H*")

    assert test_pqr_noh.len == test_pdb_no_altloc.len
    # Can't test the whole file because of the different atom order
    # in C-ter part
    np.testing.assert_allclose(
        test_pqr_noh.xyz[:500, :],
        test_pdb_no_altloc.xyz[:500, :],
        atol=1e-3,
    )


# ---------------------------------------------------------------------------
# Additional format tests
# ---------------------------------------------------------------------------


def test_gro_no_chain():
    """GRO has no chain IDs — chain defaults to '?'."""
    coor = Coor(GRO_1Y0M)
    assert coor.chain_str[0] == "?"


def test_pqr_selection():
    """Selections work on PQR-loaded structures."""
    coor = Coor(PQR_1Y0M)
    ca = coor.select_atoms("name CA")
    assert ca.len > 0
    assert ca.len < coor.len


def test_pdb_to_gro_to_pdb(tmp_path):
    """PDB → GRO → PDB roundtrip preserves structure."""
    pdb = Coor(PDB_1Y0M)
    gro_path = str(tmp_path / "step.gro")
    pdb_path = str(tmp_path / "step.pdb")
    pdb.write(gro_path)

    gro = Coor(gro_path)
    gro.write(pdb_path)

    pdb2 = Coor(pdb_path)
    assert pdb2.len == pdb.len
    np.testing.assert_allclose(pdb.xyz, pdb2.xyz, atol=0.01)


def test_pdb_to_pqr_to_pdb(tmp_path):
    """PDB → PQR → PDB roundtrip preserves coordinates."""
    pdb = Coor(PDB_1Y0M)
    pqr_path = str(tmp_path / "step.pqr")
    pdb_path = str(tmp_path / "step.pdb")
    pdb.write(pqr_path)

    pqr = Coor(pqr_path)
    pqr.write(pdb_path)

    pdb2 = Coor(pdb_path)
    assert pdb2.len == pdb.len
    np.testing.assert_allclose(pdb.xyz, pdb2.xyz, atol=0.01)


# ---------------------------------------------------------------------------
# format= parameter (explicit format override)
# ---------------------------------------------------------------------------


def test_read_format_pdb_explicit(tmp_path):
    """read() with format='pdb' parses a .pdb file correctly."""
    coor = Coor()
    coor.read(PDB_1Y0M, format="pdb")
    assert coor.len == 648
    assert coor.resname_str[0] == "THR"


def test_read_format_cif_explicit(tmp_path):
    """read() with format='cif' parses a .cif file correctly."""
    coor = Coor()
    coor.read(MMCIF_1Y0M, format="cif")
    assert coor.len == 648
    assert coor.resname_str[0] == "THR"


def test_read_format_pdb_wrong_extension(tmp_path):
    """format= overrides a misleading file extension (PDB content, .txt name)."""
    src = Coor(PDB_1Y0M)
    fake_path = str(tmp_path / "structure.txt")
    import shutil
    shutil.copy(PDB_1Y0M, fake_path)

    coor = Coor()
    assert coor.read(fake_path, format="pdb")
    assert coor.len == 648


def test_read_format_cif_wrong_extension(tmp_path):
    """format= overrides a misleading file extension (mmCIF content, .txt name)."""
    fake_path = str(tmp_path / "structure.txt")
    import shutil
    shutil.copy(MMCIF_1Y0M, fake_path)

    coor = Coor()
    assert coor.read(fake_path, format="cif")
    assert coor.len == 648


def test_read_format_pqr_explicit():
    """read() with format='pqr' parses a .pqr file correctly."""
    coor = Coor()
    coor.read(PQR_1Y0M, format="pqr")
    assert coor.len == 1362


def test_read_format_gro_explicit():
    """read() with format='gro' parses a .gro file correctly."""
    coor = Coor()
    coor.read(GRO_1Y0M, format="gro")
    assert coor.len == 648


def test_read_format_unknown_returns_false(tmp_path):
    """read() with an unknown format returns False without raising."""
    coor = Coor()
    result = coor.read(PDB_1Y0M, format="xyz")
    assert result is False


def _backbone_pdb(residues):
    """Build PDB text for (chain, resid, insertion code) backbone residues."""
    lines, serial = [], 1
    for chain, resid, icode in residues:
        for k, atom in enumerate(["N", "CA", "C", "O"]):
            lines.append(
                "ATOM  %5d  %-3s ALA %s%4d%s   %8.3f%8.3f%8.3f  1.00  0.00           %s\n"
                % (serial, atom, chain, resid, icode, resid + 0.5 * k, ord(chain), 0.0, atom[0])
            )
            serial += 1
    return "".join(lines) + "END\n"


def test_residue_boundaries_on_chain_change_and_insertion_code(tmp_path):
    """Chains reusing a residue number and insertion codes are new residues."""
    from pdb_cpp import core

    residues = [("A", 1, " "), ("A", 2, " "), ("B", 2, " "), ("B", 3, " ")]
    path = tmp_path / "chains.pdb"
    path.write_text(_backbone_pdb(residues))
    for suffix in (".pdb", ".pqr", ".cif"):
        target = path if suffix == ".pdb" else tmp_path / f"chains{suffix}"
        if suffix != ".pdb":
            core.Coor(str(path)).write(str(target))
        coor = core.Coor(str(target))
        assert len(set(coor.get_uniqresid())) == 4, suffix
        assert coor.remove_incomplete_backbone_residues().size() == 16, suffix

    residues = [("A", 51, " "), ("A", 52, " "), ("A", 52, "A"), ("A", 53, " ")]
    path = tmp_path / "icode.pdb"
    path.write_text(_backbone_pdb(residues))
    cif = tmp_path / "icode.cif"
    core.Coor(str(path)).write(str(cif))
    for target in (path, cif):
        coor = core.Coor(str(target))
        assert len(set(coor.get_uniqresid())) == 4, target
        assert coor.remove_incomplete_backbone_residues().size() == 16, target


def test_mmcif_without_label_asym_id_uses_auth_chain(tmp_path):
    from pdb_cpp import core
    from .datafiles import PDB_1A2K

    reference = core.Coor(PDB_1A2K)
    cif = tmp_path / "full.cif"
    reference.write(str(cif))
    lines = cif.read_text().split("\n")
    headers = [i for i, line in enumerate(lines) if line.startswith("_atom_site.")]
    column = [lines[i].strip() for i in headers].index("_atom_site.label_asym_id")
    out = []
    for i, line in enumerate(lines):
        if i == headers[column]:
            continue
        if line.startswith(("ATOM", "HETATM")):
            tokens = line.split()
            del tokens[column]
            line = " ".join(tokens)
        out.append(line)
    stripped = tmp_path / "no_label.cif"
    stripped.write_text("\n".join(out))

    coor = core.Coor(str(stripped))
    assert coor.size() == reference.size()
    assert sorted(set(coor.get_chain_str())) == sorted(set(reference.get_chain_str()))


def _cryst1(path):
    return [line[:70].rstrip() for line in open(path) if line.startswith("CRYST1")]


def test_cryst1_round_trip_keeps_space_group_and_z(tmp_path):
    from .datafiles import PDB_3EAM

    for source in (PDB_3EAM, PDB_1Y0M):
        out = tmp_path / "out.pdb"
        Coor(source).write(str(out))
        assert _cryst1(out) == _cryst1(source)

    cell = Coor(PDB_3EAM).crystal_pack
    assert cell.space_group == "C 1 2 1"
    assert cell.z == 20
    assert (cell.a, cell.beta) == pytest.approx((183.32, 102.94))


def test_mmcif_cell_to_pdb_keeps_z_and_space_group(tmp_path):
    out = tmp_path / "from_cif.pdb"
    Coor(MMCIF_1Y0M).write(str(out))
    assert _cryst1(out) == _cryst1(PDB_1Y0M)


def test_structure_without_cell_writes_no_nan(tmp_path):
    coor = Coor()
    coor.add_Model(Coor(PDB_1Y0M).get_Models(0))
    assert not coor.crystal_pack.has_cell()
    pdb = tmp_path / "nocell.pdb"
    gro = tmp_path / "nocell.gro"
    coor.write(str(pdb))
    coor.write(str(gro))
    assert "nan" not in pdb.read_text().lower()
    assert _cryst1(pdb) == []
    assert gro.read_text().splitlines()[-1].split() == ["0.00000"] * 3


def test_gro_round_trip_keeps_triclinic_cell(tmp_path):
    gro = tmp_path / "box.gro"
    Coor(PDB_1Y0M).write(str(gro))
    assert len(gro.read_text().splitlines()[-1].split()) == 9
    cell = Coor(str(gro)).crystal_pack
    ref = Coor(PDB_1Y0M).crystal_pack
    got = (cell.a, cell.b, cell.c, cell.alpha, cell.beta, cell.gamma)
    expected = (ref.a, ref.b, ref.c, ref.alpha, ref.beta, ref.gamma)
    assert got == pytest.approx(expected, abs=2e-3)


def test_mmcif_missing_cell_value_does_not_abort_read(tmp_path):
    text = open(MMCIF_1Y0M).read().replace(
        "_cell.length_a           28.748", "_cell.length_a           ?"
    )
    path = tmp_path / "missing_cell.cif"
    path.write_text(text)
    coor = Coor(str(path))
    assert coor.len == Coor(MMCIF_1Y0M).len
    assert not coor.crystal_pack.has_cell()


@pytest.mark.parametrize("suffix", [".pdb", ".pqr"])
def test_four_character_resname_round_trip(tmp_path, suffix):
    from pdb_cpp import core

    src = tmp_path / "water.pdb"
    src.write_text(
        "ATOM      1  OH2 TIP3W   1       1.000   2.000   3.000  1.00  0.00           O\n"
        "ATOM      2  N   ALA A   2       4.000   5.000   6.000  1.00  0.00           N\n"
        "END\n"
    )
    coor = core.Coor(str(src))
    assert coor.get_resname()[0][:4] == list("TIP3")
    assert coor.get_chain_str() == ["W", "A"]

    out = tmp_path / f"water{suffix}"
    coor.write(str(out))
    atom_lines = [l for l in out.read_text().splitlines() if l.startswith("ATOM")]
    assert atom_lines[0][17:22] == "TIP3W"
    assert atom_lines[1][17:22] == "ALA A"

    back = core.Coor(str(out))
    assert ["".join(r).rstrip("\x00") for r in back.get_resname()] == ["TIP3", "ALA"]
    assert back.get_chain_str() == ["W", "A"]
    assert list(back.get_resid()) == [1, 2]
    assert list(back.get_x()) == pytest.approx([1.0, 4.0])


@pytest.mark.parametrize("chain", ["", "AB"])
def test_mmcif_bonds_survive_round_trip(tmp_path, chain):
    from pdb_cpp import core

    src = tmp_path / "lig.pdb"
    src.write_text(
        "HETATM    1  C1  LIG     1       0.000   0.000   0.000  1.00  0.00           C\n"
        "HETATM    2  C2  LIG     1       1.500   0.000   0.000  1.00  0.00           C\n"
        "HETATM    3  O1  LIG     1       2.500   0.000   0.000  1.00  0.00           O\n"
        "CONECT    1    2\nCONECT    2    1    3\nCONECT    3    2\nEND\n"
    )
    coor = core.Coor(str(src))
    for i in range(3):
        coor.set_chain(i, chain)
    expected = {k: sorted(v) for k, v in coor.conect.items()}
    assert expected

    cif = tmp_path / "lig.cif"
    coor.write(str(cif))
    back = core.Coor(str(cif))
    assert {k: sorted(v) for k, v in back.conect.items()} == expected
    assert back.get_chain_str() == [chain] * 3


def test_constructor_raises_on_missing_file(tmp_path):
    with pytest.raises(FileNotFoundError):
        Coor(str(tmp_path / "does_not_exist.pdb"))


def test_constructor_raises_on_unreadable_file(tmp_path):
    path = tmp_path / "structure.xyz"
    path.write_text("not a structure\n")
    with pytest.raises(ValueError):
        Coor(str(path))
    with pytest.raises(ValueError):
        Coor(PDB_1Y0M, format="xyz")


def test_uppercase_extensions(tmp_path):
    import shutil

    upper = tmp_path / "STRUCTURE.PDB"
    shutil.copy(PDB_1Y0M, upper)
    coor = Coor(str(upper))
    assert coor.len == 648
    assert Coor(str(upper), format="PDB").len == 648

    out = tmp_path / "OUT.CIF"
    assert coor.write(str(out))
    assert Coor(str(out)).len == 648


def _atom_lines(path):
    return [line for line in open(path) if line.startswith(("ATOM", "HETATM"))]


def test_pdb_element_and_atom_name_columns(tmp_path):
    """Elements are right-justified in columns 77-78; atom names of
    two-letter elements start in column 13."""
    out = tmp_path / "1jd4.pdb"
    assert Coor(PDB_1JD4).write(str(out))
    with open(PDB_1JD4) as handle:
        original = [line for line in handle if line.startswith(("ATOM", "HETATM"))]
    written = _atom_lines(out)
    assert len(written) == len(original)
    for orig, new in zip(original, written):
        # Atom name (13-16) and element (77-78) columns match the input file.
        assert new[12:16] == orig[12:16]
        assert new[76:78] == orig[76:78]
    zinc = [line for line in written if line[17:20].strip() == "ZN"]
    assert zinc and all(line[12:16] == "ZN  " for line in zinc)


@pytest.mark.parametrize(
    "field, index, value",
    [("x", 0, 12345.678), ("z", 0, -1000.5), ("beta", 1, 1234.5), ("resid", 0, -1000)],
)
def test_pdb_write_rejects_values_that_overflow_columns(tmp_path, field, index, value):
    coor = Coor(PDB_1Y0M)
    getattr(coor, field)[index] = value
    with pytest.raises(RuntimeError, match="mmCIF"):
        coor.write(str(tmp_path / "overflow.pdb"))
    # mmCIF has no fixed columns, so the same structure can still be saved.
    assert coor.write(str(tmp_path / "overflow.cif"))
