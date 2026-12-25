#!/usr/bin/env python3
# coding: utf-8

"""
Tests for pdb_cpp functions
"""

import os
import pytest
import numpy as np

from pdb_cpp import Coor

# from pdb_cpp import select as select

from .datafiles import (
    PDB_1U85,
    PDB_1Y0M,
    PDB_2RRI,
    CIF_1A0A,
    CIF_FOLD_2026_DNAPROT_MODEL,
)

def test_select_atoms():
    """Test select_atoms function."""
    test = Coor(PDB_1Y0M)
    assert test.len == 648

    selec = "name CA and resname ALA"
    new = test.select_atoms(selec)
    assert new.len == 4

    selec = "backbone and resid >= 796 and resid <= 848"
    new = test.select_atoms(selec)
    assert new.len == 214

    selec = "backbone and resid 796:848"
    new = test.select_atoms(selec)
    assert new.len == 214
    
    selec = "protein and resid >= 796 and resid <= 848"
    new = test.select_atoms(selec)
    assert new.len == 463

    selec = "resname HOH and chain A"
    new = test.select_atoms(selec)
    assert new.len == 122

    selec = "name CA and chain A and resid >= 796 and resid <= 848"
    new = test.select_atoms(selec)
    assert new.len == 53

    selec = "name CA and chain A and residue >= 6 and residue <= 58"
    new = test.select_atoms(selec)
    assert new.len == 53

    selec = "name CA CX CY and chain A B C and residue >= 6 and residue <= 58"
    new = test.select_atoms(selec)
    assert new.len == 53

    selec = "name CA and chain A and residue >= 6 and residue <= 58 and residue != 30"
    new = test.select_atoms(selec)
    assert new.len == 52

    selec = "resname HOH and chain A and x > 20"
    new = test.select_atoms(selec)
    assert new.len == 56

    selec = "resname HOH and chain A and x >= 20.0"
    new = test.select_atoms(selec)
    assert new.len == 56

    selec = "name N and residue == 0"
    print(test.models[0].uniq_resid)
    print(test.models[0].name)
    new = test.select_atoms(selec)
    assert new.len == 1

    selec = "name N CA and residue 0 1 2"
    new = test.select_atoms(selec)
    assert new.len == 6


def test_select_atoms_multi_frame():
    """Test select_atoms function."""
    test = Coor(PDB_2RRI)
    assert test.len == 479

    selec = "name N CA and residue > 20 and residue < 80"
    new = test.select_atoms(selec)
    assert new.len == 16
    assert new.models[10].len == 16

    selec = "name N CA and residue > -20 and residue < 80"
    new = test.select_atoms(selec)
    assert new.len == 58
    assert new.models[10].len == 58

    selec = "name N CA and residue > 20 and residue < 80"
    new = test.select_atoms(selec, frame=19)
    assert new.len == 16
    assert new.models[10].len == 16

    selec = "x > 10"
    new = test.select_atoms(selec)
    assert new.len == 57
    assert new.models[10].len == 57

    selec = "x > 10"
    new = test.select_atoms(selec, frame=10)
    assert new.len == 58
    assert new.models[10].len == 58

    selec = "noh"
    new = test.select_atoms(selec)
    assert new.len == 237
    assert new.models[10].len == 237


def test_select_atoms_macros_1a0a():
    """Test macro selections (backbone, nucleic_back, ...) on a protein-DNA complex."""
    test = Coor(CIF_1A0A)
    assert test.len == 1767

    selec = "protein"
    new = test.select_atoms(selec)
    assert new.len == 996

    selec = "backbone"
    new = test.select_atoms(selec)
    assert new.len == 504

    selec = "dna"
    new = test.select_atoms(selec)
    assert new.len == 691

    selec = "rna"
    new = test.select_atoms(selec)
    assert new.len == 0

    selec = "nucleic"
    new = test.select_atoms(selec)
    assert new.len == 691

    selec = "nucleic_back"
    new = test.select_atoms(selec)
    assert new.len == 202

    selec = "noh"
    new = test.select_atoms(selec)
    assert new.len == 1767

    selec = "ions"
    new = test.select_atoms(selec)
    assert new.len == 0


def test_select_atoms_macros_fold_model():
    """Test macro selections (backbone, nucleic_back, ...) on an AlphaFold3 protein-DNA model."""
    test = Coor(CIF_FOLD_2026_DNAPROT_MODEL)
    assert test.len == 1695

    selec = "protein"
    new = test.select_atoms(selec)
    assert new.len == 996

    selec = "backbone"
    new = test.select_atoms(selec)
    assert new.len == 504

    selec = "dna"
    new = test.select_atoms(selec)
    assert new.len == 699

    selec = "rna"
    new = test.select_atoms(selec)
    assert new.len == 0

    selec = "nucleic"
    new = test.select_atoms(selec)
    assert new.len == 699

    selec = "nucleic_back"
    new = test.select_atoms(selec)
    assert new.len == 204

    selec = "noh"
    new = test.select_atoms(selec)
    assert new.len == 1695

    selec = "ions"
    new = test.select_atoms(selec)
    assert new.len == 0


def test_select_atoms_within(tmp_path):
    """Test select_atoms function with within selection."""

    test = Coor(PDB_1Y0M)

    selec = "name CA and chain A"
    new = test.select_atoms(selec)
    assert new.len == 61

    selec = "name CA and within 5.0 of resname HOH and chain A"
    new = test.select_atoms(selec)
    assert new.len == 48

    selec = "name CA and within 1.0 of resname HOH and chain A"
    new = test.select_atoms(selec)
    assert new.len == 0

    selec = "name CX and within 10.0 of resname HOH and chain A"
    new = test.select_atoms(selec)
    assert new.len == 0

    selec = "name CA and not within 5 of resname HOH and chain A"
    new = test.select_atoms(selec)
    assert new.len == 13

    selec = "name CA and within 5 of not resname HOH ALA GLY SER TRP THR PRO TYR PHE GLU ASP HIS ARG LYS"
    new = test.select_atoms(selec)
    assert new.len == 49


def test_select_atoms_within_multi_frame():
    """Test select_atoms function."""
    test = Coor(PDB_2RRI)
    assert test.len == 479

    selec = "residue 20"
    new = test.select_atoms(selec)
    assert new.len == 22

    selec = "within 5 of residue 20"
    new = test.select_atoms(selec)
    assert new.len == 96
    assert new.models[19].len == 96

    selec = "within 5 of residue 20"
    new = test.select_atoms(selec, frame=15)
    assert new.len == 99
    assert new.models[10].len == 99


def test_select_atoms_conect_update():
    """Ensure CONECT records are renumbered after selection."""
    test = Coor(PDB_1U85)

    assert 529 in test.conect
    assert 139 in test.conect

    new = test.select_atoms("num 139 529")
    assert new.len == 2

    assert new.num == [1, 2]
    assert new.conect[1] == [2]
    assert new.conect[2] == [1]


def test_select_nucleic_and_protein():
    """Select protein and nucleic chains separately in a protein-DNA complex."""
    test = Coor(CIF_1A0A)

    # Protein selection returns only chains C and D (label_asym_id)
    prot = test.select_atoms("protein")
    assert prot.len == 996
    prot_chains = set(prot.get_aa_seq().keys())
    assert prot_chains == {"C", "D"}

    # Nucleic selection returns only chains A and B (label_asym_id)
    nuc = test.select_atoms("nucleic")
    assert nuc.len == 691

    # Combining by explicit chain returns the expected count
    chain_ab = test.select_atoms("chain A B")
    assert chain_ab.len == 691  # DNA chains A and B only

    chain_cd = test.select_atoms("chain C D")
    assert chain_cd.len == 996  # Protein chains C and D only


def _masks(coor):
    name = np.array(coor.name_str, dtype=object)
    resname = np.array(coor.resname_str, dtype=object)
    resid = np.array(list(coor.resid), dtype=int)
    return name, resname, resid


def test_select_nested_parentheses():
    """Nested parentheses must resume parsing after the matching ')'."""
    test = Coor(PDB_1Y0M)
    name, _, resid = _masks(test)
    ca = name == "CA"

    expected = ((ca & (resid == 791)) | (resid == 792)).sum()
    assert test.select_atoms("(name CA and (resid 791)) or resid 792").len == expected

    expected = ((((resid == 791) | (resid == 792)) & ca) | (name == "N")).sum()
    assert (
        test.select_atoms("((resid 791 or resid 792) and name CA) or name N").len
        == expected
    )

    expected = (ca & ((resid == 791) | (resid == 792))).sum()
    assert test.select_atoms("name CA and ((resid 791) or resid 792)").len == expected


def test_select_negated_nicknames():
    """'not <nickname>' must negate the whole nickname definition."""
    test = Coor(PDB_1Y0M)
    n_backbone = test.select_atoms("backbone").len
    n_protein = test.select_atoms("protein").len
    assert test.select_atoms("not backbone").len == test.len - n_backbone
    assert test.select_atoms("protein and not backbone").len == n_protein - n_backbone
    assert test.select_atoms("not not backbone").len == n_backbone
    assert test.select_atoms("not noh").len == 0


def test_select_occupancy_and_ranges():
    """'occupancy' keyword and 'a:b' / 'a to b' ranges."""
    test = Coor(PDB_1Y0M)
    _, _, resid = _masks(test)
    occ = np.array(list(test.occ), dtype=float)

    assert test.select_atoms("occupancy > 0.5").len == (occ > 0.5).sum()

    expected = ((resid >= 791) & (resid <= 795)).sum()
    assert test.select_atoms("resid 791:795").len == expected
    assert test.select_atoms("resid 791 to 795").len == expected
    expected = (((resid >= 791) & (resid <= 795)) | (resid == 800)).sum()
    assert test.select_atoms("resid 791:795 800").len == expected


def test_select_elem_occ_water():
    """'elem' and 'occ' keywords and the 'water' shortcut."""
    test = Coor(PDB_1Y0M)
    elem = np.array(list(test.elem_str))
    resname = np.array(list(test.resname_str))
    occ = np.array(list(test.occ), dtype=float)

    assert test.select_atoms("elem S").len == (elem == "S").sum() > 0
    assert test.select_atoms("elem C N").len == np.isin(elem, ["C", "N"]).sum()
    assert test.select_atoms("not elem C").len == (elem != "C").sum()
    assert test.select_atoms("occ > 0.5").len == (occ > 0.5).sum()
    assert test.select_atoms("occ > 0.5").len == test.select_atoms("occupancy > 0.5").len

    n_water = (resname == "HOH").sum()
    assert n_water > 0
    assert test.select_atoms("water").len == n_water
    assert test.select_atoms("not water").len == test.len - n_water


@pytest.mark.parametrize(
    "selection",
    [
        "resid",
        "name",
        "within 5 of",
        "within 5 of not",
        "within 5 chain A",
        "(name CA",
        "name CA)",
        "name CA and",
        "and name CA",
        "not",
        "",
        "()",
        "resnam ALA",
        "resid 1:",
    ],
)
def test_select_invalid_raises(selection):
    """Malformed selections must raise instead of crashing or misbehaving."""
    test = Coor(PDB_1Y0M)
    with pytest.raises(Exception):
        test.select_atoms(selection)


def _altloc_backbone_pdb(tmp_path):
    """Three backbone residues: no altloc, altlocs E/F, altloc B only."""
    rows = [(1, " "), (2, "E"), (2, "F"), (3, "B")]
    lines, serial = [], 1
    for resid, alt in rows:
        for k, atom in enumerate(["N", "CA", "C", "O"]):
            lines.append(
                f"ATOM  {serial:5d}  {atom:<3s}{alt}ALA A{resid:4d}    "
                f"{resid * 3.8 + k:8.3f}{0.0:8.3f}{0.0:8.3f}  0.50 20.00           {atom[0]}"
            )
            serial += 1
    path = tmp_path / "altloc.pdb"
    path.write_text("\n".join(lines) + "\nEND\n")
    return str(path)


def test_remove_incomplete_backbone_keeps_first_altloc(tmp_path):
    from pdb_cpp.select import remove_incomplete_backbone_residues

    coor = Coor(_altloc_backbone_pdb(tmp_path))
    clean = remove_incomplete_backbone_residues(coor)
    # Every residue keeps exactly one copy of its backbone (E for residue 2,
    # B for residue 3) instead of being dropped as "incomplete".
    assert list(clean.resid) == [1] * 4 + [2] * 4 + [3] * 4
    assert list(clean.alterloc_str) == [""] * 4 + ["E"] * 4 + ["B"] * 4


# ---------------------------------------------------------------------------
# Numeric ranges: "a:b" and "a to b" (inclusive) for every numeric keyword.
# Each selection is compared atom by atom with a NumPy reference.
# ---------------------------------------------------------------------------


def _int_column(coor, keyword):
    getter = {"resid": coor.get_resid, "residue": coor.get_uniqresid, "num": coor.get_num}[keyword]
    return np.asarray(getter())


def _float_column(coor, keyword):
    values = {
        "x": coor.get_x,
        "y": coor.get_y,
        "z": coor.get_z,
        "beta": coor.get_beta,
        "occ": coor.get_occ,
        "occupancy": coor.get_occ,
    }[keyword]()
    # Values are stored as float32 and compared with float32 bounds.
    return np.asarray(values).astype(np.float32)


def _assert_selects(coor, selection, mask, frame=0):
    expected = np.flatnonzero(mask).tolist()
    assert coor.get_index_select(selection, frame=frame) == expected, selection
    assert coor.select_atoms(selection, frame=frame).len == len(expected), selection


@pytest.mark.parametrize("keyword", ["resid", "residue", "num"])
@pytest.mark.parametrize(
    "template, ranges",
    [
        ("{kw} {a}:{b}", [("a", "b")]),
        ("{kw} {a} to {b}", [("a", "b")]),
        ("{kw} {a} : {b}", [("a", "b")]),
        ("{kw} {a}: {b}", [("a", "b")]),
        ("{kw} {a} :{b}", [("a", "b")]),
        ("{kw} {b}:{a}", [("a", "b")]),  # reversed bounds
        ("{kw} {a}:{a}", [("a", "a")]),  # single-value range
    ],
    ids=["colon", "to", "spaced_colon", "colon_space_after", "colon_space_before", "reversed", "single_point"],
)
def test_select_integer_range_forms(keyword, template, ranges):
    coor = Coor(PDB_1Y0M)
    values = _int_column(coor, keyword)
    bounds = {"a": int(np.percentile(values, 25)), "b": int(np.percentile(values, 60))}
    selection = template.format(kw=keyword, **bounds)
    mask = np.zeros(len(values), dtype=bool)
    for lo, hi in ranges:
        mask |= (values >= bounds[lo]) & (values <= bounds[hi])
    assert mask.any()
    _assert_selects(coor, selection, mask)


@pytest.mark.parametrize("keyword", ["resid", "residue", "num"])
def test_select_integer_multiple_ranges_and_values(keyword):
    coor = Coor(PDB_1Y0M)
    values = _int_column(coor, keyword)
    v = np.unique(values)
    a, b, c, d, e = (int(v[int(len(v) * f)]) for f in (0.05, 0.15, 0.4, 0.5, 0.8))
    mask = ((values >= a) & (values <= b)) | ((values >= c) & (values <= d)) | (values == e)
    _assert_selects(coor, f"{keyword} {a}:{b} {c} to {d} {e}", mask)
    _assert_selects(coor, f"{keyword} {e} {c}:{d} {a}:{b}", mask)


def test_select_num_range():
    coor = Coor(PDB_1Y0M)
    num = _int_column(coor, "num")
    _assert_selects(coor, "num 10:100", (num >= 10) & (num <= 100))
    _assert_selects(coor, "num 10 to 100", (num >= 10) & (num <= 100))
    _assert_selects(coor, "num 1:1", num == 1)
    # Ranges partly or fully outside the data.
    _assert_selects(coor, "num -50:5", (num >= -50) & (num <= 5))
    _assert_selects(coor, f"num {num.max() - 2}:{num.max() + 1000}", num >= num.max() - 2)
    _assert_selects(coor, f"num {num.max() + 1}:{num.max() + 10}", np.zeros(len(num), dtype=bool))


def test_select_resid_negative_range():
    coor = Coor(PDB_1Y0M)
    # Shift residue numbers so the structure spans negative and positive values.
    resid = _int_column(coor, "resid")
    shifted = resid - 800
    coor.resid[:] = shifted
    _assert_selects(coor, "resid -5:-1", (shifted >= -5) & (shifted <= -1))
    _assert_selects(coor, "resid -3:3", (shifted >= -3) & (shifted <= 3))
    _assert_selects(coor, "resid -3 to 3", (shifted >= -3) & (shifted <= 3))
    _assert_selects(coor, "resid 3:-3", (shifted >= -3) & (shifted <= 3))


@pytest.mark.parametrize("keyword", ["x", "y", "z", "beta", "occ", "occupancy"])
def test_select_float_ranges(keyword):
    coor = Coor(PDB_1Y0M)
    values = _float_column(coor, keyword)
    lo = float(np.round(np.percentile(values, 20), 2))
    hi = float(np.round(np.percentile(values, 70), 2))
    mask = (values >= np.float32(lo)) & (values <= np.float32(hi))
    _assert_selects(coor, f"{keyword} {lo}:{hi}", mask)
    _assert_selects(coor, f"{keyword} {lo} to {hi}", mask)
    _assert_selects(coor, f"{keyword} {hi}:{lo}", mask)


def test_select_float_range_number_formats():
    coor = Coor(PDB_1Y0M)
    x = _float_column(coor, "x")
    _assert_selects(coor, "x -5:5", (x >= -5) & (x <= 5))
    _assert_selects(coor, "x -5.0 to 5.", (x >= -5) & (x <= 5))
    _assert_selects(coor, "x 1e1:2e1", (x >= 10) & (x <= 20))
    # An exact stored value is included at both ends of an inclusive range.
    edge = float(x[0])
    _assert_selects(coor, f"x {edge!r}:{edge!r}", x == np.float32(edge))


def test_select_ranges_in_boolean_expressions():
    coor = Coor(PDB_1Y0M)
    name, resname, resid = _masks(coor)
    num = _int_column(coor, "num")
    x = _float_column(coor, "x")
    in_res = (resid >= 795) & (resid <= 810)

    _assert_selects(coor, "not resid 795:810", ~in_res)
    _assert_selects(coor, "resid 795:810 and name CA", in_res & (name == "CA"))
    _assert_selects(coor, "name CA and resid 795 to 810", in_res & (name == "CA"))
    _assert_selects(coor, "resid 795:810 or num 1:3", in_res | ((num >= 1) & (num <= 3)))
    _assert_selects(coor, "(resid 795:810) and not (name N C O)", in_res & ~np.isin(name, ["N", "C", "O"]))
    _assert_selects(coor, "resid 795:810 and x 0:10", in_res & (x >= 0) & (x <= 10))
    _assert_selects(coor, "resid 795:810 and resid 800:900", (resid >= 800) & (resid <= 810))
    _assert_selects(coor, "resid 795:810 and resid >= 805", (resid >= 805) & (resid <= 810))


def test_select_within_range():
    coor = Coor(PDB_1Y0M)
    _, _, resid = _masks(coor)
    xyz = np.asarray(coor.xyz)
    target = (resid >= 795) & (resid <= 796)
    distance = np.linalg.norm(xyz[:, None, :] - xyz[target][None, :, :], axis=2).min(axis=1)
    _assert_selects(coor, "within 3.0 of resid 795:796", distance < 3.0)
    _assert_selects(coor, "within 3.0 of resid 795 to 796", distance < 3.0)


def test_select_ranges_per_frame():
    coor = Coor(PDB_2RRI)
    assert coor.model_num > 1
    for frame in (0, coor.model_num - 1):
        resid = np.asarray(coor.get_resid(frame))
        x = np.asarray(coor.get_x(frame)).astype(np.float32)
        _assert_selects(coor, "resid 5:12", (resid >= 5) & (resid <= 12), frame=frame)
        _assert_selects(coor, "x -2.5:3.5", (x >= -2.5) & (x <= 3.5), frame=frame)


@pytest.mark.parametrize(
    "selection",
    [
        # Malformed ranges.
        "resid 1:",
        "resid :10",
        "resid 1 to",
        "resid to 5",
        "resid 1:10:20",
        "resid 1::10",
        "num : ",
        "x 1.0:",
        # Bounds that are not numbers; integer keywords reject decimals
        # instead of truncating them.
        "resid a:b",
        "resid 1.5:3",
        "num 10:100.7",
        "residue 1:2.5",
        "resid 1.5",
        "num 3.9",
        "x 1.0abc:2.0",
        # Ranges are only defined for numeric keywords.
        "chain A:B",
        "chain A to B",
        "name CA:CB",
        "resname ALA:GLY",
        "elem C:N",
        "altloc A:B",
        # Comparison operators take exactly one value.
        "resid == 795:800",
        "resid < 795:800",
        "resid == 795 800",
        "x > 1.0 2.0",
        "name == CA CB",
        "chain != A B",
    ],
)
def test_select_invalid_ranges_raise(selection):
    coor = Coor(PDB_1Y0M)
    with pytest.raises(ValueError):
        coor.select_atoms(selection)
