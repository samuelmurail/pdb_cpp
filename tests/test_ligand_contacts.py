"""Compare mmCIF connectivity with geometry for selected protein–ligand pairs."""

import csv
from pathlib import Path

import numpy as np
import pytest

from pdb_cpp import Coor, geom
from .datafiles import TEST_FILE_PATH


DATA = Path(TEST_FILE_PATH) / "ligand_contacts"
with (DATA / "sites.csv").open(encoding="utf-8", newline="") as stream:
    SITES = list(csv.DictReader(stream))

# Upper bounds in angstroms for just the element pairs in this fixture.
# See issue #1. These are test labels, not a bond inference API.
LIMIT = {"SC": 2.05, "SS": 2.30, "OC": 1.60, "OS": 1.80, "OB": 1.70, "NC": 1.65}


def _atom_index(coor, serial, expected):
    # select_atoms() would renumber the atoms, invalidating the connectivity keys.
    (index,) = coor.get_index_select(f"num {serial}")
    residue = f"{coor.resname_str[index]}{coor.resid[index]}"
    label = f"{coor.chain_str[index]}:{residue}:{coor.name_str[index]}"
    if coor.alterloc_str[index]:
        label += ":" + coor.alterloc_str[index]
    assert label == expected
    return index


def _site_id(row):
    return f"{row['entry']}-v{row['revision']}-{row['protein_atom']}-{row['expected']}"


@pytest.mark.parametrize("site", SITES, ids=_site_id)
def test_ligand_contact(site):
    coor = Coor(str(DATA / f"{site['entry']}_v{site['revision']}.cif"))
    i = _atom_index(coor, site["protein_id"], site["protein_atom"])
    j = _atom_index(coor, site["ligand_id"], site["ligand_atom"])
    xyz = coor.xyz
    distance = geom.distance_matrix(xyz[[i]], xyz[[j]])[0, 0]
    assert distance == pytest.approx(float(site["distance_A"]), abs=0.001)

    a, b = int(coor.num[i]), int(coor.num[j])
    links = coor.conect
    recorded = b in links.get(a, [])
    assert recorded == (a in links.get(b, []))
    elements = coor.elem_str[i].upper() + coor.elem_str[j].upper()
    if distance <= LIMIT[elements]:
        outcome = "recorded" if recorded else "missing_record"
    else:
        assert not recorded
        outcome = "no_bond"
    assert outcome == site["expected"]


def test_6t5v_revision_changes_only_the_target_link():
    """The same four atoms retain Ser17–Mg while the Cys12–MKZ link disappears."""
    before = Coor(str(DATA / "6T5V_v1.2.cif"))
    after = Coor(str(DATA / "6T5V_v1.3.cif"))
    np.testing.assert_array_equal(before.num, after.num)
    np.testing.assert_array_equal(before.xyz, after.xyz)
    magnesium = {119: [1357], 1357: [119]}
    assert before.conect == {**magnesium, 89: [1416], 1416: [89]}
    assert after.conect == magnesium
