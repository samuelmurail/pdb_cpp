#!/usr/bin/env python3
# coding: utf-8

"""Tests for NumPy-backed per-atom field getters and bulk setters."""

import numpy as np
import pytest

from pdb_cpp import Coor

from .datafiles import PDB_1Y0M, PDB_2RRI


@pytest.fixture
def coor():
    return Coor(PDB_1Y0M)


def test_numeric_getters_return_numpy_arrays(coor):
    x = coor.get_x()
    assert isinstance(x, np.ndarray)
    # float32 storage is widened so values match the former Python floats.
    assert x.dtype == np.float64
    assert x[0] == pytest.approx(-1.432, abs=1e-6)
    assert coor.get_resid().dtype == np.int64
    assert coor.get_num().dtype == np.int64
    assert coor.get_uniqresid().dtype == np.int64
    assert len(coor.get_x()) == coor.size()


def test_model_numeric_getters_return_numpy_arrays(coor):
    model = coor.models[0]
    assert isinstance(model.get_y(), np.ndarray)
    assert model.get_beta().dtype == np.float64
    assert model.get_field().dtype == np.bool_
    np.testing.assert_array_equal(model.get_z(), coor.get_z())


def test_getters_follow_frame_argument():
    coor = Coor(PDB_2RRI)
    assert not np.array_equal(coor.get_x(0), coor.get_x(1))
    np.testing.assert_array_equal(coor.get_x(1), coor.models[1].get_x())
    with pytest.raises(IndexError):
        coor.get_x(coor.model_size())


def test_getter_returns_a_copy(coor):
    x = coor.get_x()
    x[0] = 123.0
    assert coor.get_x()[0] != 123.0


def test_char_array_getters(coor):
    names = coor.get_name_array()
    assert names.dtype == np.dtype("S5")
    assert names.astype(str).tolist()[:4] == ["N", "CA", "C", "O"]
    # The legacy list-of-characters getter is unchanged.
    assert coor.get_name()[0][:1] == ["N"]
    assert coor.get_chain_array().dtype == np.dtype("S2")
    assert coor.get_resname_array().astype(str).tolist() == coor.resname_str


def test_string_properties_and_arrays_agree(coor):
    assert np.asarray(coor.name).tolist() == coor.name_str
    assert np.asarray(coor.chain).tolist() == coor.chain_str
    assert len(coor.elem_str) == coor.size()


def test_proxy_scalar_index_returns_python_scalar(coor):
    assert type(coor.x[0]) is float
    assert type(coor.resid[0]) is int
    assert isinstance(coor.x[:3], np.ndarray)
    assert coor.x[-1] == coor.get_x()[-1]


def test_has_contact_defaults_to_false(coor):
    assert list(coor.has_contact) == [False] * coor.size()
    coor.has_contact[[0, 2]] = True
    assert coor.get_has_contact()[:3].tolist() == [True, False, True]


def test_bulk_setter_broadcast_and_sequence(coor):
    coor.beta[:] = 1.5
    assert np.all(coor.get_beta() == 1.5)

    coor.x[[0, -1]] = [10.0, 20.0]
    x = coor.get_x()
    assert (x[0], x[-1]) == (10.0, 20.0)

    mask = np.zeros(coor.size(), dtype=bool)
    mask[1] = True
    coor.resid[mask] = 42
    assert coor.resid[1] == 42


def test_xyz_setter_roundtrip(coor):
    xyz = coor.xyz + 1.0
    coor.xyz = xyz
    np.testing.assert_allclose(coor.xyz, xyz, atol=1e-4)


def test_string_bulk_setters(coor):
    coor.chain[:3] = ["X", "Y", "Z"]
    coor.name[3] = "OXT"
    assert coor.chain_str[:3] == ["X", "Y", "Z"]
    assert coor.name_str[3] == "OXT"


def test_model_bulk_setter():
    model = Coor(PDB_1Y0M).models[0]
    model.occ[:2] = [0.25, 0.75]
    assert model.get_occ()[:2].tolist() == [0.25, 0.75]


def test_direct_many_setters(coor):
    coor.set_beta_many(np.array([0, 2]), [3.0, 4.0])
    assert coor.get_beta()[[0, 2]].tolist() == [3.0, 4.0]
    coor.set_num_many([1], [9])
    assert coor.num[1] == 9
    with pytest.raises(ValueError):
        coor.set_beta_many([0, 1], [1.0, 2.0, 3.0])
    with pytest.raises(IndexError):
        coor.set_beta_many([coor.size()], [1.0])
    with pytest.raises(IndexError):
        coor.set_beta_many([-1], [1.0])


def test_bulk_setter_validation(coor):
    with pytest.raises(ValueError):
        coor.x[:3] = [1.0, 2.0]
    with pytest.raises(IndexError):
        coor.x[coor.size()] = 1.0
    with pytest.raises(TypeError):
        coor.resid[0] = 1.5
    with pytest.raises(TypeError):
        coor.x[0] = "abc"
    with pytest.raises(OverflowError):
        coor.resid[0] = 2**40
    with pytest.raises(ValueError):
        coor.x[:2] = [[1.0, 2.0], [3.0, 4.0]]


def test_empty_assignment_is_a_noop(coor):
    before = coor.get_x()
    coor.x[[]] = []
    np.testing.assert_array_equal(coor.get_x(), before)
