#!/usr/bin/env python3
# coding: utf-8

"""Python-facing property helpers for the C++ coordinate objects.

This module monkey-patches the compiled ``Coor`` and ``Model`` classes so they
behave more naturally from Python, including NumPy-friendly field access and
optional PDB-ID loading.
"""

import os

import numpy as np

from .core import Coor, Model
from . import rcsb


# Allowed NumPy dtype kinds for values written to numeric fields. They mirror
# what the per-atom pybind11 setters accept (ints reject floats; floats and
# bools accept any real number).
_NUMERIC_SETTER_KINDS = {
    "get_x": "iubf", "get_y": "iubf", "get_z": "iubf",
    "get_beta": "iubf", "get_occ": "iubf",
    "get_num": "iub", "get_resid": "iub", "get_uniqresid": "iub",
    "get_has_contact": "iubf",
}
_INT32_MIN, _INT32_MAX = -(2**31), 2**31 - 1


class _FieldProxy:
    """Proxy for a per-atom field that supports indexed get/set.

    Holds a reference to the original C++ object (Coor or Model) and
    calls the named getter/setter methods directly, so writes always
    propagate back into the underlying data.

    Numeric fields are read as NumPy arrays and written in one C++ call
    (``set_<field>_many``), so slicing and bulk assignment stay vectorised.

    Supports::

        obj.beta[indices] = 42.0      # broadcast scalar
        obj.x[indices] = array        # assign array
        obj.chain[indices] = "B"      # broadcast string
    """

    __slots__ = ("_target", "_getter", "_setter")

    def __init__(self, target, getter: str, setter: str):
        object.__setattr__(self, "_target", target)
        object.__setattr__(self, "_getter", getter)
        object.__setattr__(self, "_setter", setter)

    def _raw(self):
        return getattr(self._target, self._getter)()

    def _as_list(self):
        raw = self._raw()
        return raw.tolist() if isinstance(raw, np.ndarray) else list(raw)

    def _get_array(self):
        fast = getattr(self._target, self._getter + "_array", None)
        if fast is not None:
            # Fixed-size char fields (name, resname, chain, ...) -> strings.
            return fast().astype(str)
        return np.asarray(self._raw())

    def _normalize_indices(self, index, size):
        """Return ``index`` as a non-negative int64 array, bounds-checked."""
        if isinstance(index, slice):
            return np.arange(size, dtype=np.int64)[index]

        if np.isscalar(index):
            idx = np.array([int(index)], dtype=np.int64)
        else:
            idx_arr = np.asarray(index)
            if idx_arr.dtype == bool:
                if idx_arr.size != size:
                    raise IndexError("Boolean index must match field length")
                return np.flatnonzero(idx_arr).astype(np.int64)
            if idx_arr.dtype.kind in "iu":
                idx = idx_arr.ravel().astype(np.int64)
            else:
                idx = np.array([int(i) for i in idx_arr.ravel().tolist()], dtype=np.int64)

        bad = (idx < -size) | (idx >= size)
        if bad.any():
            raise IndexError(f"Index {int(idx[bad][0])} out of range for field of length {size}")
        return np.where(idx < 0, idx + size, idx)

    def _coerce_numeric_values(self, value, allowed_kinds):
        values = np.asarray(value)
        if values.ndim > 1:
            raise ValueError("Values must be a scalar or a one-dimensional sequence")
        values = values.reshape(-1)
        if values.size and values.dtype.kind not in allowed_kinds:
            raise TypeError(
                f"Cannot assign values of dtype {values.dtype} to field '{self._getter[4:]}'"
            )
        if values.size and allowed_kinds == "iub":
            if values.min() < _INT32_MIN or values.max() > _INT32_MAX:
                raise OverflowError(f"Value out of range for integer field '{self._getter[4:]}'")
        return values

    def __getitem__(self, index):
        raw = self._raw()
        if isinstance(raw, np.ndarray):
            out = raw[index]
            # A single element comes back as a plain Python scalar.
            return out.item() if isinstance(out, np.generic) else out
        if np.isscalar(index):
            return raw[index]
        if isinstance(index, slice):
            return raw[index]
        idx_arr = np.asarray(index)
        if idx_arr.dtype == bool:
            if idx_arr.size != len(raw):
                raise IndexError("Boolean index must match field length")
            return [v for v, keep in zip(raw, idx_arr.tolist()) if keep]
        return [raw[i] for i in index]

    def __setitem__(self, index, value):
        indices = self._normalize_indices(index, len(self))
        scalar = isinstance(value, str) or np.isscalar(value)

        allowed_kinds = _NUMERIC_SETTER_KINDS.get(self._getter)
        if allowed_kinds is not None:
            values = self._coerce_numeric_values(value, allowed_kinds)
        else:
            values = [value] if scalar else list(value)

        if not scalar and len(values) != len(indices):
            raise ValueError("Value length must match indexed selection length")
        if len(indices) == 0:
            return

        bulk = getattr(self._target, self._setter + "_many", None)
        if bulk is not None:
            bulk(indices, values)
            return
        setter = getattr(self._target, self._setter)
        for k, i in enumerate(indices.tolist()):
            setter(i, values[0] if scalar else values[k])

    def __len__(self):
        fast = getattr(self._target, self._getter + "_array", None)
        return len(fast() if fast is not None else self._raw())

    def __iter__(self):
        return iter(self._as_list())

    def __repr__(self):
        return repr(self._as_list())

    def __eq__(self, other):
        left = self._as_list()
        if isinstance(other, _FieldProxy):
            return left == other._as_list()
        return left == other

    def __ne__(self, other):
        return not self.__eq__(other)

    def __array__(self, dtype=None, copy=None):
        if copy is False:
            raise ValueError("A copy is always needed to build an array from this field")
        arr = self._get_array()
        return arr.astype(dtype, copy=False) if dtype is not None else arr


_coor_init = Coor.__init__


def _fetch_mmcif(pdb_id):
    """Fetch and cache the asymmetric-unit mmCIF file for a PDB ID."""
    return rcsb.download_structure(pdb_id, structure="asymmetric_unit", file_format="cif")


def _coor_init_with_pdb_id(
    self,
    coor_in=None,
    pdb_id=None,
    format="",
    rcsb_structure="asymmetric_unit",
    assembly_id=1,
    cache_dir=None,
    force_download=False,
):
    """Initialize a Coor object from a file path or PDB ID.

    Parameters
    ----------
    coor_in : str, optional
        Path to a coordinate file.
    pdb_id : str, optional
        PDB ID to fetch from RCSB.
    format : str, optional
        Force a specific file format: ``'pdb'``, ``'cif'``, ``'pqr'``, or
        ``'gro'``. Defaults to ``""`` (infer from file extension).
    rcsb_structure : str, optional
        Either ``"asymmetric_unit"`` or ``"biological_assembly"``.
    assembly_id : int, optional
        Assembly identifier when ``rcsb_structure`` is
        ``"biological_assembly"``.
    cache_dir : str, optional
        Cache directory for downloaded RCSB files.
    force_download : bool, optional
        Re-download cached RCSB files.

    Returns
    -------
    None
    """
    _coor_init(self)
    if coor_in is not None and pdb_id is not None:
        raise ValueError("Provide only one of coor_in or pdb_id")
    if pdb_id is not None:
        local_path = rcsb.download_structure(
            pdb_id,
            structure=rcsb_structure,
            file_format="cif",
            assembly_id=assembly_id,
            cache_dir=cache_dir,
            force_download=force_download,
        )
        _read_or_raise(self, local_path, format)
    elif coor_in is not None:
        _read_or_raise(self, coor_in, format)


def _read_or_raise(coor, path, format=""):
    """Read ``path`` into ``coor``; raise instead of leaving it empty."""
    path = os.fspath(path)
    if not os.path.isfile(path):
        raise FileNotFoundError(f"No such coordinate file: {path!r}")
    if not coor.read(path, format):
        hint = f"format {format!r}" if format else "its extension"
        raise ValueError(
            f"Could not read any atoms from {path!r} using {hint}; supported "
            "formats are 'pdb', 'cif', 'pqr' and 'gro'."
        )


Coor.__init__ = _coor_init_with_pdb_id


def _in_file_chain_order(method):
    """Wrap a C++ method returning ``{chain: sequence}`` so the chains come in
    file order. The C++ side uses an unordered map, whose iteration order
    differs between standard libraries (e.g. MSVC vs libstdc++/libc++)."""

    def wrapper(self, *args, **kwargs):
        sequences = method(self, *args, **kwargs)
        ordered = {chain: sequences[chain] for chain in self.get_uniq_chain_str() if chain in sequences}
        # Chains missing from the active model (if any) keep a stable order.
        for chain in sorted(sequences):
            ordered.setdefault(chain, sequences[chain])
        return ordered

    wrapper.__name__ = method.__name__
    wrapper.__doc__ = method.__doc__
    return wrapper


for _name in ("get_aa_seq", "get_aa_DL_seq", "get_aa_na_seq"):
    setattr(Coor, _name, _in_file_chain_order(getattr(Coor, _name)))


def _char_field_str_list(obj, field):
    """Return a char field as strings, with NUL padding and spaces removed."""
    raw = getattr(obj, f"get_{field}_array")()
    return [value.replace(" ", "") for value in raw.astype(str).tolist()]


def _coerce_xyz_array(xyz_values, expected_len):
    """Validate and normalize an xyz array to shape (N, 3)."""
    xyz = np.asarray(xyz_values, dtype=float)
    if xyz.ndim != 2 or xyz.shape[1] != 3:
        raise ValueError("xyz must have shape (N, 3)")
    if xyz.shape[0] != expected_len:
        raise ValueError(
            f"xyz first dimension ({xyz.shape[0]}) must match atom count ({expected_len})"
        )
    return xyz


# Attach Python properties to the compiled bindings so callers can use array-like
# access patterns directly on the objects they already know.
@property
def num(self):
    return _FieldProxy(self, 'get_num', 'set_num')


@property
def uniq_resid(self):
    return _FieldProxy(self, 'get_uniqresid', 'set_uniqresid')


@property
def name(self):
    return _FieldProxy(self, 'get_name', 'set_name')


@property
def chain(self):
    return _FieldProxy(self, 'get_chain', 'set_chain')


@property
def resname(self):
    return _FieldProxy(self, 'get_resname', 'set_resname')


@property
def resid(self):
    return _FieldProxy(self, 'get_resid', 'set_resid')


@property
def x(self):
    return _FieldProxy(self, 'get_x', 'set_x')


@property
def y(self):
    return _FieldProxy(self, 'get_y', 'set_y')


@property
def z(self):
    return _FieldProxy(self, 'get_z', 'set_z')


@property
def beta(self):
    return _FieldProxy(self, 'get_beta', 'set_beta')


@property
def occ(self):
    return _FieldProxy(self, 'get_occ', 'set_occ')


@property
def xyz(self):
    return np.column_stack((self.get_x(), self.get_y(), self.get_z()))


@xyz.setter
def xyz(self, xyz_values):
    xyz_array = _coerce_xyz_array(xyz_values, self.size())
    self.x[:] = xyz_array[:, 0]
    self.y[:] = xyz_array[:, 1]
    self.z[:] = xyz_array[:, 2]


@property
def chain_str(self):
    return self.get_chain_str()


@property
def name_str(self):
    return _char_field_str_list(self, "name")


@property
def resname_str(self):
    return _char_field_str_list(self, "resname")


@property
def elem_str(self):
    return _char_field_str_list(self, "elem")


@property
def alterloc_str(self):
    return _char_field_str_list(self, "alterloc")


@property
def insertres_str(self):
    return _char_field_str_list(self, "insertres")


Model.num = num
Model.uniq_resid = uniq_resid
Model.name = name
Model.chain = chain
Model.resname = resname
Model.resid = resid
Model.x = x
Model.y = y
Model.z = z
Model.beta = beta
Model.occ = occ
Model.xyz = xyz
Model.chain_str = chain_str


@property
def has_contact(self):
    if len(self.get_has_contact()) == 0 and self.size() > 0:
        self.set_has_contact([False] * self.size())
    return _FieldProxy(self, 'get_has_contact', 'set_has_contact_at')


@has_contact.setter
def has_contact(self, values):
    self.set_has_contact(values)


Model.has_contact = has_contact
Model.name_str = name_str
Model.resname_str = resname_str
Model.elem_str = elem_str
Model.alterloc_str = alterloc_str
Model.insertres_str = insertres_str


@property
def length(self):  # Call it length to avoid conflict with len()
    """Return the number of atoms in the selection.

    Returns
    -------
    int
        Number of atoms.
    """
    return self.size()


Model.len = length
Coor.len = length


@property
def models(self):
    """Return all models of the selection.

    Returns
    -------
    list[Model]
        List of models.
    """
    return self.get_all_Models()


@property
def model_num(self):
    """Return the number of models in the selection.

    Returns
    -------
    int
        Number of models.
    """
    return self.model_size()


Coor.models = models
Coor.model_num = model_num


@property
def resname(self):
    return _FieldProxy(self, 'get_resname', 'set_resname')


@property
def resid(self):
    return _FieldProxy(self, 'get_resid', 'set_resid')


@property
def uniq_resid(self):
    return _FieldProxy(self, 'get_uniqresid', 'set_uniqresid')


@property
def chain(self):
    return _FieldProxy(self, 'get_chain', 'set_chain')


@property
def name(self):
    return _FieldProxy(self, 'get_name', 'set_name')


@property
def num(self):
    return _FieldProxy(self, 'get_num', 'set_num')


@property
def x(self):
    return _FieldProxy(self, 'get_x', 'set_x')


@property
def y(self):
    return _FieldProxy(self, 'get_y', 'set_y')


@property
def z(self):
    return _FieldProxy(self, 'get_z', 'set_z')


@property
def beta(self):
    return _FieldProxy(self, 'get_beta', 'set_beta')


@property
def occ(self):
    return _FieldProxy(self, 'get_occ', 'set_occ')


@property
def xyz(self):
    return np.column_stack((self.get_x(), self.get_y(), self.get_z()))


@xyz.setter
def xyz(self, xyz_values):
    xyz_array = _coerce_xyz_array(xyz_values, self.size())
    self.x[:] = xyz_array[:, 0]
    self.y[:] = xyz_array[:, 1]
    self.z[:] = xyz_array[:, 2]


@property
def chain_str(self):
    return self.get_chain_str()


@property
def name_str(self):
    return _char_field_str_list(self, "name")


@property
def resname_str(self):
    return _char_field_str_list(self, "resname")


@property
def elem_str(self):
    return _char_field_str_list(self, "elem")


@property
def alterloc_str(self):
    return _char_field_str_list(self, "alterloc")


@property
def insertres_str(self):
    return _char_field_str_list(self, "insertres")


Coor.resname = resname
Coor.resid = resid
Coor.chain = chain
Coor.name = name
Coor.num = num
Coor.x = x
Coor.y = y
Coor.z = z
Coor.beta = beta
Coor.occ = occ
Coor.xyz = xyz
Coor.chain_str = chain_str


@property
def has_contact(self):
    if len(self.get_has_contact()) == 0 and self.size() > 0:
        self.set_has_contact([False] * self.size())
    return _FieldProxy(self, 'get_has_contact', 'set_has_contact_at')


@has_contact.setter
def has_contact(self, values):
    self.set_has_contact(values)


Coor.has_contact = has_contact
Coor.name_str = name_str
Coor.resname_str = resname_str
Coor.elem_str = elem_str
Coor.alterloc_str = alterloc_str
Coor.insertres_str = insertres_str
Coor.uniq_resid = uniq_resid
