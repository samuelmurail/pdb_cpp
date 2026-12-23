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


class _FieldProxy:
    """Proxy for a per-atom field that supports indexed get/set.

    Holds a reference to the original C++ object (Coor or Model) and
    calls the named getter/setter methods directly, so writes always
    propagate back into the underlying data.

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

    def _get_array(self):
        raw = self._raw()
        if len(raw) and isinstance(raw[0], (list, tuple)):
            # Fixed-size char arrays (name, resname, chain, ...) -> strings.
            return np.array(["".join(v).split("\x00", 1)[0] for v in raw])
        return np.asarray(raw)

    def _normalize_indices(self, index, size):
        if isinstance(index, slice):
            return list(range(size))[index]

        if np.isscalar(index):
            indices = [int(index)]
        else:
            idx_arr = np.asarray(index)
            if idx_arr.dtype == bool:
                if idx_arr.size != size:
                    raise IndexError("Boolean index must match field length")
                return np.flatnonzero(idx_arr).tolist()
            indices = [int(i) for i in idx_arr.ravel().tolist()]

        normalized = []
        for i in indices:
            j = i + size if i < 0 else i
            if not 0 <= j < size:
                raise IndexError(f"Index {i} out of range for field of length {size}")
            normalized.append(j)
        return normalized

    def __getitem__(self, index):
        raw = self._raw()
        if isinstance(raw, (list, tuple)):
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
        return np.asarray(raw)[index]

    def __setitem__(self, index, value):
        setter = getattr(self._target, self._setter)
        indices = self._normalize_indices(index, len(self._raw()))
        if isinstance(value, str) or (np.isscalar(value) and not isinstance(value, (list, tuple))):
            for i in indices:
                setter(i, value)
        else:
            values = list(value)
            if len(values) != len(indices):
                raise ValueError("Value length must match indexed selection length")
            for i, v in zip(indices, values):
                setter(i, v)

    def __len__(self):
        return len(self._raw())

    def __iter__(self):
        return iter(self._raw())

    def __repr__(self):
        return repr(list(self._raw()))

    def __eq__(self, other):
        left = list(self._raw())
        if isinstance(other, _FieldProxy):
            return left == list(other._raw())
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


def _char_array_to_str_list(array_like):
    """Convert a list of fixed-size char arrays to strings.

    Parameters
    ----------
    array_like : iterable
        Iterable of fixed-size character arrays.

    Returns
    -------
    list[str]
        List of decoded strings with padding removed.
    """
    out = []
    for item in array_like:
        value = ""
        for ch in item:
            if ch != "\x00" and ch != " ":
                value += ch
        out.append(value)
    return out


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
    return _char_array_to_str_list(self.get_name())


@property
def resname_str(self):
    return _char_array_to_str_list(self.get_resname())


@property
def elem_str(self):
    return _char_array_to_str_list(self.get_elem())


@property
def alterloc_str(self):
    return _char_array_to_str_list(self.get_alterloc())


@property
def insertres_str(self):
    return _char_array_to_str_list(self.get_insertres())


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
    if not self.get_has_contact() and self.size() > 0:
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
    return _char_array_to_str_list(self.get_name())


@property
def resname_str(self):
    return _char_array_to_str_list(self.get_resname())


@property
def elem_str(self):
    return _char_array_to_str_list(self.get_elem())


@property
def alterloc_str(self):
    return _char_array_to_str_list(self.get_alterloc())


@property
def insertres_str(self):
    return _char_array_to_str_list(self.get_insertres())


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
    if not self.get_has_contact() and self.size() > 0:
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
