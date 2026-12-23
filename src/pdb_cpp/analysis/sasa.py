#!/usr/bin/env python3
# coding: utf-8

"""SASA and interface-SASA helpers."""

from __future__ import annotations

import math
from functools import lru_cache

import numpy as np

from ..core import Coor as CoreCoor, compute_sasa as core_compute_sasa

__all__ = ["sasa", "buried_surface_area", "shape_complementarity"]


_VDW_RADII = {
	"H": 1.10,
	"D": 1.10,
	"HE": 1.40,
	"C": 1.70,
	"N": 1.55,
	"O": 1.52,
	"F": 1.47,
	"NE": 1.54,
	"P": 1.80,
	"S": 1.80,
	"CL": 1.75,
	"AR": 1.88,
	"SE": 1.90,
	"BR": 1.85,
	"KR": 2.02,
	"I": 1.98,
	"MG": 1.73,
	"NA": 2.27,
	"K": 2.75,
	"CA": 2.31,
	"MN": 1.73,
	"FE": 1.72,
	"CU": 1.40,
	"ZN": 1.39,
}

_NEIGHBOR_OFFSETS = (
	(-1, -1, -1), (-1, -1, 0), (-1, -1, 1),
	(-1, 0, -1), (-1, 0, 0), (-1, 0, 1),
	(-1, 1, -1), (-1, 1, 0), (-1, 1, 1),
	(0, -1, -1), (0, -1, 0), (0, -1, 1),
	(0, 0, -1), (0, 0, 0), (0, 0, 1),
	(0, 1, -1), (0, 1, 0), (0, 1, 1),
	(1, -1, -1), (1, -1, 0), (1, -1, 1),
	(1, 0, -1), (1, 0, 0), (1, 0, 1),
	(1, 1, -1), (1, 1, 0), (1, 1, 1),
)


def _coor_from_model(model):
	coor = CoreCoor()
	coor.add_Model(model)
	return coor


def _residue_key(entry):
	return (
		entry["chain"],
		entry["resid"],
		entry["insertres"],
		entry["uniq_resid"],
		entry["resname"],
	)


def _infer_element_from_name(atom_name, resname=""):
	"""Guess the element from the atom name (element column empty).

	"CA" is an alpha carbon unless the residue itself is a calcium ion.
	"""
	letters = [char.upper() for char in atom_name if char.isalpha()]
	if not letters:
		return "C"
	if len(letters) >= 2:
		pair = "".join(letters[:2])
		if pair in {"CL", "BR", "SE", "NA", "MG", "ZN", "FE", "MN", "CU"}:
			return pair
		if pair == "CA" and resname.strip().upper() == "CA":
			return pair
	return letters[0]


def _atom_element_symbol(elem, atom_name, resname=""):
	symbol = elem.upper() if elem else _infer_element_from_name(atom_name, resname)
	return symbol


def _is_hydrogen_like(element):
	return element in {"H", "D", "T"}


def _lookup_vdw_radius(element):
	return _VDW_RADII.get(element, 1.70)


@lru_cache(maxsize=None)
def _generate_sphere_points(n_points):
	points = np.empty((n_points, 3), dtype=float)
	golden_angle = math.pi * (3.0 - math.sqrt(5.0))
	for point_index in range(n_points):
		y_coord = 1.0 - (2.0 * (point_index + 0.5) / n_points)
		radius = math.sqrt(max(0.0, 1.0 - y_coord * y_coord))
		theta = golden_angle * point_index
		points[point_index, 0] = math.cos(theta) * radius
		points[point_index, 1] = y_coord
		points[point_index, 2] = math.sin(theta) * radius
	return points


def _surface_dot_count(radius, dots_per_sq_angstrom):
	area = 4.0 * math.pi * radius * radius
	return max(32, int(round(area * dots_per_sq_angstrom)))


def _make_cell_key(x_coord, y_coord, z_coord, cell_size):
	return (
		int(math.floor(x_coord / cell_size)),
		int(math.floor(y_coord / cell_size)),
		int(math.floor(z_coord / cell_size)),
	)


def _included_atom_coords_and_radii(model, probe_radius, include_hydrogen):
	coords = np.asarray(model.xyz, dtype=float)
	if coords.size == 0:
		return np.empty((0, 3), dtype=float), np.empty((0,), dtype=float)

	included_mask = []
	expanded_radii = []
	for elem, atom_name, resname in zip(model.elem_str, model.name_str, model.resname_str):
		element = _atom_element_symbol(elem, atom_name, resname)
		include_atom = include_hydrogen or not _is_hydrogen_like(element)
		included_mask.append(include_atom)
		expanded_radii.append(_lookup_vdw_radius(element) + probe_radius)

	included_mask = np.asarray(included_mask, dtype=bool)
	if not np.any(included_mask):
		return np.empty((0, 3), dtype=float), np.empty((0,), dtype=float)

	return coords[included_mask], np.asarray(expanded_radii, dtype=float)[included_mask]


def _model_surface_points(model, probe_radius, dots_per_sq_angstrom, include_hydrogen):
	coords, expanded_radii = _included_atom_coords_and_radii(
		model,
		probe_radius,
		include_hydrogen,
	)
	if len(coords) == 0:
		return (
			np.empty((0, 3), dtype=float),
			np.empty((0, 3), dtype=float),
			np.empty((0,), dtype=float),
		)

	max_expanded_radius = float(np.max(expanded_radii))
	cell_size = 2.0 * max_expanded_radius

	atom_cells = {}
	for atom_index, coord in enumerate(coords):
		cell_key = _make_cell_key(coord[0], coord[1], coord[2], cell_size)
		atom_cells.setdefault(cell_key, []).append(atom_index)

	surface_points = []
	normals = []
	weights = []

	for atom_index, coord in enumerate(coords):
		radius = float(expanded_radii[atom_index])
		base_cell = _make_cell_key(coord[0], coord[1], coord[2], cell_size)
		candidate_blockers = []
		for dx in (-1, 0, 1):
			for dy in (-1, 0, 1):
				for dz in (-1, 0, 1):
					neighbor_key = (base_cell[0] + dx, base_cell[1] + dy, base_cell[2] + dz)
					for blocker_index in atom_cells.get(neighbor_key, []):
						if blocker_index == atom_index:
							continue
						blocker_radius = float(expanded_radii[blocker_index])
						delta = coord - coords[blocker_index]
						max_overlap = radius + blocker_radius
						if float(np.dot(delta, delta)) < max_overlap * max_overlap:
							candidate_blockers.append(blocker_index)

		point_count = _surface_dot_count(radius, dots_per_sq_angstrom)
		unit_points = _generate_sphere_points(point_count)
		points = coord + (radius * unit_points)

		if candidate_blockers:
			blocked = np.zeros(point_count, dtype=bool)
			for blocker_index in candidate_blockers:
				blocker_delta = points - coords[blocker_index]
				blocked |= np.sum(blocker_delta * blocker_delta, axis=1) < (
					expanded_radii[blocker_index] ** 2
				)
			accessible_mask = ~blocked
		else:
			accessible_mask = np.ones(point_count, dtype=bool)

		if not np.any(accessible_mask):
			continue

		area_per_point = (4.0 * math.pi * radius * radius) / float(point_count)
		surface_points.append(points[accessible_mask])
		normals.append(unit_points[accessible_mask])
		weights.append(np.full(int(np.count_nonzero(accessible_mask)), area_per_point, dtype=float))

	if not surface_points:
		return (
			np.empty((0, 3), dtype=float),
			np.empty((0, 3), dtype=float),
			np.empty((0,), dtype=float),
		)

	return (
		np.concatenate(surface_points, axis=0),
		np.concatenate(normals, axis=0),
		np.concatenate(weights, axis=0),
	)


def _surface_interface_mask(points, blocker_coords, blocker_radii):
	if len(points) == 0 or len(blocker_coords) == 0:
		return np.zeros(len(points), dtype=bool)

	max_blocker_radius = float(np.max(blocker_radii))
	blocker_cells = _build_point_hash(blocker_coords, max_blocker_radius)
	point_cells = _build_point_hash(points, max_blocker_radius)
	blocker_radii_sq = blocker_radii * blocker_radii
	interface_mask = np.zeros(len(points), dtype=bool)

	for cell_key, point_indices in point_cells.items():
		candidate_indices = []
		for dx, dy, dz in _NEIGHBOR_OFFSETS:
			candidate_indices.extend(
				blocker_cells.get((cell_key[0] + dx, cell_key[1] + dy, cell_key[2] + dz), ())
			)
		if not candidate_indices:
			continue

		point_indices = np.asarray(point_indices, dtype=int)
		candidate_indices = np.asarray(candidate_indices, dtype=int)
		candidate_points = blocker_coords[candidate_indices]
		candidate_radii_sq = blocker_radii_sq[candidate_indices]

		chunk_size = 256
		for start in range(0, len(point_indices), chunk_size):
			chunk_indices = point_indices[start : start + chunk_size]
			chunk_points = points[chunk_indices]
			deltas = chunk_points[:, None, :] - candidate_points[None, :, :]
			distance_sq = np.einsum("ijk,ijk->ij", deltas, deltas, optimize=True)
			interface_mask[chunk_indices] = np.any(distance_sq < candidate_radii_sq[None, :], axis=1)

	return interface_mask


def _build_point_hash(points, cell_size):
	point_cells = {}
	for point_index, point in enumerate(points):
		cell_key = _make_cell_key(point[0], point[1], point[2], cell_size)
		point_cells.setdefault(cell_key, []).append(point_index)
	return point_cells


def _nearest_surface_scores(
	source_points,
	source_normals,
	source_weights,
	target_points,
	target_normals,
	search_radius,
):
	if len(source_points) == 0 or len(target_points) == 0:
		return np.empty((0,), dtype=float), np.empty((0,), dtype=float), np.empty((0,), dtype=float)

	search_radius_sq = search_radius * search_radius
	target_cells = _build_point_hash(target_points, search_radius)
	source_cells = _build_point_hash(source_points, search_radius)
	score_chunks = []
	weight_chunks = []
	distance_chunks = []

	for cell_key, source_indices in source_cells.items():
		candidate_indices = []
		for dx, dy, dz in _NEIGHBOR_OFFSETS:
			candidate_indices.extend(
				target_cells.get((cell_key[0] + dx, cell_key[1] + dy, cell_key[2] + dz), ())
			)
		if not candidate_indices:
			continue

		source_indices = np.asarray(source_indices, dtype=int)
		candidate_indices = np.asarray(candidate_indices, dtype=int)
		candidate_points = target_points[candidate_indices]
		candidate_normals = target_normals[candidate_indices]

		chunk_size = 256
		for start in range(0, len(source_indices), chunk_size):
			chunk_indices = source_indices[start : start + chunk_size]
			chunk_points = source_points[chunk_indices]
			deltas = chunk_points[:, None, :] - candidate_points[None, :, :]
			distance_sq = np.einsum("ijk,ijk->ij", deltas, deltas, optimize=True)
			nearest_offsets = np.argmin(distance_sq, axis=1)
			nearest_distance_sq = distance_sq[np.arange(len(chunk_indices)), nearest_offsets]
			keep_mask = nearest_distance_sq <= search_radius_sq
			if not np.any(keep_mask):
				continue

			kept_indices = chunk_indices[keep_mask]
			kept_offsets = nearest_offsets[keep_mask]
			kept_scores = np.sum(
				source_normals[kept_indices] * (-candidate_normals[kept_offsets]),
				axis=1,
			)
			score_chunks.append(np.clip(kept_scores, -1.0, 1.0))
			weight_chunks.append(source_weights[kept_indices])
			distance_chunks.append(np.sqrt(nearest_distance_sq[keep_mask]))

	if not score_chunks:
		return np.empty((0,), dtype=float), np.empty((0,), dtype=float), np.empty((0,), dtype=float)

	return (
		np.concatenate(score_chunks),
		np.concatenate(weight_chunks),
		np.concatenate(distance_chunks),
	)


def _weighted_mean(values, weights):
	return float(np.sum(values * weights) / np.sum(weights))


def _weighted_median(values, weights):
	order = np.argsort(values)
	sorted_values = values[order]
	sorted_weights = weights[order]
	cumulative = np.cumsum(sorted_weights)
	half_total = 0.5 * float(np.sum(sorted_weights))
	return float(sorted_values[int(np.searchsorted(cumulative, half_total, side="left"))])


def _weighted_trimmed_mean(values, weights, trim_fraction):
	if trim_fraction <= 0.0:
		return _weighted_mean(values, weights)

	order = np.argsort(values)
	sorted_values = values[order]
	sorted_weights = weights[order]
	total_weight = float(np.sum(sorted_weights))
	lower_bound = trim_fraction * total_weight
	upper_bound = (1.0 - trim_fraction) * total_weight

	kept_sum = 0.0
	kept_weight = 0.0
	running_weight = 0.0
	for value, weight in zip(sorted_values, sorted_weights):
		next_weight = running_weight + float(weight)
		keep_start = max(running_weight, lower_bound)
		keep_end = min(next_weight, upper_bound)
		if keep_end > keep_start:
			segment_weight = keep_end - keep_start
			kept_sum += float(value) * segment_weight
			kept_weight += segment_weight
		running_weight = next_weight

	if kept_weight == 0.0:
		return _weighted_mean(values, weights)
	return kept_sum / kept_weight


def _aggregate_surface_scores(values, weights, reducer, trim_fraction):
	if len(values) == 0:
		return float("nan")
	if reducer == "median":
		return _weighted_median(values, weights)
	if reducer == "trimmed_mean":
		return _weighted_trimmed_mean(values, weights, trim_fraction)
	raise ValueError("reducer must be 'trimmed_mean' or 'median'")


def _polar_atom_mask(model):
	polar_elements = {"N", "O", "S", "P", "SE"}
	elements = []
	for elem, atom_name, resname in zip(model.elem_str, model.name_str, model.resname_str):
		symbol = elem.upper() if elem else _infer_element_from_name(atom_name, resname)
		elements.append(symbol)
	return np.asarray([element in polar_elements for element in elements], dtype=bool)


def _group_atom_areas_by_residue(model, atom_areas):
	polar_mask = _polar_atom_mask(model)
	# Fetch each column once: every property access converts the whole
	# column, so indexing them per atom would be quadratic.
	chains = list(model.chain_str)
	resids = list(model.resid)
	insertres = list(model.insertres_str)
	uniq_resids = list(model.uniq_resid)
	resnames = list(model.resname_str)

	residue_lookup = {}
	residue_areas = []

	for atom_index, atom_area in enumerate(atom_areas):
		key = (
			chains[atom_index],
			resids[atom_index],
			insertres[atom_index],
			uniq_resids[atom_index],
			resnames[atom_index],
		)
		entry_index = residue_lookup.get(key)
		if entry_index is None:
			entry_index = residue_lookup[key] = len(residue_areas)
			residue_areas.append(
				{
					"chain": chains[atom_index],
					"resid": resids[atom_index],
					"insertres": insertres[atom_index],
					"uniq_resid": uniq_resids[atom_index],
					"resname": resnames[atom_index],
					"area": 0.0,
					"polar_area": 0.0,
					"apolar_area": 0.0,
				}
			)
		entry = residue_areas[entry_index]
		area = float(atom_area)
		entry["area"] += area
		if polar_mask[atom_index]:
			entry["polar_area"] += area
		else:
			entry["apolar_area"] += area

	return residue_areas


def _compute_native_result(model, probe_radius, n_points, include_hydrogen, by_atom, by_residue):
	result = core_compute_sasa(
		model,
		probe_radius=probe_radius,
		n_points=n_points,
		include_hydrogen=include_hydrogen,
		by_atom=True,
	)

	atom_areas = np.asarray(result["atom_areas"], dtype=float)
	polar_mask = _polar_atom_mask(model)
	result["polar"] = float(np.sum(atom_areas[polar_mask]))
	result["apolar"] = float(np.sum(atom_areas[~polar_mask]))

	if by_residue:
		result["residue_areas"] = _group_atom_areas_by_residue(model, atom_areas)

	if not by_atom and "atom_areas" in result:
		del result["atom_areas"]

	return result


def _build_residue_burial(isolated_entries, complex_lookup, partner):
	residue_burial = []
	for entry in isolated_entries:
		complex_entry = complex_lookup.get(
			_residue_key(entry),
			{"area": 0.0, "polar_area": 0.0, "apolar_area": 0.0},
		)
		complex_area = float(complex_entry["area"])
		complex_polar_area = float(complex_entry["polar_area"])
		complex_apolar_area = float(complex_entry["apolar_area"])
		isolated_area = float(entry["area"])
		isolated_polar_area = float(entry["polar_area"])
		isolated_apolar_area = float(entry["apolar_area"])
		residue_burial.append(
			{
				"partner": partner,
				"chain": entry["chain"],
				"resid": entry["resid"],
				"insertres": entry["insertres"],
				"uniq_resid": entry["uniq_resid"],
				"resname": entry["resname"],
				"isolated_area": isolated_area,
				"complex_area": complex_area,
				"buried_area": isolated_area - complex_area,
				"isolated_polar_area": isolated_polar_area,
				"complex_polar_area": complex_polar_area,
				"buried_polar_area": isolated_polar_area - complex_polar_area,
				"isolated_apolar_area": isolated_apolar_area,
				"complex_apolar_area": complex_apolar_area,
				"buried_apolar_area": isolated_apolar_area - complex_apolar_area,
			}
		)
	return residue_burial


def sasa(
	coor,
	selection=None,
	probe_radius=1.4,
	n_points=960,
	include_hydrogen=False,
	by_atom=False,
	by_residue=False,
):
	"""Compute solvent-accessible surface area (SASA) for each model in a Coor object.

	Parameters
	----------
	coor : Coor
		Coordinate container holding one or more frames/models. SASA is computed
		independently for each model in the object.
	selection : str or None, optional
		Atom selection expression to restrict the atoms included in the SASA
		calculation for each frame. If ``None``, the entire model is used.
	probe_radius : float, optional
		Radius of the solvent probe in Angstroms. Larger probe radii produce a
		more compact accessible surface.
	n_points : int, optional
		Number of points sampled on each atom's spherical surface when estimating
		SASA. A higher value yields a more accurate approximation at the cost of
		more computation.
	include_hydrogen : bool, optional
		If ``False`` (default), hydrogen atoms are excluded from the SASA
		calculation. If ``True``, hydrogens are included in the surface estimate.
	by_atom : bool, optional
		If ``True``, retain per-atom SASA values in the result dictionary under
		``atom_areas``. If ``False`` (default), those atom-level entries are
		removed from the final output.
	by_residue : bool, optional
		If ``True``, include residue-level area summaries in the result under
		``residue_areas``. The summary includes the chained residue identifiers,
		total area, polar area, and apolar area for each residue.

	Returns
	-------
	list of dict
		A list with one dictionary per frame/model. Each dictionary contains the
		computed SASA metrics produced by the native backend, including at least
		``total``, ``polar``, and ``apolar`` values. When ``by_atom`` is enabled,
		the dictionary also contains ``atom_areas``; when ``by_residue`` is
		enabled, it contains ``residue_areas``.

	Raises
	------
	ValueError
		Raised if the selected atom set is empty for a given frame.

	Notes
	-----
	This wrapper computes SASA for every model in ``coor`` and returns a list of
	results rather than a single aggregated result, matching the per-frame API used
	throughout the package. The function adds polar/apolar summaries derived from
	the atom area output so that total accessible area can be interpreted in terms
	of solvent exposure of polar and apolar atoms.
	"""
	results = []
	for frame_index in range(coor.model_num):
		if selection is None:
			subset_model = coor.models[frame_index]
			subset_coor = _coor_from_model(subset_model)
		else:
			subset_coor = coor.select_atoms(selection, frame=frame_index)
			subset_model = subset_coor.models[frame_index]

		if subset_model.len == 0:
			raise ValueError("No atoms selected for SASA calculation")

		result = _compute_native_result(
			subset_model,
			probe_radius,
			n_points,
			include_hydrogen,
			by_atom,
			by_residue,
		)
		results.append(result)

	return results


def buried_surface_area(
	coor,
	receptor_sel,
	ligand_sel,
	probe_radius=1.4,
	n_points=960,
	include_hydrogen=False,
	by_residue=False,
):
	"""Compute buried interface surface for each model in a Coor object."""
	results = []
	for frame_index in range(coor.model_num):
		receptor_indices = set(coor.get_index_select(receptor_sel, frame=frame_index))
		ligand_indices = set(coor.get_index_select(ligand_sel, frame=frame_index))

		if not receptor_indices:
			raise ValueError("Receptor selection is empty")
		if not ligand_indices:
			raise ValueError("Ligand selection is empty")
		if receptor_indices & ligand_indices:
			raise ValueError("Receptor and ligand selections must not overlap")

		receptor_coor = coor.select_atoms(receptor_sel, frame=frame_index)
		ligand_coor = coor.select_atoms(ligand_sel, frame=frame_index)
		complex_coor = coor.select_atoms(
			f"({receptor_sel}) or ({ligand_sel})",
			frame=frame_index,
		)

		receptor_result = _compute_native_result(
			receptor_coor.models[frame_index],
			probe_radius,
			n_points,
			include_hydrogen,
			False,
			by_residue,
		)
		ligand_result = _compute_native_result(
			ligand_coor.models[frame_index],
			probe_radius,
			n_points,
			include_hydrogen,
			False,
			by_residue,
		)
		complex_result = _compute_native_result(
			complex_coor.models[frame_index],
			probe_radius,
			n_points,
			include_hydrogen,
			False,
			by_residue,
		)

		receptor_sasa = receptor_result["total"]
		receptor_polar_sasa = receptor_result["polar"]
		receptor_apolar_sasa = receptor_result["apolar"]
		ligand_sasa = ligand_result["total"]
		ligand_polar_sasa = ligand_result["polar"]
		ligand_apolar_sasa = ligand_result["apolar"]
		complex_sasa = complex_result["total"]
		complex_polar_sasa = complex_result["polar"]
		complex_apolar_sasa = complex_result["apolar"]
		buried_surface = receptor_sasa + ligand_sasa - complex_sasa
		buried_polar_surface = receptor_polar_sasa + ligand_polar_sasa - complex_polar_sasa
		buried_apolar_surface = receptor_apolar_sasa + ligand_apolar_sasa - complex_apolar_sasa

		result = {
			"receptor_sasa": receptor_sasa,
			"receptor_polar_sasa": receptor_polar_sasa,
			"receptor_apolar_sasa": receptor_apolar_sasa,
			"ligand_sasa": ligand_sasa,
			"ligand_polar_sasa": ligand_polar_sasa,
			"ligand_apolar_sasa": ligand_apolar_sasa,
			"complex_sasa": complex_sasa,
			"complex_polar_sasa": complex_polar_sasa,
			"complex_apolar_sasa": complex_apolar_sasa,
			"buried_surface": buried_surface,
			"buried_polar_surface": buried_polar_surface,
			"buried_apolar_surface": buried_apolar_surface,
			"interface_area": buried_surface / 2.0,
			"interface_polar_area": buried_polar_surface / 2.0,
			"interface_apolar_area": buried_apolar_surface / 2.0,
			"probe_radius": probe_radius,
			"n_points": n_points,
		}

		if by_residue:
			complex_lookup = {
				_residue_key(entry): {
					"area": float(entry["area"]),
					"polar_area": float(entry["polar_area"]),
					"apolar_area": float(entry["apolar_area"]),
				}
				for entry in complex_result["residue_areas"]
			}
			receptor_burial = _build_residue_burial(
				receptor_result["residue_areas"],
				complex_lookup,
				partner="receptor",
			)
			ligand_burial = _build_residue_burial(
				ligand_result["residue_areas"],
				complex_lookup,
				partner="ligand",
			)
			result["receptor_residue_sasa"] = receptor_result["residue_areas"]
			result["ligand_residue_sasa"] = ligand_result["residue_areas"]
			result["complex_residue_sasa"] = complex_result["residue_areas"]
			result["residue_buried_surface"] = receptor_burial + ligand_burial

		results.append(result)

	return results


def shape_complementarity(
	coor,
	receptor_sel,
	ligand_sel,
	probe_radius=1.4,
	dots_per_sq_angstrom=12.0,
	search_radius=1.5,
	include_hydrogen=False,
	reducer="trimmed_mean",
	trim_fraction=0.1,
):
	"""Estimate Lawrence-Colman style shape complementarity for an interface.

	Surface dots are generated independently for each partner using a rolling-probe
	surface with outward normals. Each interface dot is matched to its closest dot
	on the opposite partner within ``search_radius`` and scored with the normal
	complementarity term ``dot(n_a, -n_b)``.
	"""
	if probe_radius < 0.0:
		raise ValueError("Probe radius must be non-negative")
	if dots_per_sq_angstrom <= 0.0:
		raise ValueError("dots_per_sq_angstrom must be greater than zero")
	if search_radius <= 0.0:
		raise ValueError("search_radius must be greater than zero")
	if not 0.0 <= trim_fraction < 0.5:
		raise ValueError("trim_fraction must satisfy 0 <= trim_fraction < 0.5")

	results = []
	for frame_index in range(coor.model_num):
		receptor_indices = set(coor.get_index_select(receptor_sel, frame=frame_index))
		ligand_indices = set(coor.get_index_select(ligand_sel, frame=frame_index))

		if not receptor_indices:
			raise ValueError("Receptor selection is empty")
		if not ligand_indices:
			raise ValueError("Ligand selection is empty")
		if receptor_indices & ligand_indices:
			raise ValueError("Receptor and ligand selections must not overlap")

		receptor_model = coor.select_atoms(receptor_sel, frame=frame_index).models[frame_index]
		ligand_model = coor.select_atoms(ligand_sel, frame=frame_index).models[frame_index]
		receptor_atom_coords, receptor_atom_radii = _included_atom_coords_and_radii(
			receptor_model,
			probe_radius,
			include_hydrogen,
		)
		ligand_atom_coords, ligand_atom_radii = _included_atom_coords_and_radii(
			ligand_model,
			probe_radius,
			include_hydrogen,
		)

		receptor_points, receptor_normals, receptor_weights = _model_surface_points(
			receptor_model,
			probe_radius,
			dots_per_sq_angstrom,
			include_hydrogen,
		)
		ligand_points, ligand_normals, ligand_weights = _model_surface_points(
			ligand_model,
			probe_radius,
			dots_per_sq_angstrom,
			include_hydrogen,
		)
		receptor_interface_mask = _surface_interface_mask(
			receptor_points,
			ligand_atom_coords,
			ligand_atom_radii,
		)
		ligand_interface_mask = _surface_interface_mask(
			ligand_points,
			receptor_atom_coords,
			receptor_atom_radii,
		)

		receptor_points = receptor_points[receptor_interface_mask]
		receptor_normals = receptor_normals[receptor_interface_mask]
		receptor_weights = receptor_weights[receptor_interface_mask]
		ligand_points = ligand_points[ligand_interface_mask]
		ligand_normals = ligand_normals[ligand_interface_mask]
		ligand_weights = ligand_weights[ligand_interface_mask]

		receptor_scores, receptor_score_weights, receptor_distances = _nearest_surface_scores(
			receptor_points,
			receptor_normals,
			receptor_weights,
			ligand_points,
			ligand_normals,
			search_radius,
		)
		ligand_scores, ligand_score_weights, ligand_distances = _nearest_surface_scores(
			ligand_points,
			ligand_normals,
			ligand_weights,
			receptor_points,
			receptor_normals,
			search_radius,
		)

		if len(receptor_scores) == 0 and len(ligand_scores) == 0:
			raise ValueError("No opposing interface surface dots found within search_radius")

		combined_scores = np.concatenate(
			[array for array in (receptor_scores, ligand_scores) if len(array) > 0]
		)
		combined_weights = np.concatenate(
			[array for array in (receptor_score_weights, ligand_score_weights) if len(array) > 0]
		)

		result = {
			"shape_complementarity": _aggregate_surface_scores(
				combined_scores,
				combined_weights,
				reducer,
				trim_fraction,
			),
			"receptor_shape_complementarity": _aggregate_surface_scores(
				receptor_scores,
				receptor_score_weights,
				reducer,
				trim_fraction,
			),
			"ligand_shape_complementarity": _aggregate_surface_scores(
				ligand_scores,
				ligand_score_weights,
				reducer,
				trim_fraction,
			),
			"receptor_interface_dots": int(len(receptor_scores)),
			"ligand_interface_dots": int(len(ligand_scores)),
			"interface_dot_pairs": int(len(combined_scores)),
			"mean_interface_distance": float(
				np.mean(
					np.concatenate(
						[array for array in (receptor_distances, ligand_distances) if len(array) > 0]
					)
				)
			),
			"probe_radius": probe_radius,
			"dots_per_sq_angstrom": dots_per_sq_angstrom,
			"search_radius": search_radius,
			"reducer": reducer,
			"trim_fraction": trim_fraction,
		}
		results.append(result)

	return results