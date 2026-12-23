#!/usr/bin/env python3
# coding: utf-8

import math

import numpy as np
import pytest

from pdb_cpp import Coor, analysis, core
from pdb_cpp.analysis import sasa as analysis_sasa

from .datafiles import MMCIF_1Y0M, PDB_1RXZ, PDB_3EAM, PDB_SASA_DIMER, PDB_SASA_SINGLE
from .sasa_reference_values import BURIED_SURFACE_REFERENCES, SASA_REFERENCES


DIMER_REFERENCE_ABS = 1.0
REAL_STRUCTURE_REFERENCE_ABS = 20.0


def _assert_area_breakdown(actual, expected, abs_tol):
    assert actual["total"] == pytest.approx(expected["total"], abs=abs_tol)
    assert actual["polar"] == pytest.approx(expected["polar"], abs=abs_tol)
    assert actual["apolar"] == pytest.approx(expected["apolar"], abs=abs_tol)


def _assert_residue_areas_match(actual_entries, expected_entries, abs_tol):
    assert len(actual_entries) == len(expected_entries)
    for actual, expected in zip(actual_entries, expected_entries):
        assert actual["chain"] == expected["chain"]
        assert actual["resid"] == expected["resid"]
        assert actual["resname"] == expected["resname"]
        assert actual["area"] == pytest.approx(expected["area"], abs=abs_tol)
        assert actual["polar_area"] == pytest.approx(expected["polar_area"], abs=abs_tol)
        assert actual["apolar_area"] == pytest.approx(expected["apolar_area"], abs=abs_tol)


def _assert_buried_residue_areas_match(actual_entries, expected_entries, abs_tol):
    assert len(actual_entries) == len(expected_entries)
    for actual, expected in zip(actual_entries, expected_entries):
        assert actual["partner"] == expected["partner"]
        assert actual["chain"] == expected["chain"]
        assert actual["resid"] == expected["resid"]
        assert actual["resname"] == expected["resname"]
        assert actual["isolated_area"] == pytest.approx(expected["isolated_area"], abs=abs_tol)
        assert actual["complex_area"] == pytest.approx(expected["complex_area"], abs=abs_tol)
        assert actual["buried_area"] == pytest.approx(expected["buried_area"], abs=abs_tol)
        assert actual["isolated_polar_area"] == pytest.approx(
            expected["isolated_polar_area"], abs=abs_tol
        )
        assert actual["complex_polar_area"] == pytest.approx(expected["complex_polar_area"], abs=abs_tol)
        assert actual["buried_polar_area"] == pytest.approx(expected["buried_polar_area"], abs=abs_tol)
        assert actual["isolated_apolar_area"] == pytest.approx(
            expected["isolated_apolar_area"], abs=abs_tol
        )
        assert actual["complex_apolar_area"] == pytest.approx(
            expected["complex_apolar_area"], abs=abs_tol
        )
        assert actual["buried_apolar_area"] == pytest.approx(expected["buried_apolar_area"], abs=abs_tol)


def test_single_atom_sasa_matches_analytic_area():
    coor = Coor(PDB_SASA_SINGLE)

    results = analysis_sasa.sasa(coor, n_points=960, by_atom=True)
    result = results[0]

    expected = 4.0 * math.pi * (1.7 + 1.4) ** 2
    assert len(results) == 1
    assert result["total"] == pytest.approx(expected, abs=1e-5)
    assert result["polar"] == pytest.approx(0.0, abs=1e-8)
    assert result["apolar"] == pytest.approx(expected, abs=1e-5)
    assert np.sum(result["atom_areas"]) == pytest.approx(result["total"], abs=1e-6)


def test_dimer_buried_surface_is_positive():
    coor = Coor(PDB_SASA_DIMER)
    expected = BURIED_SURFACE_REFERENCES["sasa_dimer_A_B"]

    metrics = analysis_sasa.buried_surface_area(coor, "chain A", "chain B", n_points=960)[0]

    assert metrics["receptor_sasa"] == pytest.approx(expected["receptor_sasa"], abs=DIMER_REFERENCE_ABS)
    assert metrics["receptor_polar_sasa"] == pytest.approx(
        expected["receptor_polar_sasa"], abs=DIMER_REFERENCE_ABS
    )
    assert metrics["receptor_apolar_sasa"] == pytest.approx(
        expected["receptor_apolar_sasa"], abs=DIMER_REFERENCE_ABS
    )
    assert metrics["ligand_sasa"] == pytest.approx(expected["ligand_sasa"], abs=DIMER_REFERENCE_ABS)
    assert metrics["ligand_polar_sasa"] == pytest.approx(
        expected["ligand_polar_sasa"], abs=DIMER_REFERENCE_ABS
    )
    assert metrics["ligand_apolar_sasa"] == pytest.approx(
        expected["ligand_apolar_sasa"], abs=DIMER_REFERENCE_ABS
    )
    assert metrics["complex_sasa"] == pytest.approx(expected["complex_sasa"], abs=DIMER_REFERENCE_ABS)
    assert metrics["complex_polar_sasa"] == pytest.approx(
        expected["complex_polar_sasa"], abs=DIMER_REFERENCE_ABS
    )
    assert metrics["complex_apolar_sasa"] == pytest.approx(
        expected["complex_apolar_sasa"], abs=DIMER_REFERENCE_ABS
    )
    assert metrics["buried_surface"] == pytest.approx(expected["buried_surface"], abs=DIMER_REFERENCE_ABS)
    assert metrics["buried_polar_surface"] == pytest.approx(
        expected["buried_polar_surface"], abs=DIMER_REFERENCE_ABS
    )
    assert metrics["buried_apolar_surface"] == pytest.approx(
        expected["buried_apolar_surface"], abs=DIMER_REFERENCE_ABS
    )
    assert metrics["interface_area"] == pytest.approx(expected["interface_area"], abs=DIMER_REFERENCE_ABS)
    assert metrics["interface_polar_area"] == pytest.approx(
        expected["interface_polar_area"], abs=DIMER_REFERENCE_ABS
    )
    assert metrics["interface_apolar_area"] == pytest.approx(
        expected["interface_apolar_area"], abs=DIMER_REFERENCE_ABS
    )


def test_atom_areas_sum_to_total_on_real_structure():
    coor = Coor(PDB_SASA_DIMER)
    expected = SASA_REFERENCES["sasa_dimer"]

    results = analysis_sasa.sasa(coor, n_points=480, by_atom=True)
    result = results[0]

    _assert_area_breakdown(result, expected, DIMER_REFERENCE_ABS)
    assert result["atom_areas"].shape == (coor.models[0].len,)
    assert np.sum(result["atom_areas"]) == pytest.approx(result["total"], abs=1e-5)


def test_model_sasa_can_return_residue_breakdown():
    coor = Coor(PDB_SASA_DIMER)
    expected = SASA_REFERENCES["sasa_dimer"]

    results = analysis_sasa.sasa(coor, n_points=480, by_residue=True)
    result = results[0]

    assert "atom_areas" not in result
    _assert_area_breakdown(result, expected, DIMER_REFERENCE_ABS)
    _assert_residue_areas_match(result["residue_areas"], expected["residue_areas"], DIMER_REFERENCE_ABS)


def test_buried_surface_can_return_residue_decomposition():
    coor = Coor(PDB_SASA_DIMER)
    expected = BURIED_SURFACE_REFERENCES["sasa_dimer_A_B"]

    metrics = analysis_sasa.buried_surface_area(
        coor, "chain A", "chain B", n_points=480, by_residue=True
    )[0]

    _assert_residue_areas_match(
        metrics["receptor_residue_sasa"], expected["receptor_residue_sasa"], DIMER_REFERENCE_ABS
    )
    _assert_residue_areas_match(
        metrics["ligand_residue_sasa"], expected["ligand_residue_sasa"], DIMER_REFERENCE_ABS
    )
    _assert_residue_areas_match(
        metrics["complex_residue_sasa"], expected["complex_residue_sasa"], DIMER_REFERENCE_ABS
    )
    _assert_buried_residue_areas_match(
        metrics["residue_buried_surface"], expected["residue_buried_surface"], DIMER_REFERENCE_ABS
    )


def test_sasa_selection_returns_one_result_per_model():
    coor = Coor(PDB_SASA_DIMER)
    expected = SASA_REFERENCES["sasa_dimer_chain_A"]

    results = analysis_sasa.sasa(coor, selection="chain A", n_points=480, by_residue=True)

    assert len(results) == coor.model_num
    _assert_area_breakdown(results[0], expected, DIMER_REFERENCE_ABS)
    _assert_residue_areas_match(results[0]["residue_areas"], expected["residue_areas"], DIMER_REFERENCE_ABS)


def test_real_structure_sasa_reports_nonzero_polar_and_apolar_components():
    coor = Coor(MMCIF_1Y0M)
    expected = SASA_REFERENCES["1y0m"]

    result = analysis_sasa.sasa(coor, n_points=480)[0]

    _assert_area_breakdown(result, expected, REAL_STRUCTURE_REFERENCE_ABS)


def test_analysis_namespace_sasa_is_still_callable():
    coor = Coor(PDB_SASA_SINGLE)

    result = analysis.sasa(coor)[0]

    assert result["total"] == pytest.approx(result["polar"] + result["apolar"], abs=1e-5)
    assert result["apolar"] > 0.0


def test_analysis_sasa_module_imports_work():
    coor = Coor(PDB_SASA_SINGLE)

    result = analysis_sasa.sasa(coor)[0]

    assert result["total"] == pytest.approx(result["polar"] + result["apolar"], abs=1e-5)


def test_shape_complementarity_simple_dimer_is_positive_and_symmetric():
    coor = Coor(PDB_SASA_DIMER)

    forward = analysis_sasa.shape_complementarity(
        coor,
        "chain A",
        "chain B",
        dots_per_sq_angstrom=6.0,
        search_radius=1.0,
    )[0]
    reverse = analysis_sasa.shape_complementarity(
        coor,
        "chain B",
        "chain A",
        dots_per_sq_angstrom=6.0,
        search_radius=1.0,
    )[0]

    assert -1.0 <= forward["shape_complementarity"] <= 1.0
    assert forward["shape_complementarity"] == pytest.approx(
        reverse["shape_complementarity"],
        abs=1e-6,
    )
    assert forward["interface_dot_pairs"] > 0
    assert 0.0 <= forward["mean_interface_distance"] <= 1.0


def test_shape_complementarity_flat_analysis_alias_matches_module():
    coor = Coor(PDB_SASA_DIMER)

    flat_result = analysis.shape_complementarity(
        coor,
        "chain A",
        "chain B",
        dots_per_sq_angstrom=6.0,
        search_radius=1.0,
    )[0]
    module_result = analysis_sasa.shape_complementarity(
        coor,
        "chain A",
        "chain B",
        dots_per_sq_angstrom=6.0,
        search_radius=1.0,
    )[0]

    assert flat_result["shape_complementarity"] == pytest.approx(
        module_result["shape_complementarity"],
        abs=1e-6,
    )


def test_shape_complementarity_raises_without_interface_pairs():
    coor = Coor(PDB_SASA_DIMER)

    with pytest.raises(ValueError, match="No opposing interface surface dots"):
        analysis_sasa.shape_complementarity(
            coor,
            "chain A",
            "chain B",
            dots_per_sq_angstrom=6.0,
            search_radius=0.01,
        )

def _single_frame(coor, frame):
    single = Coor()
    single.add_Model(coor.get_Models(frame))
    return single


def test_selection_based_surfaces_use_each_model_coordinates():
    """With a selection, every model must be computed on its own coordinates."""
    from .datafiles import PDB_2RRI

    full = Coor(PDB_2RRI)
    coor = Coor()
    for frame in range(3):
        coor.add_Model(full.get_Models(frame))

    rec, lig = "resid < 20", "resid >= 20"
    multi_sasa = analysis_sasa.sasa(coor, selection="protein")
    multi_bsa = analysis_sasa.buried_surface_area(coor, rec, lig)
    multi_sc = analysis_sasa.shape_complementarity(coor, rec, lig)

    totals = []
    for frame in range(3):
        single = _single_frame(coor, frame)
        ref_sasa = analysis_sasa.sasa(single, selection="protein")[0]["total"]
        ref_bsa = analysis_sasa.buried_surface_area(single, rec, lig)[0]
        ref_sc = analysis_sasa.shape_complementarity(single, rec, lig)[0]
        assert multi_sasa[frame]["total"] == pytest.approx(ref_sasa)
        assert multi_bsa[frame]["buried_surface"] == pytest.approx(ref_bsa["buried_surface"])
        assert multi_sc[frame]["shape_complementarity"] == pytest.approx(
            ref_sc["shape_complementarity"]
        )
        totals.append(ref_sasa)

    # The NMR models differ, so the per-model values must differ too.
    assert len(set(round(t, 3) for t in totals)) == 3


def test_alpha_carbon_is_not_calcium_without_element_column(tmp_path):
    """Without an element column, CA atoms must get a carbon radius."""
    from .datafiles import PDB_1Y0M

    lines = []
    for line in open(PDB_1Y0M):
        if line.startswith(("ATOM", "HETATM")):
            line = line[:76].rstrip("\n") + "\n"
        lines.append(line)
    path = tmp_path / "no_element.pdb"
    path.write_text("".join(lines))

    with_elem = analysis_sasa.sasa(Coor(PDB_1Y0M))[0]["total"]
    without_elem = analysis_sasa.sasa(Coor(str(path)))[0]["total"]
    assert without_elem == pytest.approx(with_elem, rel=1e-6)

    assert analysis_sasa._infer_element_from_name("CA", "ALA") == "C"
    assert analysis_sasa._infer_element_from_name("CA", "CA") == "CA"


# Values produced by the original pure-NumPy shape-complementarity code,
# before the surface-dot steps moved to C++.
SHAPE_COMPLEMENTARITY_REFERENCES = {
    PDB_1RXZ: {
        "shape_complementarity": 0.263907357126949,
        "receptor_shape_complementarity": 0.2412510250745429,
        "ligand_shape_complementarity": 0.2837518871396725,
        "receptor_interface_dots": 3228,
        "ligand_interface_dots": 3681,
        "mean_interface_distance": 0.84450033477118,
    },
    PDB_SASA_DIMER: {
        "shape_complementarity": -0.301442674717242,
        "receptor_shape_complementarity": -0.3019680452176811,
        "ligand_shape_complementarity": -0.3008644683927403,
        "receptor_interface_dots": 251,
        "ligand_interface_dots": 253,
        "mean_interface_distance": 0.7583659436983695,
    },
}


@pytest.mark.parametrize("path", sorted(SHAPE_COMPLEMENTARITY_REFERENCES))
def test_shape_complementarity_matches_reference(path):
    expected = SHAPE_COMPLEMENTARITY_REFERENCES[path]
    result = analysis_sasa.shape_complementarity(Coor(path), "chain A", "chain B")[0]
    for key, value in expected.items():
        if isinstance(value, int):
            assert result[key] == value, key
        else:
            assert result[key] == pytest.approx(value, abs=1e-12), key


@pytest.mark.parametrize("n_points", [960, 100])
def test_sasa_independent_of_thread_count(n_points):
    model = Coor(PDB_3EAM).models[0]
    serial = core.compute_sasa(model, n_points=n_points, by_atom=True, n_threads=1)
    threaded = core.compute_sasa(model, n_points=n_points, by_atom=True, n_threads=4)
    np.testing.assert_array_equal(serial["atom_areas"], threaded["atom_areas"])
    assert serial["total"] == threaded["total"]


def test_sasa_thread_count_from_environment(monkeypatch):
    coor = Coor(PDB_3EAM)
    default = analysis_sasa.sasa(coor, by_atom=True)[0]
    monkeypatch.setenv("PDB_CPP_NUM_THREADS", "1")
    serial = analysis_sasa.sasa(coor, by_atom=True)[0]
    np.testing.assert_array_equal(default["atom_areas"], serial["atom_areas"])


def test_surface_dots_isolated_sphere():
    radius = 3.1
    density = 12.0
    points, normals, weights = core.surface_dots(np.array([[1.0, 2.0, 3.0]]), np.array([radius]), density)
    expected_count = max(32, round(4.0 * math.pi * radius * radius * density))
    assert points.shape == (expected_count, 3)
    assert normals.shape == (expected_count, 3)
    np.testing.assert_allclose(np.linalg.norm(normals, axis=1), 1.0, atol=1e-12)
    np.testing.assert_allclose(points, np.array([1.0, 2.0, 3.0]) + radius * normals, atol=1e-12)
    assert weights.sum() == pytest.approx(4.0 * math.pi * radius * radius)


def test_surface_dots_overlap_removes_buried_dots():
    coords = np.array([[0.0, 0.0, 0.0], [2.0, 0.0, 0.0]])
    radii = np.array([2.0, 2.0])
    points, _, weights = core.surface_dots(coords, radii, 10.0)
    single_points, _, _ = core.surface_dots(coords[:1], radii[:1], 10.0)
    assert 0 < len(points) < 2 * len(single_points)
    # No kept dot lies strictly inside the other sphere.
    distance_to_other = np.minimum(
        np.linalg.norm(points - coords[0], axis=1),
        np.linalg.norm(points - coords[1], axis=1),
    )
    assert np.all(distance_to_other >= 2.0 - 1e-9)
    assert weights.sum() < 2 * 4.0 * math.pi * 4.0


def test_surface_interface_mask_and_nearest_scores():
    points = np.array([[0.0, 0.0, 0.0], [5.0, 0.0, 0.0]])
    mask = core.surface_interface_mask(points, np.array([[0.5, 0.0, 0.0]]), np.array([1.0]))
    assert mask.tolist() == [True, False]

    scores, weights, distances = core.nearest_surface_scores(
        np.array([[0.0, 0.0, 0.0], [10.0, 0.0, 0.0]]),
        np.array([[1.0, 0.0, 0.0], [1.0, 0.0, 0.0]]),
        np.array([0.5, 0.25]),
        np.array([[1.0, 0.0, 0.0]]),
        np.array([[-1.0, 0.0, 0.0]]),
        1.5,
    )
    # Only the first source dot has a target within the search radius;
    # facing normals score +1.
    assert scores.tolist() == [1.0]
    assert weights.tolist() == [0.5]
    assert distances.tolist() == [1.0]


def test_surface_helpers_reject_bad_shapes():
    with pytest.raises(ValueError):
        core.surface_dots(np.zeros((2, 2)), np.ones(2), 10.0)
    with pytest.raises(ValueError):
        core.surface_interface_mask(np.zeros((3, 3)), np.zeros((2, 3)), np.ones(3))
