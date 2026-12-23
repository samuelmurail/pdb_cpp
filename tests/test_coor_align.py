#!/usr/bin/env python3

"""
Test the C++ coor_align function implementation
"""

import numpy as np
import pytest
from pdb_cpp import Coor, core
from .datafiles import PDB_5BKG, PDB_3EAM

# import pdb_numpy
# import pdb_numpy.alignment as align


def test_coor_align_basic():
    """Test basic coor_align functionality"""

    # Load test structures
    coor1 = Coor(PDB_5BKG)
    coor2 = Coor(PDB_3EAM)

    # print(f"Coor1 size: {coor1.size()}")
    # print(f"Coor2 size: {coor2.size()}")

    assert coor1.size() == 13509
    assert coor2.size() == 13505

    # Get CA atom indices for alignment
    ca_indices_1 = coor1.get_index_select("name CA")
    ca_indices_2 = coor2.get_index_select("name CA")

    # print(f"CA atoms in coor1: {len(ca_indices_1)}")
    # print(f"CA atoms in coor2: {len(ca_indices_2)}")

    assert len(ca_indices_1) == 1689
    assert len(ca_indices_2) == 1555

    common_atoms = core.get_common_atoms(coor1, coor2)
    if not common_atoms:
        raise ValueError("No common CA atoms found between the two structures.")
    # print(f"Common CA atoms: {len(common_atoms[0])}")
    ca_indices_1 = common_atoms[0]
    ca_indices_2 = common_atoms[1]

    # For testing, use first min(len1, len2) atoms
    min_atoms = min(len(ca_indices_1), len(ca_indices_2))
    test_indices_1 = ca_indices_1[:min_atoms]
    test_indices_2 = ca_indices_2[:min_atoms]

    # print(f"Using {min_atoms} CA atoms for alignment")

    assert len(ca_indices_1) == len(ca_indices_2)
    assert len(ca_indices_1) == 1172

    # Get initial positions before alignment
    model1 = coor1.get_Models(0)
    model2 = coor2.get_Models(0)

    # initial_pos_1 = [(model1.get_x()[i], model1.get_y()[i], model1.get_z()[i])
    #                  for i in test_indices_1[:5]]  # First 5 atoms
    # initial_pos_2 = [(model2.get_x()[i], model2.get_y()[i], model2.get_z()[i])
    #                  for i in test_indices_2[:5]]  # First 5 atoms

    # print("Initial positions (first 5 CA atoms):")
    # print("Coor1:", initial_pos_1)
    # print("Coor2:", initial_pos_2)

    # Perform alignment using C++ coor_align function
    # print("\nPerforming C++ coor_align...")
    core.coor_align(coor1, coor2, test_indices_1, test_indices_2, 0)

    # Get positions after alignment
    model1_aligned = coor1.get_Models(0)
    model2_aligned = coor2.get_Models(0)

    # aligned_pos_1 = [(model1_aligned.get_x()[i], model1_aligned.get_y()[i], model1_aligned.get_z()[i])
    #                  for i in test_indices_1[:5]]
    # aligned_pos_2 = [(model2_aligned.get_x()[i], model2_aligned.get_y()[i], model2_aligned.get_z()[i])
    #                  for i in test_indices_2[:5]]

    # print("Aligned positions (first 5 CA atoms):")
    # print("Coor1:", aligned_pos_1)
    # print("Coor2:", aligned_pos_2)

    # Calculate RMSD between aligned structures
    rmsd = 0.0
    for i in range(min_atoms):
        idx1, idx2 = test_indices_1[i], test_indices_2[i]
        dx = model1_aligned.get_x()[idx1] - model2_aligned.get_x()[idx2]
        dy = model1_aligned.get_y()[idx1] - model2_aligned.get_y()[idx2]
        dz = model1_aligned.get_z()[idx1] - model2_aligned.get_z()[idx2]
        rmsd += dx * dx + dy * dy + dz * dz

    rmsd = np.sqrt(rmsd / min_atoms)
    print(f"\nRMSD after alignment: {rmsd:.4f} Å")
    assert rmsd == pytest.approx(9.8329, 0.01)


# def test_pdb_numpy_coor_align_basic():
#     """Test basic coor_align functionality"""

#     # Load test structures
#     coor1 = pdb_numpy.Coor("5bkg.pdb")
#     coor2 = pdb_numpy.Coor("3eam.pdb")


#     print(f"Coor1 size: {coor1.len}")
#     print(f"Coor2 size: {coor2.len}")

#     # Get CA atom indices for alignment
#     ca_indices_1 = coor1.get_index_select("name CA")
#     ca_indices_2 = coor2.get_index_select("name CA")

#     print(f"CA atoms in coor1: {len(ca_indices_1)}")
#     print(f"CA atoms in coor2: {len(ca_indices_2)}")

#     common_atoms = align.get_common_atoms(coor1, coor2)
#     if not common_atoms:
#         raise ValueError("No common CA atoms found between the two structures.")
#     print(f"Common CA atoms: {len(common_atoms[0])}")
#     ca_indices_1 = common_atoms[0]
#     ca_indices_2 = common_atoms[1]

#     # For testing, use first min(len1, len2) atoms
#     min_atoms = min(len(ca_indices_1), len(ca_indices_2))
#     test_indices_1 = ca_indices_1[:min_atoms]
#     test_indices_2 = ca_indices_2[:min_atoms]

#     print(f"Using {min_atoms} CA atoms for alignment")

#     # Get initial positions before alignment
#     # model1 = coor1.get_Models(0)
#     # model2 = coor2.get_Models(0)

#     # initial_pos_1 = [(model1.get_x()[i], model1.get_y()[i], model1.get_z()[i])
#     #                  for i in test_indices_1[:5]]  # First 5 atoms
#     # initial_pos_2 = [(model2.get_x()[i], model2.get_y()[i], model2.get_z()[i])
#     #                  for i in test_indices_2[:5]]  # First 5 atoms

#     # print("Initial positions (first 5 CA atoms):")
#     # print("Coor1:", initial_pos_1)
#     # print("Coor2:", initial_pos_2)

#     # Perform alignment using C++ coor_align function
#     print("\nPerforming C++ coor_align...")
#     align.coor_align(coor1, coor2, test_indices_1, test_indices_2, 0)

#     # Get positions after alignment

#     aligned_pos_1 = [(coor1.x[i], coor1.y[i], coor1.z[i])
#                      for i in test_indices_1[:5]]
#     aligned_pos_2 = [(coor2.x[i], coor2.y[i], coor2.z[i])
#                      for i in test_indices_2[:5]]

#     print("Aligned positions (first 5 CA atoms):")
#     print("Coor1:", aligned_pos_1)
#     print("Coor2:", aligned_pos_2)

#     # Calculate RMSD between aligned structures
#     rmsd = 0.0
#     for i in range(min_atoms):
#         idx1, idx2 = test_indices_1[i], test_indices_2[i]
#         dx = coor1.x[idx1] - coor2.x[idx2]
#         dy = coor1.y[idx1] - coor2.y[idx2]
#         dz = coor1.z[idx1] - coor2.z[idx2]
#         rmsd += dx*dx + dy*dy + dz*dz

#     rmsd = np.sqrt(rmsd / min_atoms)
#     print(f"\nRMSD after alignment: {rmsd:.4f} Å")

#     # Save aligned structures for verification
#     coor1.write("tmp_pdb_numpy_aligned_1.pdb")
#     coor2.write("tmp_pdb_numpy_aligned_2.pdb")
#     print("Aligned structures saved as tmp_cpp_aligned_1.pdb and tmp_cpp_aligned_2.pdb")

#     return rmsd

# if __name__ == "__main__":
#     try:
#         rmsd = test_coor_align_basic()
#         print(f"\n✓ Test completed successfully! Final RMSD: {rmsd:.4f} Å")
#         rmsd = test_pdb_numpy_coor_align_basic()
#     except Exception as e:
#         print(f"✗ Test failed with error: {e}")
#         import traceback
#         traceback.print_exc()


def _names(coor, indices):
    names = coor.name_str
    return [names[i] for i in indices]


def test_get_common_atoms_respects_requested_chain_order():
    """Chains must be paired in the requested order, not the file order."""
    from .datafiles import PDB_1RXZ

    coor = Coor(PDB_1RXZ).select_atoms("protein")
    idx_1, idx_2 = core.get_common_atoms(coor, coor, ["B", "A"], ["A"])
    assert len(idx_1) > 0
    xyz = coor.xyz
    # Chain A of the first structure must be matched onto chain A itself.
    np.testing.assert_allclose(xyz[idx_1], xyz[idx_2])
    assert _names(coor, idx_1) == _names(coor, idx_2)


def test_get_common_atoms_pairs_atoms_by_name(tmp_path):
    """Atoms must be paired by name even if their order differs per residue."""
    from itertools import groupby
    from .datafiles import PDB_1Y0M

    lines = [line for line in open(PDB_1Y0M) if line.startswith("ATOM")]
    reordered = []
    for _, group in groupby(lines, key=lambda line: line[17:27]):
        group = list(group)
        reordered += [l for l in group if l[12:16] == " CA "]
        reordered += [l for l in group if l[12:16] != " CA "]
    path = tmp_path / "reordered.pdb"
    path.write_text("".join(reordered) + "END\n")

    ref = Coor(PDB_1Y0M).select_atoms("protein")
    moved = Coor(str(path))
    idx_1, idx_2 = core.get_common_atoms(ref, moved)
    assert len(idx_1) > 0
    assert _names(ref, idx_1) == _names(moved, idx_2)
    assert core.align_seq_based(ref, moved)[0][0] == pytest.approx(0.0, abs=1e-3)


def test_out_of_range_atom_indices_raise():
    """Invalid atom indices must raise instead of crashing or reading garbage."""
    from .datafiles import PDB_1Y0M

    coor = Coor(PDB_1Y0M)
    other = Coor(PDB_1Y0M)
    for bad in (10**6, coor.len, -1):
        with pytest.raises(IndexError):
            core.rmsd(coor, other, [5], [bad])
        with pytest.raises(IndexError):
            core.coor_align(coor, other, [bad], [5])
        with pytest.raises(IndexError):
            core.align_index_based(coor, other, [5], [bad])
