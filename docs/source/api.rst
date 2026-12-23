API reference
=============

Overview of the public modules. Follow the links below for the full
auto-generated reference.

.. list-table::
   :header-rows: 1
   :widths: 25 75

   * - Module
     - Key functions / classes
   * - ``pdb_cpp``
     - ``Coor``, ``Model``: main data objects
   * - ``pdb_cpp.core``
     - ``get_common_atoms``, ``coor_align``, ``align_seq_based``,
       ``tmalign_ca``, ``distance_matrix``, ``compute_SS``,
       ``sequence_align``, ``sequence_align_nucleic``, ``Alignment_cpp``,
       ``hy36encode``, ``hy36decode``
   * - ``pdb_cpp.rcsb``
     - ``load``, ``download``
   * - ``pdb_cpp.alignment``
     - ``align_seq``, ``print_align_seq``, ``align_chain_permutation``
   * - ``pdb_cpp.analysis``
     - ``rmsd``, ``interface_rmsd``, ``native_contact``, ``dockQ``,
       ``dockQ_multimer``
   * - ``pdb_cpp.analysis.sasa``
     - ``sasa``, ``buried_surface_area``, ``shape_complementarity``
   * - ``pdb_cpp.analysis.hbonds``
     - ``hbonds``, ``HBond``
   * - ``pdb_cpp.analysis.salt_bridge``
     - ``salt_bridges``, ``SaltBridge``
   * - ``pdb_cpp.TMalign``
     - ``compute_secondary_structure``
   * - ``pdb_cpp.geom``
     - ``distance_matrix``, ``compute_dihedrals``, ``apply_transform``
   * - ``pdb_cpp.select``
     - ``remove_incomplete_backbone_residues``
   * - ``pdb_cpp.sequence``
     - ``get_aa_seq``, ``get_aa_DL_seq``
   * - ``pdb_cpp.data``
     - ``BLOSUM62``, ``load_blosum``, ``AA_DICT``, ``NA_DICT``,
       ``AA_NA_DICT``

.. toctree::
   :maxdepth: 2

   pdb_cpp
