#!/usr/bin/env python3
# coding: utf-8

"""DockQ reference-value regression tests."""

import json

from .datafiles import (
    DOCKQ_MODEL,
    DOCKQ_NATIVE,
    PDB_1JD4,
    PDB_1RXZ,
    PDB_1RXZ_Colabfold,
    PDB_5M6N,
    PDB_1A2K,
    PDB_1A2K_MODEL,
    PDB_DIMER_DIMER,
    PDB_DIMER_DIMER_MODEL,
    CIF_1A0A,
    CIF_FOLD_2026_DNAPROT_MODEL,
)
from .dockq_reference_values import DOCKQ_REFERENCES, DOCKQ_MULTIMER_REFERENCES
from pdb_cpp import Coor, analysis
from pdb_cpp.analysis import dockq as dockq_module
from pdb_cpp.cli_dockq import main as dockq_cli_main
import pytest


def test_dockq_reference_1rxz_colabfold_vs_native():
    model_coor = Coor(PDB_1RXZ_Colabfold)
    native_coor = Coor(PDB_1RXZ)

    result = analysis.dockQ(model_coor, native_coor)
    ref = DOCKQ_REFERENCES["1rxz_colabfold_vs_1rxz"]

    assert result["DockQ"][0] == pytest.approx(ref["DockQ"], abs=0.001)
    assert result["Fnat"][0] == pytest.approx(ref["Fnat"], abs=0.001)
    assert result["Fnonnat"][0] == pytest.approx(ref["Fnonnat"], abs=0.001)
    assert result["iRMSD"][0] == pytest.approx(ref["iRMSD"], abs=0.001)
    assert result["LRMSD"][0] == pytest.approx(ref["LRMSD"], abs=0.001)


def test_dockq_reference_model_vs_native():
    model_coor = Coor(DOCKQ_MODEL)
    native_coor = Coor(DOCKQ_NATIVE)

    result = analysis.dockQ(model_coor, native_coor)
    ref = DOCKQ_REFERENCES["model_vs_native"]

    assert result["DockQ"][0] == pytest.approx(ref["DockQ"], abs=0.001)
    assert result["Fnat"][0] == pytest.approx(ref["Fnat"], abs=0.001)
    assert result["Fnonnat"][0] == pytest.approx(ref["Fnonnat"], abs=0.001)
    assert result["iRMSD"][0] == pytest.approx(ref["iRMSD"], abs=0.001)
    assert result["LRMSD"][0] == pytest.approx(ref["LRMSD"], abs=0.001)


def test_dockq_reference_1jd4_vs_5m6n_score_target():
    model_coor = Coor(PDB_1JD4)
    native_coor = Coor(PDB_5M6N)

    result = analysis.dockQ(model_coor, native_coor)
    ref = DOCKQ_REFERENCES["1jd4_vs_5m6n"]

    assert result["DockQ"][0] == pytest.approx(ref["DockQ"], abs=0.005)
    assert result["Fnat"][0] == pytest.approx(ref["Fnat"], abs=0.001)
    assert result["Fnonnat"][0] == pytest.approx(ref["Fnonnat"], abs=0.001)


def test_dockq_multimer_dimer_dimer_perfect():
    """4-chain perfect model (model == native): GlobalDockQ must be 1.000."""
    model_coor = Coor(PDB_DIMER_DIMER_MODEL)
    native_coor = Coor(PDB_DIMER_DIMER)
    ref = DOCKQ_MULTIMER_REFERENCES["dimer_dimer"]

    result = analysis.dockQ_multimer(model_coor, native_coor)

    # Correct number of interfaces with actual contacts
    valid_ifaces = [
        k for k, v in result["interfaces"].items()
        if v is not None and v["iRMSD"][0] is not None
    ]
    assert len(valid_ifaces) == ref["n_interfaces"]

    # GlobalDockQ
    assert result["GlobalDockQ"][0] == pytest.approx(ref["GlobalDockQ"], abs=0.001)

    # Per-interface checks
    for iface_key, iref in ref["interfaces"].items():
        iface = result["interfaces"][iface_key]
        assert iface is not None
        assert iface["DockQ"][0] == pytest.approx(iref["DockQ"], abs=0.001)
        assert iface["Fnat"][0] == pytest.approx(iref["Fnat"], abs=0.001)


def test_dockq_multimer_1a2k_with_chain_map():
    """3-chain 1A2K with explicit optimal chain mapping (BAC:ABC)."""
    model_coor = Coor(PDB_1A2K_MODEL)
    native_coor = Coor(PDB_1A2K)
    # Optimal mapping found by external DockQ: native A→model B, B→A, C→C
    chain_map = {"A": "B", "B": "A", "C": "C"}
    ref = DOCKQ_MULTIMER_REFERENCES["1a2k_BAC_ABC"]

    result = analysis.dockQ_multimer(model_coor, native_coor, chain_map=chain_map)

    valid_ifaces = [
        k for k, v in result["interfaces"].items()
        if v is not None and v["iRMSD"][0] is not None
    ]
    assert len(valid_ifaces) == ref["n_interfaces"]

    assert result["GlobalDockQ"][0] == pytest.approx(ref["GlobalDockQ"], abs=0.005)

    for iface_key, iref in ref["interfaces"].items():
        iface = result["interfaces"][iface_key]
        assert iface is not None, f"Interface {iface_key} missing from results"
        assert iface["DockQ"][0] == pytest.approx(iref["DockQ"], abs=0.005)
        assert iface["iRMSD"][0] == pytest.approx(iref["iRMSD"], abs=0.005)
        assert iface["LRMSD"][0] == pytest.approx(iref["LRMSD"], abs=0.005)
        assert iface["Fnat"][0] == pytest.approx(iref["Fnat"], abs=0.005)


def test_dockq_multimer_1a0a_nucleic_supported():
    """Protein-DNA complex: full chain-pair interface set must be scored.

    1A0A has two DNA chains (A,B) and two protein chains (C,D), while the
    AlphaFold3 model has the reverse assignment. An explicit chain map should
    allow pdb_cpp to score all six interfaces, including DNA-DNA contacts.
    The protein-protein interface is still expected to remain around 0.789.
    """
    model_coor = Coor(CIF_FOLD_2026_DNAPROT_MODEL)
    native_coor = Coor(CIF_1A0A)
    chain_map = {"A": "C", "B": "D", "C": "A", "D": "B"}

    result = analysis.dockQ_multimer(model_coor, native_coor, chain_map=chain_map)

    valid_ifaces = [
        k for k, v in result["interfaces"].items()
        if v is not None and v["iRMSD"][0] is not None
    ]
    assert len(valid_ifaces) == 6
    assert result["GlobalDockQ"][0] == pytest.approx(0.337, abs=0.01)

    iface = result["interfaces"][("C", "D")]
    assert iface is not None
    assert iface["DockQ"][0] == pytest.approx(0.789, abs=0.05)


def test_dockq_output_includes_clashes():
    """dockQ result dict must include a 'clashes' key with non-negative counts."""
    model_coor = Coor(DOCKQ_MODEL)
    native_coor = Coor(DOCKQ_NATIVE)

    result = analysis.dockQ(model_coor, native_coor)

    assert "clashes" in result
    assert len(result["clashes"]) == len(result["DockQ"])
    assert all(c >= 0 for c in result["clashes"])


def test_dockq_peptide_mode_uses_peptide_cutoffs(monkeypatch):
    """Peptide mode must pass 4A (Fnat) and 8A (iRMS interface) cutoffs."""
    model_coor = Coor(DOCKQ_MODEL)
    native_coor = Coor(DOCKQ_NATIVE)

    captured = {}
    real_native_contact = dockq_module.native_contact
    real_interface_rmsd = dockq_module.interface_rmsd

    def _native_contact_spy(*args, **kwargs):
        captured["fnat_cutoff"] = kwargs.get("cutoff")
        return real_native_contact(*args, **kwargs)

    def _interface_rmsd_spy(*args, **kwargs):
        captured["irms_cutoff"] = kwargs.get("cutoff")
        return real_interface_rmsd(*args, **kwargs)

    monkeypatch.setattr(dockq_module, "native_contact", _native_contact_spy)
    monkeypatch.setattr(dockq_module, "interface_rmsd", _interface_rmsd_spy)

    result = analysis.dockQ(model_coor, native_coor, peptide=True)

    assert len(result["DockQ"]) == len(model_coor.models)
    assert captured["fnat_cutoff"] == pytest.approx(4.0)
    assert captured["irms_cutoff"] == pytest.approx(8.0)


def test_dockq_multimer_1a2k_auto_mapping():
    """dockQ_multimer without chain_map must find the optimal A→B, B→A, C→C mapping."""
    model_coor = Coor(PDB_1A2K_MODEL)
    native_coor = Coor(PDB_1A2K)
    ref = DOCKQ_MULTIMER_REFERENCES["1a2k_auto_mapping"]

    result = analysis.dockQ_multimer(model_coor, native_coor)  # no chain_map

    # Returned chain_map must be the optimal permutation.
    assert result["chain_map"] == ref["chain_map"]

    valid_ifaces = [
        k for k, v in result["interfaces"].items()
        if v is not None and v["iRMSD"][0] is not None
    ]
    assert len(valid_ifaces) == ref["n_interfaces"]

    assert result["GlobalDockQ"][0] == pytest.approx(ref["GlobalDockQ"], abs=0.005)

    for iface_key, iref in ref["interfaces"].items():
        iface = result["interfaces"][iface_key]
        assert iface is not None, f"Interface {iface_key} missing from results"
        assert iface["DockQ"][0] == pytest.approx(iref["DockQ"], abs=0.005)
        assert iface["iRMSD"][0] == pytest.approx(iref["iRMSD"], abs=0.005)
        assert iface["LRMSD"][0] == pytest.approx(iref["LRMSD"], abs=0.005)
        assert iface["Fnat"][0] == pytest.approx(iref["Fnat"], abs=0.005)


def test_dockq_multimer_returns_chain_map():
    """dockQ_multimer result must always include a 'chain_map' key."""
    model_coor = Coor(PDB_DIMER_DIMER_MODEL)
    native_coor = Coor(PDB_DIMER_DIMER)

    # With explicit chain_map
    explicit_map = {"A": "A", "B": "B", "H": "H", "L": "L"}
    result_explicit = analysis.dockQ_multimer(model_coor, native_coor, chain_map=explicit_map)
    assert result_explicit["chain_map"] == explicit_map

    # Without chain_map (auto-detected)
    result_auto = analysis.dockQ_multimer(model_coor, native_coor)
    assert "chain_map" in result_auto
    assert set(result_auto["chain_map"].keys()) == set(explicit_map.keys())


def test_dockq_cli_uses_multimer_auto_mapping(capsys):
    ref = DOCKQ_MULTIMER_REFERENCES["1a2k_auto_mapping"]

    exit_code = dockq_cli_main([PDB_1A2K_MODEL, PDB_1A2K, "--json"])
    captured = capsys.readouterr()
    payload = json.loads(captured.out)

    assert exit_code == 0
    assert payload["chain_map"] == ref["chain_map"]
    assert payload["GlobalDockQ"][0] == pytest.approx(ref["GlobalDockQ"], abs=0.005)
    assert payload["interfaces"]["A-B"]["DockQ"][0] == pytest.approx(
        ref["interfaces"][("A", "B")]["DockQ"], abs=0.005
    )


def test_dockq_cli_forwards_peptide_flag(monkeypatch, capsys):
    captured = {}

    def _fake_multimer(model, native, chain_map=None, back_atom=None, peptide=False, n_cpu=1, **kwargs):
        captured["peptide"] = peptide
        return {"interfaces": {}, "GlobalDockQ": [], "chain_map": {}}

    monkeypatch.setattr(analysis, "dockQ_multimer", _fake_multimer)

    exit_code = dockq_cli_main([PDB_1A2K_MODEL, PDB_1A2K, "--peptide", "--json"])
    captured_out = capsys.readouterr()
    payload = json.loads(captured_out.out)

    assert exit_code == 0
    assert captured["peptide"] is True
    assert payload["GlobalDockQ"] == []


def test_dockq_multi_model_scores_each_model_independently():
    """Fnat/Fnonnat/clashes of model k must only depend on model k."""
    import numpy as np
    from .datafiles import PDB_1RXZ

    native = Coor(PDB_1RXZ)
    decoy = native.get_Models(0)
    seq = native.get_aa_seq()
    lig = min(seq, key=lambda c: len(seq[c].replace("-", "")))
    chains = np.array(decoy.chain_str)
    xs = decoy.get_x()
    for i in np.where(chains == lig)[0]:
        decoy.set_x(int(i), xs[i] + 6.0)

    def build(*models):
        coor = Coor()
        for model in models:
            coor.add_Model(model)
        return coor

    single = {
        "decoy": analysis.dockQ(build(decoy), native),
        "native": analysis.dockQ(build(native.get_Models(0)), native),
    }
    for order in (("decoy", "native"), ("native", "decoy")):
        models = [decoy if name == "decoy" else native.get_Models(0) for name in order]
        multi = analysis.dockQ(build(*models), native)
        for frame, name in enumerate(order):
            for key in ("Fnat", "Fnonnat", "DockQ", "clashes"):
                assert multi[key][frame] == pytest.approx(single[name][key][0]), (order, key)

    assert single["native"]["Fnat"][0] == pytest.approx(1.0)
    assert single["native"]["DockQ"][0] == pytest.approx(1.0)


def test_dockq_multimer_chain_map_with_missing_model_chain():
    """A chain_map naming an absent model chain skips that interface."""
    model_coor = Coor(PDB_1A2K_MODEL)
    native_coor = Coor(PDB_1A2K)
    chain_map = {"A": "B", "B": "A", "C": "Z"}

    result = analysis.dockQ_multimer(model_coor, native_coor, chain_map=chain_map)

    assert result["interfaces"][("A", "C")] is None
    assert result["interfaces"][("B", "C")] is None
    ref = DOCKQ_MULTIMER_REFERENCES["1a2k_BAC_ABC"]["interfaces"][("A", "B")]
    assert result["interfaces"][("A", "B")]["DockQ"][0] == pytest.approx(ref["DockQ"], abs=0.005)


def test_dockq_cli_text_table_has_aligned_columns(capsys):
    exit_code = dockq_cli_main([PDB_1A2K_MODEL, PDB_1A2K])
    lines = capsys.readouterr().out.splitlines()
    assert exit_code == 0
    header_index = next(i for i, l in enumerate(lines) if l.startswith("native_if"))
    header = lines[header_index].split("\t")
    assert header == [
        "native_if", "model_if", "DockQ", "Fnat", "Fnonnat",
        "LRMSD", "iRMSD", "rRMSD", "clashes",
    ]
    for row in lines[header_index + 1:]:
        if row.strip():
            assert len(row.split("\t")) == len(header)


def test_dockq_native_chains_default_to_model_chains():
    """Chains given for the model are reused for the native by default.

    The native used to fall back to "shortest chain is the ligand, the rest is
    the receptor", ignoring the chains requested for the model.
    """
    model_coor = Coor(PDB_DIMER_DIMER_MODEL)
    native_coor = Coor(PDB_DIMER_DIMER)
    chains = dict(rec_chains=["H"], lig_chains=["A"])

    implicit = analysis.dockQ(model_coor, native_coor, **chains)
    explicit = analysis.dockQ(
        model_coor,
        native_coor,
        native_rec_chains=chains["rec_chains"],
        native_lig_chains=chains["lig_chains"],
        **chains,
    )
    for key in ("DockQ", "Fnat", "iRMSD", "LRMSD"):
        assert implicit[key][0] == pytest.approx(explicit[key][0])


def test_sequences_are_in_file_chain_order():
    """get_aa_seq follows the file order, not the C++ hash-map order (which
    differs between MSVC and libstdc++/libc++)."""
    for path in (PDB_1JD4, PDB_5M6N, PDB_DIMER_DIMER):
        coor = Coor(path)
        chains = [c for c in coor.get_uniq_chain_str() if c in coor.get_aa_seq()]
        assert list(coor.get_aa_seq()) == chains
        assert list(coor.get_aa_na_seq()) == [
            c for c in coor.get_uniq_chain_str() if c in coor.get_aa_na_seq()
        ]


def test_default_ligand_tie_picks_last_chain():
    """1jd4 has two 96-residue chains: the ligand must be the second one,
    on every platform."""
    assert dockq_module._shortest_chain({"A": "X" * 96, "B": "X" * 96}) == "B"
    assert dockq_module._shortest_chain({"A": "X" * 90, "B": "X" * 96}) == "A"
    assert dockq_module._shortest_chain({"A": "XX-X", "B": "XXXX"}) == "A"
