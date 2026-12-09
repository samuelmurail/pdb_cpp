#!/usr/bin/env python3
# coding: utf-8

"""Python wrappers around the TM-align / secondary-structure core."""


from .core import compute_SS

__all__ = ["compute_secondary_structure"]


def compute_secondary_structure(coor, **kwargs):
    """Compute secondary structure using the TM-align core.

    You should cite the original TM-align paper if you use this function:
    Zhang, Y., & Skolnick, J. NAR (2005).

    Parameters
    ----------
    coor : Coor
        The Coor object containing the protein structure.
    **kwargs : dict
        Additional keyword arguments for the compute_SS function.

    Returns
    -------
    list
        List of per-chain secondary-structure dictionaries per model. Only
        chains with selected CA atoms are included; chain IDs are not truncated.
    """
    ss_list = compute_SS(coor, **kwargs)
    SS_new_list = []

    for frame, ss_frame in enumerate(ss_list):
        chain_ids = coor.get_chain_str(frame)
        ca_indices = coor.get_index_select(
            "name CA and not altloc B C D E F G", frame
        )
        chains = dict.fromkeys(chain_ids[index] for index in ca_indices)
        if len(chains) != len(ss_frame):
            raise RuntimeError("Secondary structure chain count does not match CA chains")
        SS_new_list.append(dict(zip(chains, ss_frame)))

    return SS_new_list
