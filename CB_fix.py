"""
Fixes a bug in graphein: with granularity="CB", every glycine is silently
dropped, because glycine has no CB atom and graphein has no fallback.

Import this file BEFORE building any graph:

    import cb_fix
    from graphein.protein.graphs import construct_graph
"""

import graphein.protein.graphs as gpg

# Fail loudly if a future graphein renames this, instead of silently not patching.
assert hasattr(gpg, "subset_structure_to_atom_type"), \
    "graphein changed: subset_structure_to_atom_type not found. Patch needs updating."

original_function = gpg.subset_structure_to_atom_type


def keep_cb_and_glycine_ca(df, granularity):
    if granularity != "CB":
        return original_function(df, granularity)

    atom = df["atom_name"].astype(str).str.strip()
    residue = df["residue_name"].astype(str).str.strip()

    mask = (atom == "CB") | ((atom == "CA") & (residue == "GLY"))
    return df[mask].sort_index()


gpg.subset_structure_to_atom_type = keep_cb_and_glycine_ca