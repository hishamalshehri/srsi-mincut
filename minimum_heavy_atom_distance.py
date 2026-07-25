import numpy as np
import graphein
from graphein.protein.config import ProteinGraphConfig
from graphein.protein.graphs import construct_graph
from graphein.protein.visualisation import plotly_protein_structure_graph
from graphein.protein.edges.distance import add_distance_threshold, add_edge
from functools import partial
import networkx as nx

def add_heavy_atom_contacts(G, threshold: float = 4.5):
    """Connect two residues if any pair of their heavy atoms is within
    `threshold` angstroms."""
    df = G.graph["raw_pdb_df"]
    df = df[df["node_id"].isin(set(G.nodes()))]
    el = df["element_symbol"].fillna("").astype(str).str.strip().str.upper()
    df = df[el != "H"]

    xyz = df[["x_coord", "y_coord", "z_coord"]].to_numpy(float)
    owner = df["node_id"].to_numpy()

    seen = set()
    block = 1500
    for s in range(0, len(xyz), block):
        chunk = xyz[s:s + block]
        d = np.linalg.norm(chunk[:, None, :] - xyz[None, :, :], axis=-1)
        ii, jj = np.where(d <= threshold)
        for a, b in zip(owner[s:s + block][ii], owner[jj]):
            if a != b and (a, b) not in seen and (b, a) not in seen:
                seen.add((a, b))
                add_edge(G, a, b, "heavy_atom_contact")
    return G


Param = {"granularity": "CA", "edge_construction_functions": [partial(add_heavy_atom_contacts, threshold=4.5)]}

config = ProteinGraphConfig(**Param)
# print(config.model_dump)

g = construct_graph(config = config, pdb_code = "2SRC")

print(g)

h = nx.convert_node_labels_to_integers(g, first_label=1, ordering="sorted", label_attribute="orig") 

n = h.number_of_nodes()
m = h.number_of_edges()
list_of_edges = h.edges()

with open("minimum_heavy_atom_distance.in", "w") as f:
    f.write(f"{n} {m}\n")
    for u, v in list_of_edges:
        f.write(f"{u} {v}\n")


# p = plotly_protein_structure_graph(
#     g,
#     colour_edges_by="kind",
#     colour_nodes_by="degree",
#     label_node_ids=False,
#     plot_title="Peptide backbone graph. Nodes coloured by degree.",
#     node_size_multiplier=1
#     )
# p.show()