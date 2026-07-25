import graphein
from graphein.protein.config import ProteinGraphConfig
from graphein.protein.graphs import construct_graph
from graphein.protein.visualisation import plotly_protein_structure_graph
from graphein.protein.edges.distance import add_distance_threshold
from functools import partial
import networkx as nx

Param = {"granularity": "CB", "edge_construction_functions": [partial(add_distance_threshold, long_interaction_threshold=0, threshold=8)]}

config = ProteinGraphConfig(**Param)
# print(config.model_dump)

g = construct_graph(config = config, pdb_code = "2SRC")

h = nx.convert_node_labels_to_integers(g, first_label=1, ordering="sorted", label_attribute="orig")

n = h.number_of_nodes()
m = h.number_of_edges()
list_of_edges = h.edges()

with open("graph.txt", "w") as f:
    f.write(f"{n} {m}\n")
    for u, v in list_of_edges:
        f.write(f"{u} {v}\n")


# print(g.n_gly_in_file)

# p = plotly_protein_structure_graph(
#     g,
#     colour_edges_by="kind",
#     colour_nodes_by="degree",
#     label_node_ids=False,
#     plot_title="Peptide backbone graph. Nodes coloured by degree.",
#     node_size_multiplier=1
#     )
# p.show()