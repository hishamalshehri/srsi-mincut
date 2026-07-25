import subprocess
from functools import partial

import pandas as pd
import networkx as nx
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score
from graphein.protein.config import ProteinGraphConfig
from graphein.protein.graphs import construct_graph

PDB = "2SRC.pdb"
DMS = "SRC_HUMAN_Ahler_2019.csv"
CHAIN = "A"
CHAINS = ["A"]
GRANULARITY = "CA"
THRESHOLD = 4.5
SEQ_SEP = 2
OFFSET = -3        # pdb_resnum = proteingym_pos + OFFSET
ACTIVE_SITE = ["A:LYS:295", "A:GLU:310", "A:ASP:386", "A:ASP:404"]

AA3 = {"A":"ALA","R":"ARG","N":"ASN","D":"ASP","C":"CYS","Q":"GLN","E":"GLU",
       "G":"GLY","H":"HIS","I":"ILE","L":"LEU","K":"LYS","M":"MET","F":"PHE",
       "P":"PRO","S":"SER","T":"THR","W":"TRP","Y":"TYR","V":"VAL"}


def add_heavy_atom_contacts(G, threshold=4.5, seq_sep=2):
    """Edge between residues if any heavy-atom pair is within `threshold` A."""
    df = G.graph["raw_pdb_df"]
    df = df[(df["element_symbol"] != "H") & (df["residue_id"].isin(G.nodes()))]
    xyz = df[["x_coord", "y_coord", "z_coord"]].to_numpy()
    res = df["residue_id"].to_numpy()
    num = df["residue_number"].to_numpy()
    ch = df["chain_id"].to_numpy()

    tree = cKDTree(xyz)
    for i, j in tree.query_pairs(threshold):
        if res[i] == res[j]:
            continue
        if ch[i] == ch[j] and abs(num[i] - num[j]) < seq_sep:
            continue
        G.add_edge(res[i], res[j])
    return G


Param = {"granularity": GRANULARITY, "verbose": False,
         "edge_construction_functions": [partial(add_heavy_atom_contacts,
                                                 threshold=THRESHOLD, seq_sep=SEQ_SEP)]}

config = ProteinGraphConfig(**Param)
g = construct_graph(config=config, path=PDB, chain_selection=CHAINS, verbose=False)

h = nx.convert_node_labels_to_integers(g, first_label=1, ordering="sorted", label_attribute="orig")
n, m = h.number_of_nodes(), h.number_of_edges()
rev = {i: d["orig"] for i, d in h.nodes(data=True)}
idx = {o: i for i, o in rev.items()}

deg = [d for _, d in h.degree()]
print(f"graph: {n} nodes, {m} edges, mean degree {sum(deg)/n:.2f}, "
      f"{nx.number_connected_components(h)} component(s)")

missing = [r for r in ACTIVE_SITE if r not in idx]
if missing:
    raise KeyError(f"active-site residues not in graph: {missing}")
site = [idx[r] for r in ACTIVE_SITE]

with open("graph.txt", "w") as f:
    f.write(f"{n} {m}\n")
    for u, v in h.edges():
        f.write(f"{u} {v}\n")
    f.write(f"{len(site)}\n")
    f.write(" ".join(map(str, site)) + "\n")

out = subprocess.run(["./mincut"], stdin=open("graph.txt"), capture_output=True, text=True, check=True)
cut = {}
for line in out.stdout.strip().split("\n"):
    print(line)
    i, c = line.split()
    cut[rev[int(i)]] = int(c)

# # --- ground truth -----------------------------------------------------------
# d = pd.read_csv(DMS)
# d = d[~d.mutant.str.contains(":")].copy()
# d["wt"] = d.mutant.str[0]
# d["pos"] = d.mutant.str[1:-1].astype(int)
# t = d.groupby(["pos", "wt"]).DMS_score.mean().reset_index()
# t["residue"] = [f"{CHAIN}:{AA3[w]}:{p + OFFSET}" for p, w in zip(t.pos, t.wt)]
# truth = dict(zip(t.residue, t.DMS_score))

# bad = [r for r in truth if r not in idx]
# if bad:
#     print(f"warning: {len(bad)} DMS residues absent from graph, e.g. {bad[:3]}")

# # --- evaluate ---------------------------------------------------------------
# keep = [r for r in cut if cut[r] >= 0 and r in truth]
# score = [-cut[r] for r in keep]          # low cut = bottleneck = important
# effect = [truth[r] for r in keep]

# print(f"scored {len(keep)} residues "
#       f"({sum(1 for r in cut if cut[r] < 0)} no finite cut, "
#       f"{sum(1 for r in cut if r not in truth)} no DMS)")
# print("distinct cut values:", sorted({-s for s in score}))

# rho, p = spearmanr(score, effect)
# print(f"spearman rho = {rho:.3f}  p = {p:.3g}")

# # baselines on the identical residue set
# sp = dict(nx.shortest_path_length(h))
# dist = {rev[i]: min(sp[i][s] for s in site) for i in h.nodes()}
# btw = nx.betweenness_centrality(h)
# print(f"  baseline hop-distance : rho = {spearmanr([dist[r] for r in keep], effect).statistic:.3f}")
# print(f"  baseline betweenness  : rho = {spearmanr([btw[idx[r]] for r in keep], effect).statistic:.3f}")
# print(f"  baseline degree       : rho = {spearmanr([h.degree(idx[r]) for r in keep], effect).statistic:.3f}")
