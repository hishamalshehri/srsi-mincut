# Residue interaction network -> external C++ min-vertex-cut -> Spearman vs DMS.
#
# TO SWITCH PROTEINS: edit ONLY the CONFIG block below. Nothing else needs to change.
# The three trickiest fields (chain, ligand, numbering offset) can be left on "auto".
#
# C++ stdin : n m / m edge lines "u v" (1-indexed) / k / "s1 s2 ... sk"
# C++ stdout: "id score" per line, OR one score per line in node order 1..n.
#             score >= 1 cut, 0 disconnected, -1 in-site/adjacent.

# ============================ CONFIG -- EDIT THIS ============================
PROTEIN      = "4GT3"           # RCSB PDB code (4 characters)
PATH         = None            # keep None to download by code, or r"C:\path\to\file.pdb"
CHAIN        = "auto"          # "auto" = largest protein chain; or set exactly e.g. "A"
LIGAND       = "auto"          # "auto" = largest non-water ligand; or a code e.g. "ANP"; or None
ACTIVE_SITE  = []              # [] = derive from LIGAND; or override e.g. ["A:ASP:386","A:LYS:295"]
TRUTH_TSV    = "erk_truth.tsv"  # DMS file. Each line: "<wt><pos>\t<effect>" (e.g. K295) or "<pos>\t<effect>"
TRUTH_OFFSET = "auto"          # "auto" needs a WT letter in the truth file; else an int e.g. -3
CPP_BIN      = "./mincut"      # your compiled C++ binary  (Windows: "mincut.exe" or r".\mincut.exe")
THRESHOLD    = 4.5             # A, contact distance (min heavy-atom)
SEQ_SEP      = 2               # skip contacts closer than this in sequence
LIG_CUTOFF   = 5.0             # A, residue-to-ligand distance that counts as active site
# ============================================================================

import subprocess
import networkx as nx
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from graphein.protein.config import ProteinGraphConfig
from graphein.protein.graphs import construct_graph

SKIP = {"HOH","WAT","DOD","NA","CL","K","MG","CA","ZN","MN","FE","CU","NI","CO",
        "CD","BR","IOD","SO4","PO4","GOL","EDO","PEG","ACT","DMS","BME","TRS","MPD"}
AA3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E",
       "GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F",
       "PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"}

cfg = ProteinGraphConfig(granularity="CA", edge_construction_functions=[])
kw  = {"config": cfg}
kw["path" if PATH else "pdb_code"] = PATH or PROTEIN
if CHAIN != "auto":
    kw["chain_selection"] = [CHAIN]
g = construct_graph(**kw)

df = g.graph["raw_pdb_df"]
df = df[df["element_symbol"] != "H"]
node_ids = set(g.nodes())

chain = CHAIN
if chain == "auto":
    chain = df[df["residue_id"].isin(node_ids)]["chain_id"].value_counts().idxmax()
    print(f"chain={chain}")

df = df[df["chain_id"] == chain]
node_ids = {r for r in node_ids if r.split(":")[0] == chain}
g = g.subgraph(node_ids).copy()

rid    = df["residue_id"].to_numpy()
xyz    = df[["x_coord", "y_coord", "z_coord"]].to_numpy()
resnum = dict(zip(df["residue_id"], df["residue_number"]))
tree   = cKDTree(xyz)

if ACTIVE_SITE:
    site_res = set(ACTIVE_SITE)
else:
    lig = LIGAND
    if lig == "auto":
        het = [r.split(":")[1] for r in rid if r not in node_ids]
        het = [x for x in het if x not in SKIP]
        lig = max(set(het), key=het.count) if het else None
    if lig is None:
        raise SystemExit("no ligand found -- set LIGAND, or fill ACTIVE_SITE by hand")
    ligi = [i for i in range(len(rid)) if rid[i].split(":")[1] == lig]
    site_res = set()
    for idxs in tree.query_ball_point([xyz[i] for i in ligi], r=LIG_CUTOFF):
        site_res.update(rid[j] for j in idxs if rid[j] in node_ids)
    print(f"ligand={lig}  active site ({len(site_res)}): {sorted(site_res)}")

pairs = tree.query_pairs(THRESHOLD, output_type="ndarray")
E = set()
for a, b in pairs:
    ra, rb = rid[a], rid[b]
    if ra == rb or ra not in node_ids or rb not in node_ids:
        continue
    if abs(resnum[ra] - resnum[rb]) < SEQ_SEP:
        continue
    E.add((ra, rb) if ra < rb else (rb, ra))
g.add_edges_from(E)

h    = nx.convert_node_labels_to_integers(g, first_label=1, label_attribute="orig")
orig = nx.get_node_attributes(h, "orig")            # int id -> residue id
idof = {v: k for k, v in orig.items()}              # residue id -> int id
site = sorted(idof[r] for r in site_res if r in idof)

lines  = [f"{h.number_of_nodes()} {h.number_of_edges()}"]
lines += [f"{u} {v}" for u, v in h.edges()]
lines += [str(len(site)), " ".join(map(str, site))]
payload = "\n".join(lines) + "\n"

out = subprocess.run([CPP_BIN], input=payload,
                     capture_output=True, text=True, check=True).stdout
rows = [ln.split() for ln in out.strip().splitlines() if ln.strip()]
if all(len(r) == 2 for r in rows):                  # "id score" per line
    score = {int(a): int(b) for a, b in rows}
elif all(len(r) == 1 for r in rows):                # score-only: assumes node order 1..n
    score = {i: int(r[0]) for i, r in enumerate(rows, 1)}
else:
    raise SystemExit(f"unexpected C++ output, first rows: {rows[:3]}")

truth_raw = []                                      # (wt_letter or None, uniprot_pos, effect)
for ln in open(TRUTH_TSV):
    p = ln.split()
    if not p:
        continue
    tok = p[0]; a = 0
    while a < len(tok) and tok[a].isalpha(): a += 1
    b = a
    while b < len(tok) and tok[b].isdigit(): b += 1
    truth_raw.append((tok[0] if a else None, int(tok[a:b]), float(p[-1])))

if TRUTH_OFFSET == "auto":
    struct_aa = {resnum[r]: AA3.get(r.split(":")[1]) for r in node_ids}
    have = [(w, pos) for w, pos, _ in truth_raw if w]
    if not have:
        raise SystemExit("TRUTH_OFFSET='auto' needs a wild-type letter in the truth file (e.g. K295)")
    offset, hits = 0, -1
    for off in range(-40, 41):
        h_ = sum(1 for w, pos in have if struct_aa.get(pos + off) == w)
        if h_ > hits:
            offset, hits = off, h_
    print(f"detected TRUTH_OFFSET={offset}  wild-type match {hits}/{len(have)}")
    if hits < 0.9 * len(have):
        print("WARNING: weak match -- wrong chain, wrong structure, or truth not in UniProt numbering")
else:
    offset = TRUTH_OFFSET

truth = {pos + offset: eff for _, pos, eff in truth_raw}

xs, ys = [], []
for i, s in score.items():
    rn = resnum.get(orig.get(i))
    if s >= 0 and rn in truth:                      # drop -1 (inf/in-site); keep finite
        xs.append(s); ys.append(truth[rn])

rho, pval = spearmanr(xs, ys)
print(f"nodes={h.number_of_nodes()} edges={h.number_of_edges()} scored={len(xs)}")
print(f"spearman rho={rho:.3f} p={pval:.3g}")

# ============ HEURISTIC PANEL (paste at end of pipeline.py) ============
# Self-contained: defines its own metrics. Safe to paste with or without the accuracy block.
import numpy as np, random
from scipy.stats import rankdata, spearmanr

DAMAGING_PCT = 0.25    # bottom 25% of DMS scores counted as "damaging"
BURIAL_R     = 10.0    # A, sphere for atom-density burial
WCN_P        = 2       # exponent for weighted contact number

def auroc(pred, label):                       # ties -> average ranks
    r = rankdata(pred)
    npos = sum(label); nneg = len(label) - npos
    if npos == 0 or nneg == 0: return float("nan")
    spos = sum(ri for ri, l in zip(r, label) if l)
    return (spos - npos * (npos + 1) / 2) / (npos * nneg)

def partial(x, y, z):                          # spearman(x,y) controlling for z
    rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
    rxy = np.corrcoef(rx, ry)[0, 1]
    rxz = np.corrcoef(rx, rz)[0, 1]
    ryz = np.corrcoef(ry, rz)[0, 1]
    return (rxy - rxz * ryz) / (((1 - rxz ** 2) * (1 - ryz ** 2)) ** 0.5)

# --- per-residue heavy-atom centroids, in the same id space as h ---
cent = {}
for r in node_ids:
    sel = xyz[rid == r]
    if len(sel): cent[idof[r]] = sel.mean(axis=0)
ids  = sorted(cent)
C    = np.array([cent[i] for i in ids])

# 1. weighted contact number: sum 1/d^p over all other residues (smooth burial)
D    = np.linalg.norm(C[:, None, :] - C[None, :, :], axis=-1)
np.fill_diagonal(D, np.inf)
wcn  = dict(zip(ids, (1.0 / D**WCN_P).sum(axis=1)))

# 2. atom-density burial: heavy atoms within BURIAL_R of the residue centroid
bur  = dict(zip(ids, [len(t) for t in cKDTree(xyz).query_ball_point(C, r=BURIAL_R)]))

# 3. min heavy-atom distance to the active site
sxyz = np.vstack([xyz[rid == r] for r in site_res])
stree = cKDTree(sxyz)
dsite = {}
for r in node_ids:
    sel = xyz[rid == r]
    if len(sel): dsite[idof[r]] = stree.query(sel)[0].min()

# 4-7. graph measures
hops = {}
for s_ in site:
    for nd, d_ in nx.single_source_shortest_path_length(h, s_).items():
        hops[nd] = min(hops.get(nd, 1e9), d_)
far = (max(hops.values()) + 1) if hops else 1
for nd in h.nodes():                       # unreachable -> worse than the farthest
    hops.setdefault(nd, far)
btw  = nx.betweenness_centrality(h)
clo  = nx.closeness_centrality(h)
pr   = nx.pagerank(h)

# 8. random control (floor)
random.seed(0)
rnd  = {i: random.random() for i in h.nodes()}

HEUR = [
    ("min-cut",        score,              +1),
    ("degree",         dict(h.degree()),   +1),
    ("wcn",            wcn,                +1),
    ("burial(atoms)",  bur,                +1),
    ("dist-to-site",   dsite,              -1),
    ("hops-to-site",   hops,               -1),
    ("betweenness",    btw,                +1),
    ("closeness",      clo,                +1),
    ("pagerank",       pr,                 +1),
    ("RANDOM(floor)",  rnd,                +1),
]

# --- shared residue set: scored, finite, measured ---
keep = [i for i, s in score.items()
        if s >= 0 and resnum.get(orig.get(i)) in truth and i in wcn]
ty   = [truth[resnum[orig[i]]] for i in keep]
thr  = float(np.quantile(ty, DAMAGING_PCT))
lab  = [1 if t <= thr else 0 for t in ty]
degv = [h.degree(i) for i in keep]

floor = 1.96 / np.sqrt(len(keep) - 4)          # ~noise threshold for |partial| at this n

print(f"\n--- heuristic panel (n={len(keep)}, {sum(lab)} damaging) ---")
print(f"signs aligned: LARGER = BETTER for every column. chance auroc=0.500.")
print(f"|partial| > {floor:.3f} exceeds the noise floor (marked *)\n")
print(f"{'heuristic':<16}{'rho':>8}{'auroc':>8}{'partial|deg':>13}{'raw rho':>10}")
for name, dct, sign in HEUR:
    v = [float(dct.get(i, np.nan)) for i in keep]
    if any(np.isnan(v)):
        print(f"{name:<16}{'--missing--':>29}"); continue
    raw  = spearmanr(v, ty)[0]
    rho_ = -sign * raw                                  # aligned: higher = better
    au   = auroc([sign * x for x in v], lab)
    if name == "degree":
        ps = "         n/a"
    else:
        pa = -sign * partial(v, ty, degv)               # aligned the same way
        ps = f"{pa:>+11.3f}" + ("*" if abs(pa) > floor else " ")
    print(f"{name:<16}{rho_:>+8.3f}{au:>8.3f}{ps:>13}{raw:>+10.3f}")