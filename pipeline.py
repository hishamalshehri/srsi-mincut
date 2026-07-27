# Residue interaction network -> external C++ min-vertex-cut -> Spearman vs DMS.
#
# TO SWITCH PROTEINS: edit ONLY the CONFIG block below.
#
# C++ stdin : n m / m edge lines "u v" (1-indexed) / k / "s1 s2 ... sk"
# C++ stdout: "id score" per line, OR one score per line in node order 1..n.
#             score >= 1 cut, 0 disconnected, -1 in-site/adjacent.

# ============================ CONFIG -- EDIT THIS ============================
PROTEIN      = "4gt3"
PATH         = None            # None -> download by code, or r"C:\path\to\file.pdb"
CHAIN        = "auto"          # "auto" = largest protein chain; or e.g. "A"
LIGAND       = "auto"          # "auto" = most common non-water HETATM; or e.g. "ANP"; or None
ACTIVE_SITE  = []              # [] = derive from LIGAND; or e.g. ["A:ASP:386","A:LYS:295"]
TRUTH_TSV    = "erk_truth.tsv"
TRUTH_OFFSET = "auto"          # "auto" needs a WT letter in the truth file; else an int
CPP_BIN      = "./mincut"
THRESHOLD    = 4.5             # A, contact distance (min heavy-atom)
SEQ_SEP      = 2               # skip contacts closer than this in sequence
LIG_CUTOFF   = 5.0             # A, residue-to-ligand distance counting as active site
DAMAGING_PCT = 0.25            # bottom fraction of DMS scores counted as damaging
BURIAL_R     = 10.0            # A, sphere for atom-density burial
WCN_P        = 2               # exponent for weighted contact number
FLOOR_SEEDS  = 1000            # random draws for the empirical noise floor
OUTFILE      = f"{PROTEIN}_out.txt"
# ============================================================================

import sys, subprocess
import numpy as np
import networkx as nx
from collections import defaultdict
from scipy.spatial import cKDTree
from scipy.stats import spearmanr, rankdata
from graphein.protein.config import ProteinGraphConfig
from graphein.protein.graphs import construct_graph

sys.stdout = open(OUTFILE, "w", buffering=1)

AA3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E",
       "GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F",
       "PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
SKIP = {"HOH","WAT","DOD","NA","CL","K","MG","CA","ZN","MN","FE","CU","NI","CO",
        "CD","BR","IOD","SO4","PO4","GOL","EDO","PEG","ACT","DMS","BME","TRS","MPD"}
MODRES = {"MSE","CME","CSO","CSD","CSX","OCS","CAS","SNC","SEP","TPO","PTR",
          "KCX","LLP","MLY","M3L","HYP","PCA","ALY","CGU","FME","NEP","AGM"}

cfg = ProteinGraphConfig(granularity="CA", edge_construction_functions=[])
kw  = {"config": cfg}
kw["path" if PATH else "pdb_code"] = PATH or PROTEIN
if CHAIN != "auto":
    kw["chain_selection"] = [CHAIN]
g = construct_graph(**kw)

df = g.graph["raw_pdb_df"]
el = df["element_symbol"].fillna("").astype(str).str.strip().str.upper()
df = df[~el.isin({"H", "D"})]
node_ids = set(g.nodes())

chain = CHAIN
if chain == "auto":
    chain = df[df["residue_id"].isin(node_ids)]["chain_id"].value_counts().idxmax()
print(f"chain={chain}")

df = df[df["chain_id"] == chain]
node_ids = {r for r in node_ids if r.split(":")[0] == chain}
g = g.subgraph(node_ids).copy()
if g.number_of_nodes() == 0:
    raise SystemExit(f"no nodes on chain {chain}")

rid    = df["residue_id"].to_numpy()
xyz    = df[["x_coord", "y_coord", "z_coord"]].to_numpy(float)
resnum = dict(zip(df["residue_id"], df["residue_number"]))
tree   = cKDTree(xyz)

atoms = defaultdict(list)                       # residue_id -> row indices, built once
for j, r in enumerate(rid):
    atoms[r].append(j)
atoms = {r: np.array(v) for r, v in atoms.items()}

dropped = sorted({r for r in atoms if r not in node_ids and r.split(":")[1] in AA3})
if dropped:
    print(f"WARNING: {len(dropped)} amino-acid residues in the PDB are NOT graph nodes "
          f"(usually altloc/insertion codes). First 5: {dropped[:5]}")

if ACTIVE_SITE:
    site_res = {r for r in ACTIVE_SITE if r in node_ids}
    missing  = set(ACTIVE_SITE) - site_res
    if missing:
        raise SystemExit(f"ACTIVE_SITE ids not found as graph nodes: {sorted(missing)}")
else:
    lig = LIGAND
    if lig == "auto":
        # pick the het residue with the most heavy atoms in a SINGLE copy.
        # counting occurrences instead picks repeated modified residues (e.g. CME)
        # over a genuine one-copy cofactor (e.g. ATP).
        cand = {r: len(v) for r, v in atoms.items()
                if r not in node_ids and r.split(":")[1] not in SKIP
                and r.split(":")[1] not in AA3 and r.split(":")[1] not in MODRES}
        best = {}
        for r, k in cand.items():
            nm = r.split(":")[1]
            best[nm] = max(best.get(nm, 0), k)
        rank = sorted(best.items(), key=lambda x: -x[1])
        print(f"ligand candidates (max heavy atoms in one copy): {rank[:5]}")
        lig = rank[0][0] if rank else None
    if lig is None:
        raise SystemExit("no ligand found -- set LIGAND, or fill ACTIVE_SITE by hand")
    ligi = np.concatenate([v for r, v in atoms.items() if r.split(":")[1] == lig]) \
           if any(r.split(":")[1] == lig for r in atoms) else np.array([], int)
    if len(ligi) == 0:
        raise SystemExit(f"ligand {lig} has no atoms on chain {chain}")
    site_res = set()
    for idxs in tree.query_ball_point(xyz[ligi], r=LIG_CUTOFF):
        site_res.update(rid[j] for j in idxs if rid[j] in node_ids)
    print(f"ligand={lig}  active site ({len(site_res)}): {sorted(site_res)}")
if not site_res:
    raise SystemExit("active site is empty")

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
orig = nx.get_node_attributes(h, "orig")
idof = {v: k for k, v in orig.items()}
site = sorted(idof[r] for r in site_res if r in idof)

lines  = [f"{h.number_of_nodes()} {h.number_of_edges()}"]
lines += [f"{u} {v}" for u, v in h.edges()]
lines += [str(len(site)), " ".join(map(str, site))]
out = subprocess.run([CPP_BIN], input="\n".join(lines) + "\n",
                     capture_output=True, text=True, check=True).stdout

rows = [ln.split() for ln in out.strip().splitlines() if ln.strip()]
if not rows:
    raise SystemExit("C++ binary produced no output")
if all(len(r) == 2 for r in rows):
    score = {int(a): int(b) for a, b in rows}
elif all(len(r) == 1 for r in rows):
    score = {i: int(r[0]) for i, r in enumerate(rows, 1)}
else:
    raise SystemExit(f"unexpected C++ output, first rows: {rows[:3]}")
if len(score) != h.number_of_nodes():
    raise SystemExit(f"C++ returned {len(score)} scores for {h.number_of_nodes()} nodes")

truth_raw = []
for ln in open(TRUTH_TSV):
    p = ln.split()
    if not p:
        continue
    tok = p[0]; i0 = 0
    while i0 < len(tok) and tok[i0].isalpha(): i0 += 1
    i1 = i0
    while i1 < len(tok) and tok[i1].isdigit(): i1 += 1
    truth_raw.append((tok[0] if i0 else None, int(tok[i0:i1]), float(p[-1])))
if not truth_raw:
    raise SystemExit(f"{TRUTH_TSV} is empty")

if TRUTH_OFFSET == "auto":
    struct_aa = {resnum[r]: AA3.get(r.split(":")[1]) for r in node_ids}
    have = [(w, pos) for w, pos, _ in truth_raw if w]
    if not have:
        raise SystemExit("TRUTH_OFFSET='auto' needs a WT letter in the truth file (e.g. K295)")
    offset, hits = 0, -1
    for off in range(-40, 41):
        k_ = sum(1 for w, pos in have if struct_aa.get(pos + off) == w)
        if k_ > hits:
            offset, hits = off, k_
    print(f"detected TRUTH_OFFSET={offset}  wild-type match {hits}/{len(have)}")
    if hits < 0.9 * len(have):
        print("WARNING: weak match -- wrong chain, wrong structure, or non-UniProt numbering")
else:
    offset = TRUTH_OFFSET
truth = {pos + offset: eff for _, pos, eff in truth_raw}

# ---------------- metrics, all keyed by integer node id ----------------
cent  = {idof[r]: xyz[atoms[r]].mean(axis=0) for r in node_ids if r in atoms}
ids   = sorted(cent)
C     = np.array([cent[i] for i in ids])

D     = np.linalg.norm(C[:, None, :] - C[None, :, :], axis=-1)
np.fill_diagonal(D, np.inf)
wcn   = dict(zip(ids, (1.0 / D**WCN_P).sum(axis=1)))
bur   = dict(zip(ids, [len(t) for t in tree.query_ball_point(C, r=BURIAL_R)]))

stree = cKDTree(np.vstack([xyz[atoms[r]] for r in site_res if r in atoms]))
dsite = {idof[r]: stree.query(xyz[atoms[r]])[0].min() for r in node_ids if r in atoms}

hops = {}
for s_ in site:
    for nd, d_ in nx.single_source_shortest_path_length(h, s_).items():
        hops[nd] = min(hops.get(nd, 1 << 30), d_)
far = (max(hops.values()) + 1) if hops else 1
for nd in h.nodes():
    hops.setdefault(nd, far)

btw = nx.betweenness_centrality(h)
clo = nx.closeness_centrality(h)
pr  = nx.pagerank(h)
rnd = dict(zip(sorted(h.nodes()), np.random.default_rng(0).random(h.number_of_nodes())))

# ---------------- evaluation set ----------------
keep = [i for i in sorted(score)
        if score[i] >= 0 and resnum.get(orig.get(i)) in truth and i in wcn]
if len(keep) < 10:
    raise SystemExit(f"only {len(keep)} scorable residues -- check the truth file / offset")
ty   = np.array([truth[resnum[orig[i]]] for i in keep])
lab  = (ty <= np.quantile(ty, DAMAGING_PCT)).astype(int)
degv = np.array([h.degree(i) for i in keep], float)

rho, pval = spearmanr([score[i] for i in keep], ty)
ident = np.mean([score[i] == h.degree(i) for i in keep])
print(f"nodes={h.number_of_nodes()} edges={h.number_of_edges()} scored={len(keep)}")
print(f"spearman rho={rho:.3f} p={pval:.3g}")
print(f"min-cut == degree for {ident:.1%} of scored residues")

def auroc(pred, label):
    r = rankdata(pred)
    npos = int(label.sum()); nneg = len(label) - npos
    if npos == 0 or nneg == 0:
        return float("nan")
    return (r[label == 1].sum() - npos * (npos + 1) / 2) / (npos * nneg)

def partial(x, y, z):
    rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
    if min(rx.std(), ry.std(), rz.std()) == 0:
        return float("nan")
    rxy = np.corrcoef(rx, ry)[0, 1]
    rxz = np.corrcoef(rx, rz)[0, 1]
    ryz = np.corrcoef(ry, rz)[0, 1]
    den = ((1 - rxz**2) * (1 - ryz**2)) ** 0.5
    return float("nan") if den == 0 else (rxy - rxz * ryz) / den

# ---------------- per-heuristic empirical floors ----------------
# partial: Freedman-Lane -- permute residuals of truth on degree, keeping the
#          heuristic and degree intact (they are near-collinear; permuting the
#          heuristic instead would destroy that and give too narrow a null).
# auroc  : permute the heuristic, preserving its tie structure.
# Neither addresses spatial autocorrelation between neighbouring residues.
rg  = np.random.default_rng(1)
rty, rdeg = rankdata(ty), rankdata(degv)
_co = np.polyfit(rdeg, rty, 1)
_ft = np.polyval(_co, rdeg)
_rs = rty - _ft

def floors(v):
    rv = rankdata(v)
    p = [abs(partial(rv, rankdata(_ft + rg.permutation(_rs)), rdeg)) for _ in range(FLOOR_SEEDS)]
    a = [abs(auroc(rg.permutation(rv), lab) - 0.5) for _ in range(FLOOR_SEEDS)]
    p = [q for q in p if not np.isnan(q)]
    return (float(np.quantile(p, 0.95)) if p else float("nan"),
            float(np.quantile(a, 0.95)))

HEUR = [
    ("min-cut",       {i: score[i] for i in keep}, "smaller"),
    ("degree",        dict(h.degree()),            "smaller"),
    ("wcn",           wcn,                         "smaller"),
    ("burial(atoms)", bur,                         "smaller"),
    ("dist-to-site",  dsite,                       "bigger"),
    ("hops-to-site",  hops,                        "bigger"),
    ("betweenness",   btw,                         "smaller"),
    ("closeness",     clo,                         "smaller"),
    ("pagerank",      pr,                          "smaller"),
    ("RANDOM(1 seed)", rnd,                        "n/a"),
]

print(f"\n--- heuristic panel (n={len(keep)}, {int(lab.sum())} damaging) ---")
print(f"'better' = which direction of rho means the heuristic is working (signed, not magnitude).")
print(f"auroc reads the opposite way: 'smaller' rho -> auroc above 0.500; 'bigger' rho -> below.")
print(f"floors are per-heuristic 95th pct of {FLOOR_SEEDS} permutations; * and + mark exceedance.\n")
print(f"{'heuristic':<16}{'better':>8}{'rho':>8}{'auroc':>9}{'a-floor':>9}{'partial|deg':>13}{'p-floor':>9}")
for name, dct, betr in HEUR:
    v = np.array([dct.get(i, np.nan) for i in keep], float)
    if np.isnan(v).any():
        print(f"{name:<16}{betr:>8}{'--missing--':>30}"); continue
    pf, af = floors(v)
    rho_ = spearmanr(v, ty)[0]
    au   = auroc(v, lab)
    astr = f"{au:>8.3f}" + ("+" if abs(au - 0.5) > af else " ")
    if name == "degree":
        ps, pfs = "         n/a", "      n/a"
    else:
        pa  = partial(v, ty, degv)
        if np.isnan(pa):
            ps, pfs = "   collinear", "      n/a"
        else:
            ps  = f"{pa:>+11.3f}" + ("*" if abs(pa) > pf else " ")
            pfs = f"{pf:>9.3f}"
    print(f"{name:<16}{betr:>8}{rho_:>+8.3f}{astr:>9}{af:>9.3f}{ps:>13}{pfs:>9}")
    if name == "dist-to-site" and abs(au - 0.5) <= af:
        chk = ("\nCHECK: dist-to-site is at chance. Either the active site is wrong "
               "(check the ligand line above) or this protein has no site-proximal "
               "sensitivity. Do not interpret the panel until this is resolved.")
        print(chk)