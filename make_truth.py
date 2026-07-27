# ProteinGym assay CSV -> truth.tsv ("<wt><pos>\t<effect>", one line per residue)
# DMS_score is already directionality-corrected by ProteinGym: higher = fitter.
import sys
import numpy as np
import pandas as pd

CSV      = "C:/Users/alshe/projects/helloworld/SRSI/.DMS_ProteinGym_substitutions/MK01_HUMAN_Brenan_2016.csv"
OUT      = "erk_truth.tsv"
COLLAPSE = "mean"      # "mean" or "median" -- both are printed so you can see if it matters
MIN_N    = 5           # drop positions with fewer than this many measured substitutions

d = pd.read_csv(CSV)
for c in ("mutant", "DMS_score"):
    if c not in d.columns:
        sys.exit(f"{CSV} has no '{c}' column -- columns are {list(d.columns)}")

n0 = len(d)
d = d[d["mutant"].notna() & d["DMS_score"].notna()]
d = d[~d["mutant"].str.contains(":", na=False)]              # single substitutions only
if d.empty:
    sys.exit("no single substitutions with a score")

d["wt"]  = d["mutant"].str[0]
pos      = d["mutant"].str.extract(r"^[A-Za-z](\d+)")[0]     # digits after the WT letter only
bad      = pos.isna()
if bad.any():
    print(f"WARNING: dropping {bad.sum()} unparseable mutants, e.g. {d.loc[bad,'mutant'].head(3).tolist()}")
d, pos = d[~bad], pos[~bad]
d["pos"] = pos.astype(int)

multi = d.groupby("pos")["wt"].nunique()
if (multi > 1).any():
    sys.exit(f"positions with conflicting WT letters: {multi[multi>1].index.tolist()[:10]}")

grp = d.groupby(["pos", "wt"])["DMS_score"]
g   = grp.agg(["mean", "median", "count"]).reset_index()

r = g[["mean", "median"]].corr(method="spearman").iloc[0, 1]
print(f"rows {n0} -> {len(d)} single substitutions -> {len(g)} positions")
print(f"substitutions per position: min={g['count'].min()} median={int(g['count'].median())} "
      f"max={g['count'].max()}")
print(f"spearman(mean, median) across positions = {r:.4f}")

thin = g[g["count"] < MIN_N]
if len(thin):
    print(f"dropping {len(thin)} positions with < {MIN_N} substitutions: {thin['pos'].tolist()[:10]}")
g = g[g["count"] >= MIN_N]
if g.empty:
    sys.exit(f"no positions survive MIN_N={MIN_N}")

g["key"] = g["wt"] + g["pos"].astype(str)
g[["key", COLLAPSE]].to_csv(OUT, sep="\t", index=False, header=False,
                            float_format="%.6g")
print(f"wrote {len(g)} residues ({COLLAPSE}) -> {OUT}")
print(f"score range {g[COLLAPSE].min():.3f} to {g[COLLAPSE].max():.3f}  "
      f"(lower = less fit = more damaging)")