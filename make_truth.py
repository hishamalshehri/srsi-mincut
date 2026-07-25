# ProteinGym assay CSV -> truth.tsv ("<wt><pos>\t<mean_effect>", one line per residue)
import pandas as pd
CSV = "C:/Users/alshe/Downloads/DMS_ProteinGym_substitutions/MK01_HUMAN_Brenan_2016.csv"    # <-- the assay file you unzipped
OUT = "erk_truth.tsv"

d = pd.read_csv(CSV)
d = d[~d["mutant"].str.contains(":")]            # single substitutions only
d["wt"]  = d["mutant"].str[0]                     # wild-type letter
d["pos"] = d["mutant"].str.extract(r"(\d+)").astype(int)
g = d.groupby(["pos", "wt"])["DMS_score"].mean().reset_index()   # collapse to per-residue
g["key"] = g["wt"] + g["pos"].astype(str)
g[["key", "DMS_score"]].to_csv(OUT, sep="\t", index=False, header=False)
print(f"wrote {len(g)} residues -> {OUT}")