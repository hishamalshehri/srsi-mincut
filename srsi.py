# SRSI -- one file, four modes. Everything it writes goes under CONFIG["workspace"].
#
#   python srsi.py                        resolve, then batch -- this is the normal run
#
# The resolve header prints the assay folder and the min-cut binary it found. If either
# says NOT FOUND it lists every path it tried. cpp_bin "./mincut" also matches mincut.exe.
#   python srsi.py resolve                candidates.csv -> results/manifests/*.json
#   python srsi.py batch                  -> results/json/*.json, panel.csv, summary.txt
#   python srsi.py one <manifest> <out>   a single protein (what batch spawns)
#   python srsi.py golden [manifest]      freeze a result, then diff it after every change
#
# results/
#   2SRC_out.txt  the full text heuristic panel for one protein (was OUTFILE)
#   summary.txt   run parameters, survival counts, identity range   <- read this one
#   panel.csv     every heuristic x every protein, long format
#   resolve.txt   which proteins resolved and why the rest did not
#   golden.json   the frozen regression result
#   manifests/    frozen inputs, one json per protein -- resolve writes, batch reads
#   json/         machine-readable result per protein
#   truth/        per-position truth built from the ProteinGym assay
#   cache/        downloaded structures, UniProt entries, accession lookups
#
#   The panel file is named from the `name` column of candidates.csv, so put the PDB code
#   there: a row named 2SRC gives results/2SRC_out.txt. The threshold is no longer in the
#   filename, so a second run at a different cutoff overwrites the first -- add it back
#   (f"{name}_{CONFIG['threshold']}_out.txt") if you sweep cutoffs and want to keep both.
#
# The C++ min-cut binary is separate and untouched. Resolve now freezes the biologically
# meaningful choices (structure provenance, chain, source site, ligand and residue mapping)
# into each manifest; `one` consumes those frozen inputs and performs the graph/statistics run.
#
# candidates.csv
#   name,dms_id,uniprot,structure,site,ligand,ligand_resnum,ligand_chain,chain,site_numbering
#   2SRC,SRC_HUMAN_Ahler_2019,,2SRC,,ANP,,,A,
#
#   Research-safe precedence:
#     explicit structure/path or PDB id > name when name is a PDB id > AlphaFold fallback
#     manual site > explicit ligand contact site > UniProt only for AlphaFold fallback
#   Experimental structures never silently use UniProt annotations. Supply `ligand` or
#   `site`; use ligand=auto only as an explicitly requested exploratory choice.
#   `site` defaults to UniProt numbering and is mapped by sequence alignment. Set
#   site_numbering=assay, reference, or structure when appropriate. Ligand contacts use
#   minimum heavy-atom distance, not CA distance. `ligand_resnum` disambiguates copies.
#   `chain` blank = select the chain with the best assay/reference sequence mapping.
#
# Common resolve reason codes
#   NO_ASSAY  BAD_ASSAY_COLUMNS  EMPTY_ASSAY  TRUTH_CONFLICT:n  ALL_BELOW_MIN_N:k
#   NO_STRUCTURE  EMPTY_STRUCTURE  EMPTY_TRUTH  NO_REFERENCE_SEQUENCE  NO_CHAIN
#   ALIGNMENT_MISMATCH:x  WT_MISMATCH:x  NO_SOURCE_SITE  NO_LIGAND  NO_UNIPROT
#   BAD_SITE  BAD_LIGAND_RESNUM  NO_SITE  TOO_FEW_SCORED:n
#   Failures print and continue. Sort the column and fix by frequency, not by protein.
#   The fix is usually a row in candidates.csv, not a looser threshold.
#
#   Residue mapping is detected once here and frozen into the manifest. Positions whose
#   aligned structure residue disagrees with the assay wild type are DROPPED (reported as
#   dropped=n) rather than failing the protein -- a few percent normally disagree through
#   isoform or polymorphism differences. min_wt only catches wholesale mismatch, i.e. the
#   wrong protein. Insertion-code residues are retained as distinct node IDs rather than silently mangled. n_overlap is the gate because
#   that is what `keep` uses (score >= 0 and node id in the frozen truth_map);
#   n_beyond_10A is advice only.
#
# EDIT: candidates.csv and the CONFIG block below. Result caching is fingerprinted from
# the manifest, relevant settings and C++ binary, so method/input changes force a rerun.
#
# The direct PDB graph path, heavy-atom ligand contacts, isolated child process, metadata
# propagation, cache invalidation and tier-separated summaries are covered by synthetic tests.
# Network retrieval still depends on the live RCSB, AlphaFold DB and UniProt services.
#
# NaN partials serialise as bare NaN -- json.loads accepts it, strict parsers do not.
# ================================== CONFIG ==================================
CONFIG = {
    # -- paths --
    "workspace": "Results_Final",     # everything this script writes goes under here
    "candidates": "candidates.csv",
    "struct_dir": "structures",
    "dms_dir":    "DMS_ProteinGym_substitutions",   # unzipped ProteinGym assay CSVs

    # -- resolve --
    "site_types": ("Active site", "Binding site"),
    "collapse":   "mean",        # per-position collapse of DMS_score ("mean" or "median")
    "min_n":      1,             # drop positions with fewer than this many substitutions
    "min_scored": 1,             # retry sweep: retain short/partial assays; stratify later            # truth positions present in the structure
    "min_wt":     0.90,          # exact WT fraction among aligned assay positions
    "min_map_identity": 0.90, # the structure must be the same protein, not merely a homolog
    "min_truth_coverage": 0.50, # mapped assay positions / all assay positions
    "allow_ambiguous": False,   # ties require an explicit per-row opt-in
    "require_source_role": True,# ligand/manual sites must state their biological role
    "max_alignments": 32,     # inspect tied alignments to detect ambiguous mappings
    "advise_r":   10.0,          # A, reported only; there is no distance floor in `one`
    "fetch":      True,          # allow RCSB / AFDB / UniProt network calls
    "prefer_experimental": True, # explicit/local/PDB structures are the primary tier
    "allow_fallback": False,    # research-safe default: require per-row opt-in for AF+UniProt
    "allow_afdb_fallback": True, # fallback is retained but labelled and summarised separately
    "rcsb_pdb":   "https://files.rcsb.org/download/{pdb}.pdb",
    "rcsb_cif":   "https://files.rcsb.org/download/{pdb}.cif",
    "afdb_api":   "https://alphafold.ebi.ac.uk/api/prediction/{acc}",
    "proteingym_structures_zip": "ProteinGym_AF2_structures_v1.3.zip",
    "proteingym_structures_url": "https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/ProteinGym_AF2_structures.zip",
    "allow_exploratory_site": False,  # per-row opt-in selects a structural-centroid source when no biological site maps
    "uniprot":    "https://rest.uniprot.org/uniprotkb/{acc}.json",

    # -- one (was the pipeline CONFIG block) --
    "cpp_bin":      "./mincut",
    "mincut_timeout": 3600,
    "python_mincut_fallback": True,
    "threshold":    4.5,         # A, contact distance (min heavy-atom)
    "seq_sep":      2,           # skip contacts closer than this in sequence
    "lig_cutoff":   5.0,         # A, minimum heavy-atom ligand contact distance
    "damaging_pct": 0.25,        # bottom fraction of DMS scores counted as damaging
    "burial_r":     10.0,        # A, sphere for atom-density burial
    "burial_atoms": "protein",   # "protein" = graph residues only; "all" = old behaviour
    "controls":     ["degree", "burial(atoms)", "wcn", "min-cut", "dist-to-site"],
    "wcn_p":        2,
    "floor_seeds":  1000,        # lower to ~300 when the panel is wide; cost is heuristics x controls
    "random_seeds": 20,          # RANDOM sentinel draws; reported as a mean + exceedance RATE
    "nested":       True,        # delta-R2 of adding min-cut to a model holding all CONTROLS
    "write_residues": True,      # per-residue feature CSV on EVERY protein, not just failures
    "betweenness_k": 0,          # 0 = exact; >0 = sampled pivots (faster on very large graphs)
    "head_to_head": "min-cut",   # extra block: does each heuristic survive this one, and vice versa
    "baseline_dir": "",          # ProteinGym zero_shot_substitutions_scores folder ("" = skip)
    "baselines":    [],          # [] = load every model found; else e.g. ["RSALOR","GEMME","ESM-IF1"]

    # -- batch --
    "workers":  0,              # 0 = auto (cpu_count-1). 1 = in-process, real tracebacks.
                                # Each protein already runs in its own isolated subprocess
                                # via run_one, so a Pool only changes HOW MANY run at once;
                                # crash detail still lands in that protein's own log file.
                                # Set to 1 when you are debugging a single failure.
    "timeout":  3600,
    "rerun":    False,
    "tol":      1e-6,
}
# ============================================================================

import re
import csv, faulthandler, hashlib, json, math, os, subprocess, sys, tempfile, time, traceback, urllib.request
from collections import Counter, defaultdict
from functools import partial as fpartial
from multiprocessing import Pool
from pathlib import Path

faulthandler.enable()

WS   = Path(CONFIG["workspace"])
MDIR = WS / "manifests"      # frozen inputs, one json per protein
JDIR = WS / "json"           # machine-readable result per protein
CDIR = WS / "cache"          # downloaded structures and UniProt entries
TDIR = WS / "truth"          # per-position truth built from the ProteinGym assay
# the readable per-protein panel is WS / f"{name}_out.txt" -- name it after the PDB code

METHOD_VERSION = "retry-all-proteingym-v1|dynamic-mincut-fixed|allostery-mincut-v6-wcn-control"

AA3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E",
       "GLY":"G","HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F",
       "PRO":"P","SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V"}
SKIP_LIGANDS = {"HOH","WAT","DOD","NA","CL","K","MG","CA","ZN","MN","FE","CU","NI",
                "CO","CD","BR","IOD","SO4","PO4","GOL","EDO","PEG","ACT","DMS","BME",
                "TRS","MPD"}
MODRES = {"MSE","CME","CSO","CSD","CSX","OCS","CAS","SNC","SEP","TPO","PTR",
          "KCX","LLP","MLY","M3L","HYP","PCA","ALY","CGU","FME","NEP","AGM"}

AA1_TO_3 = {v: k for k, v in AA3.items()}
# Common modified residues used when a PDB lacks an explicit MODRES record.
MOD_AA3 = {
    "MSE":"MET", "FME":"MET", "SEP":"SER", "TPO":"THR", "PTR":"TYR",
    "CSO":"CYS", "CSD":"CYS", "CSX":"CYS", "OCS":"CYS", "CME":"CYS",
    "MLY":"LYS", "M3L":"LYS", "KCX":"LYS", "HYP":"PRO", "PCA":"GLU",
    "SEC":"CYS", "PYL":"LYS",
}
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")



# ================================= RESOLVE ==================================

NETERR = []                  # most recent network failure, for the reason-code detail
UA = {"User-Agent": "srsi/1.0 (student research script; python-urllib)"}


def fetch(url, timeout):
    return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout)


def get_json(url, cache):
    if cache.exists():
        return json.loads(cache.read_text())
    if not CONFIG["fetch"]:
        NETERR.append("fetch=False and nothing cached")
        return None
    try:
        with fetch(url, 60) as r:
            body = r.read().decode()
    except Exception as e:
        NETERR.append(f"{type(e).__name__}: {e}"[:70])
        return None
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(body)
    return json.loads(body)


def _is_pdb_id(value):
    value = (value or "").strip()
    return len(value) == 4 and value[0].isdigit() and value.isalnum()


def _local_structure(token, sdir):
    """Find an explicit local structure without confusing AF models with PDB entries."""
    if not token:
        return None
    p = Path(token)
    bases = (Path.cwd(), Path(__file__).resolve().parent, sdir)
    for base in bases:
        q = p if p.is_absolute() else base / p
        if q.is_file():
            return q.resolve()
    stem = p.stem.lower()
    for q in sorted(sdir.iterdir()) if sdir.exists() else []:
        if q.is_file() and q.suffix.lower() in {".pdb", ".cif", ".mmcif"} \
           and (q.stem.lower() == stem or q.name.lower() == token.lower()):
            return q.resolve()
    return None


def _download_pdb(pdb_id, cdir):
    """Download legacy PDB when available, otherwise fall back to mmCIF."""
    pdb_id = pdb_id.upper()
    local_pdb, local_cif = cdir / f"{pdb_id}.pdb", cdir / f"{pdb_id}.cif"
    if local_pdb.exists(): return local_pdb
    if local_cif.exists(): return local_cif
    if not CONFIG["fetch"]:
        NETERR.append(f"fetch=False and {pdb_id} not cached")
        return None
    try:
        with fetch(CONFIG["rcsb_pdb"].format(pdb=pdb_id), 120) as r:
            body = r.read()
        if body.startswith((b"HEADER", b"TITLE ", b"REMARK")):
            local_pdb.parent.mkdir(parents=True, exist_ok=True)
            local_pdb.write_bytes(body)
            return local_pdb
    except Exception as e:
        NETERR.append(f"RCSB PDB {pdb_id}: {type(e).__name__}: {e}"[:90])
    try:
        with fetch(CONFIG["rcsb_cif"].format(pdb=pdb_id), 120) as r:
            body = r.read()
        if not body.lstrip().startswith(b"data_"):
            NETERR.append(f"RCSB returned non-mmCIF content for {pdb_id}")
            return None
        local_cif.parent.mkdir(parents=True, exist_ok=True)
        local_cif.write_bytes(body)
        return local_cif
    except Exception as e:
        NETERR.append(f"RCSB CIF {pdb_id}: {type(e).__name__}: {e}"[:90])
        return None

def _alphafold_structure(acc, cdir):
    local = cdir / f"AF-{acc}.pdb"
    if local.exists():
        return local
    if not CONFIG["allow_afdb_fallback"]:
        NETERR.append("AlphaFold fallback disabled")
        return None
    meta = get_json(CONFIG["afdb_api"].format(acc=acc), cdir / f"afdb-{acc}.json")
    if not meta:
        return None
    rec = meta[0] if isinstance(meta, list) and meta else meta
    url = rec.get("pdbUrl") if isinstance(rec, dict) else None
    if not url:
        NETERR.append("AFDB gave no pdbUrl; keys=" + ",".join(list(rec)[:6]))
        return None
    try:
        with fetch(url, 120) as r:
            local.write_bytes(r.read())
    except Exception as e:
        NETERR.append(f"AFDB {acc}: {type(e).__name__}: {e}"[:90])
        return None
    return local


def _proteingym_structure(name, acc, sdir, cdir):
    """Find/download ProteinGym's assay-matched AF2 structure archive.

    This is preferable to accession lookup for viral/obsolete accessions because the
    archive is keyed to the exact ProteinGym assay/reference sequence.
    """
    zip_name = CONFIG.get("proteingym_structures_zip", "ProteinGym_AF2_structures.zip")
    roots = [Path.cwd(), Path(__file__).resolve().parent, sdir, cdir]
    extract_root = cdir / "proteingym_af2"

    # Use an already downloaded archive from the project directory when available.
    archive = next((r / zip_name for r in roots if (r / zip_name).is_file()), None)
    if archive is None and CONFIG.get("fetch"):
        archive = cdir / zip_name
        if not archive.exists():
            try:
                archive.parent.mkdir(parents=True, exist_ok=True)
                with fetch(CONFIG["proteingym_structures_url"], 600) as r:
                    archive.write_bytes(r.read())
            except Exception as e:
                NETERR.append(f"ProteinGym structures: {type(e).__name__}: {e}"[:100])
                try:
                    archive.unlink(missing_ok=True)
                except Exception:
                    pass
                archive = None

    if archive and archive.exists() and not extract_root.exists():
        try:
            import zipfile
            extract_root.mkdir(parents=True, exist_ok=True)
            with zipfile.ZipFile(archive) as z:
                z.extractall(extract_root)
        except Exception as e:
            NETERR.append(f"ProteinGym structure unzip: {type(e).__name__}: {e}"[:100])

    search_roots = [extract_root, sdir / "ProteinGym_AF2_structures",
                    Path.cwd() / "ProteinGym_AF2_structures"]
    tokens = [x for x in (name, acc) if x]

    # ProteinGym structure files are commonly keyed by the protein portion of the
    # assay ID (for example NCAP_I34A1.pdb), not by the full assay ID
    # (NCAP_I34A1_Doud_2015). Add progressively shortened assay prefixes so viral,
    # obsolete and non-UniProt targets can still resolve against the official archive.
    if name:
        parts = name.split("_")
        # Remove the trailing author/year and optional assay-condition fields.
        year_i = next((i for i, p in enumerate(parts) if re.fullmatch(r"(?:19|20)\d{2}", p)), None)
        if year_i is not None and year_i >= 2:
            protein_parts = parts[:max(1, year_i - 1)]
            for k in range(len(protein_parts), 0, -1):
                tokens.append("_".join(protein_parts[:k]))
        # Most ProteinGym IDs use GENE_ORGANISM as the archive stem.
        if len(parts) >= 2:
            tokens.append("_".join(parts[:2]))
        tokens.append(parts[0])
    tokens = list(dict.fromkeys(t for t in tokens if t))

    # Exact names first, then tolerant normalized matching.
    for root in search_roots:
        if not root.exists():
            continue
        for token in tokens:
            for ext in (".pdb", ".cif", ".mmcif"):
                for candidate in (root / f"{token}{ext}", root / f"AF-{token}{ext}"):
                    if candidate.is_file():
                        return candidate.resolve()
        wanted = {re.sub(r"[^A-Z0-9]", "", t.upper()) for t in tokens}
        for p in root.rglob("*"):
            if not p.is_file() or p.suffix.lower() not in {".pdb", ".cif", ".mmcif"}:
                continue
            norm = re.sub(r"[^A-Z0-9]", "", p.stem.upper())
            if any(w and (norm == w or norm.startswith(w) or w.startswith(norm)
                              or w in norm or norm in w) for w in wanted):
                return p.resolve()
    return None


def get_structure(cand, acc, sdir, cdir):
    """Return (path, source, pdb_id, tier).

    An explicit candidate structure is authoritative. A four-character candidate name is
    treated as a PDB id. AlphaFold is used only as a labelled fallback.
    """
    explicit = (cand.get("structure") or "").strip()
    name = (cand.get("name") or "").strip()

    local = _local_structure(explicit, sdir) if explicit else None
    if local:
        af = local.name.upper().startswith("AF-")
        return local, ("alphafold" if af else "experimental-local"), None, ("fallback" if af else "primary")

    pdb_id = explicit.upper() if _is_pdb_id(explicit) else (name.upper() if _is_pdb_id(name) else None)
    if pdb_id and CONFIG["prefer_experimental"]:
        local = _local_structure(pdb_id, sdir) or _download_pdb(pdb_id, cdir)
        if local:
            return local, "experimental-pdb", pdb_id, "primary"
        if explicit:
            return None, "experimental-pdb", pdb_id, "primary"

    # A candidate-specific local file can be used when its path/name is explicit enough.
    for token in (name, acc):
        local = _local_structure(token, sdir)
        if local:
            af = local.name.upper().startswith("AF-")
            return local, ("alphafold" if af else "experimental-local"), None, ("fallback" if af else "primary")

    local = _proteingym_structure(name, acc, sdir, cdir)
    if local:
        return local, "proteingym-af2", None, "fallback"

    local = _alphafold_structure(acc, cdir) if acc else None
    if local:
        return local, "alphafold", None, "fallback"
    return None, "none", pdb_id, "fallback"


def _element(line):
    el = line[76:78].strip().upper() if len(line) >= 78 else ""
    if not el:
        atom = line[12:16].strip()
        el = next((c.upper() for c in atom if c.isalpha()), "")
    return el


def _node_id(chain, res3, num, icode=""):
    token = f"{num}{icode.strip()}"
    return f"{chain}:{res3}:{token}"


def _parse_legacy_pdb_models(path):
    """Parse the first PDB MODEL into protein chains and all heavy-atom ligands.

    Protein residues are retained with insertion codes and file order. MODRES records and
    common modified amino acids are converted to their standard parent residue. The return
    value is ``(chains, ligands, modified_count)`` where each chain has ordered residue
    dictionaries containing node id, sequence letter, author number, insertion code, CA,
    and all heavy atoms.
    """
    lines = Path(path).read_text(errors="replace").splitlines()
    mod = {}
    for line in lines:
        if line[:6] != "MODRES" or len(line) < 27:
            continue
        try:
            res = line[12:15].strip().upper()
            chain = line[16]
            num = int(line[18:22])
            ins = line[22].strip()
            std = line[24:27].strip().upper()
        except ValueError:
            continue
        if std in AA3:
            mod[(chain, num, ins, res)] = std

    residues = defaultdict(dict)
    residue_order = defaultdict(list)
    ligands = defaultdict(list)
    all_atoms = defaultdict(list)
    modified = set()
    saw_model = False
    for line in lines:
        rec = line[:6]
        if rec == "MODEL ":
            if saw_model:
                break
            saw_model = True
            continue
        if rec == "ENDMDL" and saw_model:
            break
        if rec not in ("ATOM  ", "HETATM") or len(line) < 54:
            continue
        if line[16] not in (" ", "A") or _element(line) in {"H", "D"}:
            continue
        chain = line[21]
        res = line[17:20].strip().upper()
        try:
            num = int(line[22:26])
            ins = line[26].strip()
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        std = res if res in AA3 else mod.get((chain, num, ins, res), MOD_AA3.get(res))
        if std in AA3:
            key = (num, ins)
            if key not in residues[chain]:
                rid = _node_id(chain, std, num, ins)
                residues[chain][key] = {"rid": rid, "aa": AA3[std], "res3": std,
                                         "author_num": num, "icode": ins, "ca": None,
                                         "atoms": [], "order": len(residue_order[chain])}
                residue_order[chain].append(key)
            r = residues[chain][key]
            r["atoms"].append(xyz)
            all_atoms[chain].append((r["rid"], xyz))
            if line[12:16].strip() == "CA":
                r["ca"] = xyz
            if res != std:
                modified.add((chain, num, ins, res, std))
        else:
            key = (chain, res, num, ins)
            ligands[key].append(xyz)
            all_atoms[chain].append((_node_id(chain, res, num, ins), xyz))

    chains = {}
    for chain, by_key in residues.items():
        ordered = [by_key[k] for k in residue_order[chain] if by_key[k]["ca"] is not None]
        # Atoms from residues lacking CA are excluded because they cannot form graph nodes.
        keep = {r["rid"] for r in ordered}
        chains[chain] = {"residues": ordered,
                         "all_atoms": [(rid, xyz) for rid, xyz in all_atoms[chain]
                                       if rid in keep or rid.split(":")[1] not in AA3]}
    return chains, dict(ligands), len(modified)


def _parse_mmcif_models(path):
    """Parse the first mmCIF model using Biopython, including multi-character chain IDs."""
    from Bio.PDB import MMCIFParser
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure("structure", str(path))
    try:
        model = next(structure.get_models())
    except StopIteration:
        return {}, {}, 0
    chains, ligands, modified = {}, defaultdict(list), set()
    for chain_obj in model:
        chain = str(chain_obj.id)
        ordered, all_atoms = [], []
        order = 0
        for residue in chain_obj:
            hetflag, num, icode = residue.id
            icode = str(icode).strip()
            res = residue.resname.strip().upper()
            std = res if res in AA3 else MOD_AA3.get(res)
            atoms = []
            ca = None
            for atom in residue:
                alt = str(atom.get_altloc()).strip()
                if alt not in ("", "A"):
                    continue
                element = (getattr(atom, "element", "") or "").strip().upper()
                if element in {"H", "D"}:
                    continue
                xyz = tuple(float(x) for x in atom.coord)
                atoms.append(xyz)
                if atom.get_name().strip() == "CA":
                    ca = xyz
            if not atoms:
                continue
            if std in AA3 and ca is not None:
                rid = _node_id(chain, std, int(num), icode)
                ordered.append({"rid": rid, "aa": AA3[std], "res3": std,
                                "author_num": int(num), "icode": icode, "ca": ca,
                                "atoms": atoms, "order": order})
                all_atoms.extend((rid, xyz) for xyz in atoms)
                order += 1
                if res != std:
                    modified.add((chain, int(num), icode, res, std))
            else:
                key = (chain, res, int(num), icode)
                ligands[key].extend(atoms)
                lrid = _node_id(chain, res, int(num), icode)
                all_atoms.extend((lrid, xyz) for xyz in atoms)
        if ordered:
            chains[chain] = {"residues": ordered, "all_atoms": all_atoms}
    return chains, dict(ligands), len(modified)


def _parse_pdb_models(path):
    suffix = Path(path).suffix.lower()
    if suffix in {".cif", ".mmcif"}:
        return _parse_mmcif_models(path)
    return _parse_legacy_pdb_models(path)


def _normalise_sequence(seq):
    return "".join(c if c in STANDARD_AA else "X" for c in (seq or "").upper())


def align_sequence_to_residues(reference_seq, residues):
    """Align a full reference sequence to ordered structure residues.

    Returns a 1-based reference-position -> structure-node-id map plus diagnostics. End
    gaps are free, so domain constructs, signal-peptide removal, and terminal tags do not
    force a bad alignment. Internal insertions/deletions are represented directly rather
    than approximated by one offset.
    """
    from Bio import Align
    from itertools import islice

    target = _normalise_sequence(reference_seq)
    query = _normalise_sequence("".join(r["aa"] for r in residues))
    if not target or not query:
        return {}, {"score": float("-inf"), "identity": 0.0, "aligned": 0,
                    "ambiguous": False, "alternatives": 0}
    aligner = Align.PairwiseAligner(mode="global")
    aligner.match_score = 2.0
    aligner.mismatch_score = -1.0
    aligner.open_gap_score = -8.0
    aligner.extend_gap_score = -0.5
    aligner.open_end_gap_score = 0.0
    aligner.extend_end_gap_score = 0.0
    aligner.wildcard = "X"

    candidates = []
    seen = set()
    for aln in islice(aligner.align(target, query), CONFIG.get("max_alignments", 32)):
        mapping = {}
        exact = 0
        aligned = 0
        for (a0, a1), (b0, b1) in zip(aln.aligned[0], aln.aligned[1]):
            width = min(a1 - a0, b1 - b0)
            for k in range(width):
                rp, si = int(a0 + k + 1), int(b0 + k)
                mapping[rp] = residues[si]["rid"]
                aligned += 1
                exact += target[rp - 1] == query[si] or "X" in (target[rp - 1], query[si])
        sig = tuple(mapping.items())
        if sig in seen:
            continue
        seen.add(sig)
        candidates.append((float(aln.score), exact, aligned, mapping))
    if not candidates:
        return {}, {"score": float("-inf"), "identity": 0.0, "aligned": 0,
                    "ambiguous": False, "alternatives": 0}
    candidates.sort(key=lambda x: (x[0], x[1], x[2]), reverse=True)
    score, exact, aligned, mapping = candidates[0]
    # A mapping is ambiguous only if another top-scoring alignment assigns different nodes.
    ambiguous = any(abs(c[0] - score) < 1e-9 and c[3] != mapping for c in candidates[1:])
    return mapping, {"score": score, "identity": exact / aligned if aligned else 0.0,
                     "aligned": aligned, "ambiguous": ambiguous,
                     "alternatives": len(candidates)}


def infer_numbering_shift(truth, reference_seq):
    """Infer assay-number -> reference-sequence-index shift without a fixed search window."""
    seq = _normalise_sequence(reference_seq)
    by_aa = defaultdict(list)
    for i, aa in enumerate(seq, 1):
        by_aa[aa].append(i)
    votes = Counter()
    have = [(p, w) for p, (w, _v) in truth.items() if w]
    for p, w in have:
        for i in by_aa.get(w, []):
            votes[i - p] += 1
    if not votes:
        return 0, {"matches": 0, "in_range": 0, "second": 0, "ambiguous": True}
    ranked = []
    for shift in votes:
        in_range = sum(1 for p, _w in have if 1 <= p + shift <= len(seq))
        matches = sum(1 for p, w in have if 1 <= p + shift <= len(seq)
                      and seq[p + shift - 1] == w)
        ranked.append((matches, in_range, -abs(shift), shift))
    ranked.sort(reverse=True)
    matches, in_range, _near, shift = ranked[0]
    second = ranked[1][0] if len(ranked) > 1 else -1
    ambiguous = len(ranked) > 1 and ranked[1][:2] == ranked[0][:2]
    return shift, {"matches": matches, "in_range": in_range,
                   "second": second, "ambiguous": ambiguous}


def map_truth_by_constant_shift(truth, residues):
    """Map assay mutation coordinates directly onto a structure by WT-letter anchors.

    This is a guarded fallback for constructs and viral polyproteins where the structure
    sequence is a local domain but assay mutation numbers use precursor/polyprotein
    coordinates.  It chooses one constant shift that maximizes exact WT matches and
    returns only exact matches; it never coerces mismatching residues.
    """
    by_aa = defaultdict(list)
    for i, r in enumerate(residues, 1):
        by_aa[r["aa"]].append(i)
    votes = Counter()
    have = [(int(p), wt) for p, (wt, _effect) in truth.items() if wt]
    for p, wt in have:
        for i in by_aa.get(wt, []):
            votes[i - p] += 1
    if not votes:
        return {}, {"shift": 0, "exact": 0, "in_range": 0, "wt_fraction": 0.0,
                    "ambiguous": True, "second": 0}
    ranked = []
    for shift in votes:
        in_range = sum(1 for p, _wt in have if 1 <= p + shift <= len(residues))
        exact = sum(1 for p, wt in have if 1 <= p + shift <= len(residues)
                    and residues[p + shift - 1]["aa"] == wt)
        ranked.append((exact, in_range, -abs(shift), shift))
    ranked.sort(reverse=True)
    exact, in_range, _near, shift = ranked[0]
    second = ranked[1][0] if len(ranked) > 1 else -1
    mapping = {p: residues[p + shift - 1]["rid"] for p, wt in have
               if 1 <= p + shift <= len(residues)
               and residues[p + shift - 1]["aa"] == wt}
    return mapping, {"shift": shift, "exact": exact, "in_range": in_range,
                     "wt_fraction": exact / in_range if in_range else 0.0,
                     "ambiguous": len(ranked) > 1 and ranked[1][:2] == ranked[0][:2],
                     "second": second}



_ARCHIVE_SEQUENCE_CACHE = None

def _archive_sequence_candidates(cdir):
    """Index ProteinGym structure chains once for archive-wide sequence rescue; final all-protein sweep."""
    global _ARCHIVE_SEQUENCE_CACHE
    if _ARCHIVE_SEQUENCE_CACHE is not None:
        return _ARCHIVE_SEQUENCE_CACHE

    root = Path(cdir) / "proteingym_af2"
    out = []
    for path in sorted(root.rglob("*.pdb")):
        try:
            chains, _ligands, _modified = _parse_pdb_models(path)
        except Exception:
            continue
        for chain, data in chains.items():
            residues = data.get("residues", [])
            seq = "".join(r.get("aa", "X") for r in residues)
            seq = _normalise_sequence(seq)
            if seq:
                out.append((path.resolve(), chain, data, seq))
    _ARCHIVE_SEQUENCE_CACHE = out
    return out


def _archive_wide_sequence_rescue(reference_seq, truth, numbering_shift, cdir,
                                  current_path=None, explicit_chain=None):
    """Find the archive chain that best matches assay sequence/truth coordinates.

    A cheap 4-mer screen is followed by exact sequence alignment and mutation-anchor
    scoring. This avoids trusting stale/swapped ProteinGym structure filenames.
    """
    ref = _normalise_sequence(reference_seq)
    if not ref:
        return None

    k = 4
    ref_kmers = {ref[i:i+k] for i in range(max(0, len(ref)-k+1))
                 if "X" not in ref[i:i+k]}
    screened = []
    for path, chain, data, seq in _archive_sequence_candidates(cdir):
        if current_path and Path(path).resolve() == Path(current_path).resolve():
            continue
        if explicit_chain and chain != explicit_chain:
            continue
        if ref_kmers:
            seq_kmers = {seq[i:i+k] for i in range(max(0, len(seq)-k+1))
                         if "X" not in seq[i:i+k]}
            shared = len(ref_kmers & seq_kmers)
        else:
            shared = 0
        screened.append((shared, -abs(len(seq)-len(ref)), path, chain, data))

    screened.sort(key=lambda x: (x[0], x[1]), reverse=True)
    best = None
    for _shared, _lenfit, path, chain, data in screened[:80]:
        residues = data["residues"]
        refmap, adiag = align_sequence_to_residues(ref, residues)
        residue_by_id = {r["rid"]: r for r in residues}
        tmap, tdiag = map_truth_to_structure(
            truth, ref, numbering_shift, refmap, residue_by_id
        )
        amap, ax = map_truth_by_constant_shift(truth, residues)

        # Prefer whichever mapping recovers more exact WT-matched assay positions.
        if len(amap) > len(tmap):
            chosen_map = amap
            identity = ax["wt_fraction"]
            aligned = ax["in_range"]
            method = "archive-sequence-rescue+mutation-anchor"
            shift = ax["shift"]
            ambiguous = ax["ambiguous"]
        else:
            chosen_map = tmap
            identity = adiag["identity"]
            aligned = tdiag["aligned_truth"]
            method = "archive-sequence-rescue"
            shift = numbering_shift
            ambiguous = adiag.get("ambiguous", False)

        score = (len(chosen_map), identity, aligned, len(residues))
        if best is None or score > best[0]:
            best = (score, path, chain, data, refmap, adiag, chosen_map, tdiag,
                    method, shift, ambiguous)

    return best


def map_truth_to_structure(truth, reference_seq, numbering_shift, ref_to_rid, residue_by_id):
    mapped, exact, mismatches = {}, 0, []
    for p, (wt, _effect) in truth.items():
        refpos = p + numbering_shift
        rid = ref_to_rid.get(refpos)
        if rid is None:
            continue
        observed = residue_by_id[rid]["aa"]
        if wt is None or observed == wt:
            mapped[p] = rid
            exact += 1
        else:
            mismatches.append((p, wt, rid, observed))
    total_aligned = len(mapped) + len(mismatches)
    return mapped, {"exact": exact, "aligned_truth": total_aligned,
                    "wt_fraction": exact / total_aligned if total_aligned else 0.0,
                    "mismatches": mismatches}


def _chain_ids(spec):
    """Parse a chain specification such as ``A`` or ``A;B``."""
    import re
    return [x for x in re.split(r"[;, +]+", (spec or "").strip()) if x]


def combine_chain_data(chains, spec):
    """Combine one or more ordered protein chains into one graph component.

    This supports proteolytically processed proteins such as mature caspase-3, whose
    large and small subunits are stored as separate PDB chains but belong to one
    assay sequence. Residue IDs retain their original chain labels.
    """
    ids = _chain_ids(spec)
    if not ids:
        raise KeyError("empty chain specification")
    missing = [c for c in ids if c not in chains]
    if missing:
        raise KeyError(f"missing chains {missing}; available={sorted(chains)}")
    residues, all_atoms = [], []
    for c in ids:
        for r in chains[c]["residues"]:
            q = dict(r)
            q["order"] = len(residues)
            residues.append(q)
        all_atoms.extend(chains[c]["all_atoms"])
    return {"residues": residues, "all_atoms": all_atoms}


def chain_contact_site(residues, chains, site_chain, cutoff):
    """Protein residues contacting any heavy atom of a peptide/polymer site chain."""
    if site_chain not in chains:
        return None, f"site_chain {site_chain!r} absent; available={sorted(chains)}"
    target = [xyz for _rid, xyz in chains[site_chain]["all_atoms"]]
    if not target:
        return None, f"site_chain {site_chain!r} has no heavy atoms"
    out = []
    for r in residues:
        if any(math.dist(a, b) <= cutoff for a in r["atoms"] for b in target):
            out.append(r["rid"])
    return out, None


def ligand_candidates(ligands):
    best = {}
    for (_chain, res, _num, _ins), atoms in ligands.items():
        if res in SKIP_LIGANDS or res in AA3 or res in MODRES:
            continue
        best[res] = max(best.get(res, 0), len(atoms))
    return sorted(best.items(), key=lambda x: (-x[1], x[0]))


def ligand_contact_site(residues, ligands, ligand, ligand_resnum=None, ligand_chain=None):
    """Choose the ligand copy with the most contacts to this protein chain.

    This resolves the common case of symmetry-related copies automatically. A true tie is
    is chosen deterministically; a tied choice is recorded in mapping_warnings.
    """
    copies = [(key, xyz) for key, xyz in ligands.items()
              if key[1].upper() == ligand.upper()
              and (ligand_resnum is None or key[2] == ligand_resnum)
              and (ligand_chain is None or key[0] == ligand_chain)]
    if not copies:
        detail = ligand + (f" residue {ligand_resnum}" if ligand_resnum is not None else "")
        return None, detail, None
    cutoff = CONFIG["lig_cutoff"]
    ranked = []
    for key, lxyz in copies:
        contacts = []
        for r in residues:
            if any(math.dist(a, q) <= cutoff for a in r["atoms"] for q in lxyz):
                contacts.append(r["rid"])
        ranked.append((len(contacts), key, contacts))
    ranked.sort(key=lambda x: (-x[0], x[1]))
    tied = (len(ranked) > 1 and ranked[0][0] == ranked[1][0]
            and ranked[0][2] != ranked[1][2]
            and ligand_resnum is None and ligand_chain is None)
    n, key, contacts = ranked[0]
    return contacts, None, {"chain": key[0], "resnum": key[2], "icode": key[3],
                            "contacts": n, "ambiguous_tie": tied}

def uniprot_record(acc, cdir):
    return get_json(CONFIG["uniprot"].format(acc=acc), cdir / f"up-{acc}.json")


def uniprot_sequence(acc, cdir):
    doc = uniprot_record(acc, cdir)
    seq = ((doc or {}).get("sequence") or {}).get("value")
    return _normalise_sequence(seq) if seq else None


def uniprot_sites(acc, cdir):
    doc = uniprot_record(acc, cdir)
    if not doc:
        return None, []
    pos, seen = set(), set()
    for f in doc.get("features", []):
        t = f.get("type", "")
        seen.add(t)
        if t not in CONFIG["site_types"]:
            continue
        loc = f.get("location", {})
        a = (loc.get("start") or {}).get("value")
        b = (loc.get("end") or {}).get("value")
        if a is not None and b is not None:
            pos.update(range(int(a), int(b) + 1))
    return sorted(pos), sorted(seen)

def resolve_accession(token, cdir):
    """DMS_id prefixes are UniProt entry names (SRC_HUMAN) or bare accessions (Q59976)."""
    cache = cdir / f"acc-{token}.json"
    if cache.exists():
        return json.loads(cache.read_text()).get("accession")
    doc = get_json(CONFIG["uniprot"].format(acc=token), cdir / f"up-{token}.json")
    if doc and doc.get("primaryAccession"):
        acc = doc["primaryAccession"]
    else:
        hit = get_json(f"https://rest.uniprot.org/uniprotkb/search?query=id:{token}"
                       f"&fields=accession&format=json&size=1", cdir / f"srch-{token}.json")
        res = (hit or {}).get("results") or []
        acc = res[0].get("primaryAccession") if res else None
    if acc:
        cache.write_text(json.dumps({"token": token, "accession": acc}))
    return acc


def find_cpp():
    """Locate the min-cut binary. Windows needs the .exe suffix that ./mincut lacks."""
    here = Path(__file__).resolve().parent
    named = CONFIG["cpp_bin"]
    tried = []
    for base in dict.fromkeys((Path.cwd(), here)):
        for cand in (Path(named), base / Path(named).name, base / (Path(named).name + ".exe"),
                     base / Path(named).name.lstrip("./")):
            if cand not in tried:
                tried.append(cand)
            if cand.is_file():
                return str(cand.resolve()), tried
    from shutil import which
    w = which(Path(named).name)
    return (w, tried) if w else (None, tried)


DMS = {"dir": None, "tried": []}


def dms_path(dms_id):
    """Locate the ProteinGym assay CSV. The folder name varies (leading dot, nested one
    level deep), so search rather than demand an exact match. Cached after the first hit."""
    if DMS["dir"] is not None:
        p = DMS["dir"] / f"{dms_id}.csv"
        return p if p.exists() else None
    here = Path(__file__).resolve().parent
    named = CONFIG["dms_dir"]
    tried = []
    for base in dict.fromkeys((Path.cwd(), here)):
        for c in (base / named, base / f".{named}", base / named.lstrip("."), base):
            if c not in tried:
                tried.append(c)
            if (c / f"{dms_id}.csv").exists():
                DMS["dir"] = c
                return c / f"{dms_id}.csv"
        for depth in ("*", "*/*", "*/*/*"):                  # bounded; skips deep venv trees
            for d in base.glob(depth):
                if d.is_dir() and (d / f"{dms_id}.csv").exists():
                    DMS["dir"] = d
                    return d / f"{dms_id}.csv"
    DMS["tried"] = tried
    return None


def _clean_sequence(value):
    return "".join(c for c in (value or "").upper() if c.isalpha() or c == "*").replace("*", "")


def build_truth(dms_id, out, seq_out=None):
    """ProteinGym CSV -> collapsed truth TSV and, when available, assay WT sequence.

    A WT sequence is taken from an explicit reference-sequence column, or reconstructed
    from ``mutated_sequence`` by restoring the mutation's wild-type letter. This allows
    residue-level sequence alignment even when assay numbering differs from UniProt.
    """
    src = dms_path(dms_id)
    if src is None:
        return None, "NO_ASSAY", None
    by, conflict = {}, set()
    reference_candidates = Counter()
    with open(src, newline="") as fh:
        rd = csv.DictReader(fh)
        fields = rd.fieldnames or []
        if "mutant" not in fields or "DMS_score" not in fields:
            return None, "BAD_ASSAY_COLUMNS", None
        rows = list(rd)
    explicit_cols = [c for c in ("wildtype_sequence", "wild_type_sequence", "wt_sequence",
                                  "reference_sequence", "reference_seq") if c in fields]
    mutseq_col = next((c for c in ("mutated_sequence", "mutant_sequence") if c in fields), None)
    for row in rows:
        m, v = (row.get("mutant") or "").strip(), (row.get("DMS_score") or "").strip()
        if not m or not v or ":" in m:
            continue
        i = 1
        while i < len(m) and m[i].isdigit():
            i += 1
        if i == 1 or not m[0].isalpha():
            continue
        p = int(m[1:i])
        try:
            val = float(v)
        except ValueError:
            continue
        if p in by:
            if by[p][0] != m[0]:
                conflict.add(p)
            by[p][1].append(val)
        else:
            by[p] = (m[0], [val])

        for c in explicit_cols:
            seq = _clean_sequence(row.get(c))
            if seq:
                reference_candidates[seq] += 1
        if mutseq_col:
            seq = _clean_sequence(row.get(mutseq_col))
            mutant_aa = m[i:i+1].upper()
            if seq and 1 <= p <= len(seq):
                current = seq[p - 1]
                if current == mutant_aa or current == m[0].upper():
                    wtseq = seq[:p - 1] + m[0].upper() + seq[p:]
                    reference_candidates[wtseq] += 1
    if not by:
        return None, "EMPTY_ASSAY", None
    if conflict:
        return None, f"TRUTH_CONFLICT:{len(conflict)}", None
    keep = {p: (w, vs) for p, (w, vs) in by.items() if len(vs) >= CONFIG["min_n"]}
    if not keep:
        return None, f"ALL_BELOW_MIN_N:{CONFIG['min_n']}", None
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w") as fh:
        for p in sorted(keep):
            w, vs = keep[p]
            vs = sorted(vs)
            c = (sum(vs) / len(vs) if CONFIG["collapse"] == "mean"
                 else (vs[len(vs) // 2] if len(vs) % 2 else
                       (vs[len(vs)//2 - 1] + vs[len(vs)//2]) / 2))
            fh.write(f"{w}{p}\t{c:.6g}\n")
    seq_source = None
    if seq_out is not None:
        seq_out = Path(seq_out)
        if reference_candidates:
            seq, count = reference_candidates.most_common(1)[0]
            seq_out.write_text(f">{dms_id} reconstructed_wt support={count}\n{seq}\n")
            seq_source = "assay-csv"
        elif seq_out.exists():
            seq_out.unlink()
    return len(keep), None, seq_source


def read_fasta_sequence(path):
    p = Path(path)
    if not p.exists():
        return None
    return _normalise_sequence("".join(x.strip() for x in p.read_text().splitlines()
                                       if x.strip() and not x.startswith(">")))

def read_truth(path):
    """make_truth.py writes '<wt><pos>\\t<score>', no header."""
    out = {}
    for ln in Path(path).read_text().splitlines():
        p = ln.split()
        if not p:
            continue
        tok, i = p[0], 0
        while i < len(tok) and tok[i].isalpha():
            i += 1
        j = i
        while j < len(tok) and tok[j].isdigit():
            j += 1
        if j > i:
            out[int(tok[i:j])] = (tok[0] if i else None, float(p[-1]))
    return out


def _parse_site_positions(text):
    out = set()
    for token in text.replace(";", ",").split(","):
        token = token.strip()
        if not token:
            continue
        if "-" in token[1:]:
            a, b = token.split("-", 1)
            out.update(range(int(a), int(b) + 1))
        else:
            out.add(int(token))
    return sorted(out)


def _constant_author_offset(truth_map, residue_by_id):
    vals = {residue_by_id[rid]["author_num"] - int(p) for p, rid in truth_map.items()
            if not residue_by_id[rid]["icode"]}
    return vals.pop() if len(vals) == 1 else None


def _yes(value):
    return str(value or "").strip().lower() in {"1", "true", "yes", "y", "on"}


def cmd_resolve():
    sdir, cdir, odir = Path(CONFIG["struct_dir"]), CDIR, MDIR
    for d in (odir, cdir, TDIR, WS, sdir):
        d.mkdir(parents=True, exist_ok=True)
    rows = []

    with open(CONFIG["candidates"], newline="") as fh:
        candidates = list(csv.DictReader(fh))
    for old in odir.glob("*.json"):
        old.unlink()

    for cand in candidates:
        name, dms = cand["name"].strip(), cand["dms_id"].strip()
        tpath, seqpath = TDIR / f"{name}.tsv", TDIR / f"{name}.fasta"
        npos, err, assay_seq_source = build_truth(dms, tpath, seqpath)
        if err:
            hint = ("looked in: " + "  ".join(str(t) for t in DMS["tried"][:3])
                    if err == "NO_ASSAY" else dms)
            rows.append((name, err, hint)); continue
        truth = read_truth(tpath)
        if not truth:
            rows.append((name, "EMPTY_TRUTH", str(tpath))); continue

        assay_seq = read_fasta_sequence(seqpath)
        tok = dms.split("_")
        acc = ((cand.get("uniprot") or "").strip()
               or resolve_accession("_".join(tok[:2]), cdir)
               or resolve_accession(tok[0], cdir))
        up_seq = uniprot_sequence(acc, cdir) if acc else None
        reference_seq = assay_seq or up_seq
        reference_source = assay_seq_source or ("uniprot-proxy" if up_seq else None)
        if not reference_seq:
            rows.append((name, "NO_REFERENCE_SEQUENCE",
                         "need mutated_sequence/reference_sequence in assay or a UniProt accession")); continue
        numbering_shift, numbering = infer_numbering_shift(truth, reference_seq)

        spath, structure_source, pdb_id, tier = get_structure(cand, acc, sdir, cdir)
        if spath is None:
            rows.append((name, "NO_STRUCTURE", f"{pdb_id or acc}  " + (NETERR[-1] if NETERR else ""))); continue
        allow_fallback = CONFIG.get("allow_fallback", False) or _yes(cand.get("allow_fallback"))
        if tier == "fallback" and not allow_fallback:
            rows.append((name, "FALLBACK_REQUIRES_OPT_IN",
                         "AlphaFold+UniProt is a sensitivity analysis, not a validated primary input; "
                         "set allow_fallback=yes only after reviewing the structure and source site")); continue
        chains, ligands, modified = _parse_pdb_models(spath)
        if not chains:
            rows.append((name, "EMPTY_STRUCTURE", Path(spath).name)); continue

        explicit_chain = (cand.get("chain") or "").strip()
        site_chain = (cand.get("site_chain") or "").strip() or None
        ligand = (cand.get("ligand") or "").strip().upper()
        if ligand and ligand != "AUTO" and ligand in SKIP_LIGANDS and not _yes(cand.get("allow_nonbiological_ligand")):
            rows.append((name, "NONBIOLOGICAL_LIGAND",
                         f"{ligand} is normally solvent/ion/crystallization material; choose a biological ligand or manual site")); continue
        if ligand == "AUTO":
            rank = ligand_candidates(ligands)
            if not rank:
                rows.append((name, "NO_LIGAND", "no non-solvent ligand candidates")); continue
            ligand = rank[0][0]
        lres_text = (cand.get("ligand_resnum") or "").strip()
        lchain = (cand.get("ligand_chain") or "").strip() or None
        try:
            ligand_resnum = int(lres_text) if lres_text else None
        except ValueError:
            rows.append((name, "BAD_LIGAND_RESNUM", lres_text)); continue

        chain_rank = []
        if explicit_chain:
            try:
                chain_options = [(explicit_chain, combine_chain_data(chains, explicit_chain))]
            except KeyError as e:
                rows.append((name, "NO_CHAIN", str(e))); continue
        else:
            chain_options = list(chains.items())
        for chain, data in chain_options:
            refmap, adiag = align_sequence_to_residues(reference_seq, data["residues"])
            residue_by_id = {r["rid"]: r for r in data["residues"]}
            tmap, tdiag = map_truth_to_structure(truth, reference_seq, numbering_shift,
                                                 refmap, residue_by_id)
            lig_contacts = 0
            if ligand:
                lc, _why, _copy = ligand_contact_site(data["residues"], ligands, ligand,
                                                       ligand_resnum, lchain)
                if isinstance(lc, list):
                    lig_contacts = len(lc)
            # Deterministic final tie-break that also supports multichain labels
            # such as "A;B". The previous -ord(chain) only worked for one character.
            chain_tiebreak = tuple(-ord(c) for c in (chain or " "))
            rank_key = (len(tmap), tdiag["aligned_truth"], adiag["identity"],
                        lig_contacts, len(data["residues"]), chain_tiebreak)
            chain_rank.append((rank_key, chain, data, refmap, adiag, tmap, tdiag))
        if not chain_rank:
            rows.append((name, "NO_CHAIN", explicit_chain or "no protein chains")); continue
        chain_rank.sort(key=lambda x: x[0], reverse=True)
        _rk, chain, data, refmap, adiag, truth_map, tdiag = chain_rank[0]

        # Last-resort archive-wide rescue for mislabeled/swapped viral or construct
        # structures. Only replace the filename-selected structure when the rescue
        # recovers materially more exact assay residues.
        if adiag["identity"] < CONFIG["min_map_identity"] or len(truth_map) < CONFIG["min_scored"]:
            rescue = _archive_wide_sequence_rescue(
                reference_seq, truth, numbering_shift, cdir,
                current_path=spath, explicit_chain=explicit_chain or None
            )
            if rescue is not None:
                (_rscore, rpath, rchain, rdata, rrefmap, radiag, rtmap, rtdiag,
                 rmethod, rshift, rambiguous) = rescue
                current_score = (len(truth_map), adiag["identity"], tdiag["aligned_truth"])
                rescued_score = (len(rtmap), radiag["identity"], rtdiag["aligned_truth"])
                if rescued_score > current_score:
                    spath = rpath
                    structure_source = "proteingym-af2-sequence-rescue"
                    chain, data = rchain, rdata
                    refmap, adiag, truth_map, tdiag = rrefmap, radiag, rtmap, rtdiag
                    numbering_shift = rshift
                    numbering = {"matches": len(rtmap),
                                 "in_range": rtdiag["aligned_truth"],
                                 "second": 0,
                                 "ambiguous": rambiguous}
                    mapping_method = rmethod
                    chain_rank = [((_rscore[0], _rscore[2], _rscore[1], 0,
                                    len(rdata["residues"]),
                                    tuple(-ord(c) for c in (rchain or " "))),
                                   rchain, rdata, rrefmap, radiag, rtmap, rtdiag)]
        chain_ambiguous = len(chain_rank) > 1 and chain_rank[1][0][:4] == chain_rank[0][0][:4]
        residues = data["residues"]
        residue_by_id = {r["rid"]: r for r in residues}
        mapping_method = locals().get("mapping_method", "sequence-alignment")

        # Construct/polyprotein fallback: when full-sequence alignment cannot explain the
        # assayed coordinates, infer a single numbering shift from exact WT mutation
        # anchors. Re-rank all chains by exact anchored mutations.
        if adiag["identity"] < CONFIG["min_map_identity"] or len(truth_map) < CONFIG["min_scored"]:
            anchor_rank = []
            for achain, adata in chain_options:
                amap, ax = map_truth_by_constant_shift(truth, adata["residues"])
                anchor_rank.append(((len(amap), ax["wt_fraction"], ax["in_range"],
                                     len(adata["residues"]), tuple(-ord(c) for c in (achain or " "))),
                                    achain, adata, amap, ax))
            anchor_rank.sort(key=lambda x: x[0], reverse=True)
            if anchor_rank:
                _ak, achain, adata, amap, ax = anchor_rank[0]
                # Require meaningful support, except for genuinely tiny targeted assays.
                need = min(10, max(3, len(truth) // 20))
                if len(amap) >= need and ax["wt_fraction"] >= CONFIG["min_wt"]:
                    chain, data, truth_map = achain, adata, amap
                    residues = data["residues"]
                    residue_by_id = {r["rid"]: r for r in residues}
                    tdiag = {"exact": len(amap), "aligned_truth": ax["in_range"],
                             "wt_fraction": ax["wt_fraction"], "mismatches": []}
                    adiag = dict(adiag)
                    adiag["identity"] = ax["wt_fraction"]
                    adiag["aligned"] = ax["in_range"]
                    adiag["ambiguous"] = ax["ambiguous"]
                    numbering_shift = ax["shift"]
                    numbering = {"matches": len(amap), "in_range": ax["in_range"],
                                 "second": ax["second"], "ambiguous": ax["ambiguous"]}
                    mapping_method = "mutation-anchor-constant-shift"

        allow_ambiguous = CONFIG.get("allow_ambiguous", False) or _yes(cand.get("allow_ambiguous"))
        if chain_ambiguous and not explicit_chain and not allow_ambiguous:
            tied = ",".join(x[1] for x in chain_rank[:4] if x[0][:4] == chain_rank[0][0][:4])
            rows.append((name, "AMBIGUOUS_CHAIN",
                         f"equally supported chains: {tied}; set chain= explicitly")); continue
        if (adiag.get("ambiguous") or numbering.get("ambiguous")) and not allow_ambiguous:
            rows.append((name, "AMBIGUOUS_MAPPING",
                         "multiple sequence/numbering mappings fit equally well; inspect and set chain/site numbering explicitly")); continue

        if adiag["identity"] < CONFIG["min_map_identity"]:
            rows.append((name, f"ALIGNMENT_MISMATCH:{adiag['identity']:.3f}",
                         f"chain={chain} aligned={adiag['aligned']} reference={reference_source}")); continue
        if tdiag["aligned_truth"] and tdiag["wt_fraction"] < CONFIG["min_wt"]:
            rows.append((name, f"WT_MISMATCH:{tdiag['wt_fraction']:.3f}",
                         f"chain={chain} exact={len(truth_map)}/{tdiag['aligned_truth']}")); continue
        truth_coverage = len(truth_map) / max(1, len(truth))
        if (truth_coverage < CONFIG.get("min_truth_coverage", 0.0)
                and not _yes(cand.get("allow_partial_structure"))):
            rows.append((name, f"LOW_STRUCTURE_COVERAGE:{truth_coverage:.3f}",
                         f"mapped={len(truth_map)}/{len(truth)}; set allow_partial_structure=yes only if a domain-only analysis is intended")); continue
        if len(truth_map) < CONFIG["min_scored"]:
            rows.append((name, f"TOO_FEW_SCORED:{len(truth_map)}",
                         f"truth={len(truth)} aligned={tdiag['aligned_truth']} chain={chain}")); continue

        # UniProt mapping is separate because assay sequences can represent another isoform.
        if up_seq:
            up_map, up_diag = align_sequence_to_residues(up_seq, residues)
        else:
            up_map, up_diag = {}, {"identity": 0.0, "ambiguous": False, "aligned": 0}

        manual = (cand.get("site") or "").strip()
        site_numbering = (cand.get("site_numbering") or "uniprot").strip().lower()
        ligand_copy = None
        if manual:
            try:
                positions = _parse_site_positions(manual)
            except ValueError:
                rows.append((name, "BAD_SITE", manual)); continue
            if site_numbering == "structure":
                wanted = set(positions)
                site = [r["rid"] for r in residues if r["author_num"] in wanted]
                site_source = "manual-structure"
            elif site_numbering == "assay":
                site = [refmap[p + numbering_shift] for p in positions
                        if p + numbering_shift in refmap]
                site_source = "manual-assay"
            elif site_numbering == "reference":
                site = [refmap[p] for p in positions if p in refmap]
                site_source = "manual-reference"
            else:
                if not up_map:
                    rows.append((name, "NO_UNIPROT",
                                 "manual site defaults to UniProt numbering; set site_numbering=assay/reference/structure")); continue
                site = [up_map[p] for p in positions if p in up_map]
                site_source = "manual-uniprot"
            ligand_used = None
        elif site_chain:
            site, why = chain_contact_site(residues, chains, site_chain, CONFIG["lig_cutoff"])
            if site is None:
                rows.append((name, "NO_SITE_CHAIN", why)); continue
            if not site:
                rows.append((name, "NO_SITE", f"no selected-chain heavy atom within {CONFIG['lig_cutoff']}A of peptide chain {site_chain}")); continue
            site_source, ligand_used = f"peptide-chain:{site_chain}", None
        elif ligand:
            site, why, ligand_copy = ligand_contact_site(residues, ligands, ligand,
                                                          ligand_resnum, lchain)
            if site == "AMBIGUOUS":
                rows.append((name, "AMBIGUOUS_LIGAND", why)); continue
            if site is None:
                rows.append((name, "NO_LIGAND", why)); continue
            if not site:
                rows.append((name, "NO_SITE", f"no protein heavy atom within {CONFIG['lig_cutoff']}A of {ligand}")); continue
            if (ligand_copy and ligand_copy.get("ambiguous_tie")
                    and not (_yes(cand.get("allow_ambiguous_ligand")) or allow_ambiguous)):
                rows.append((name, "AMBIGUOUS_LIGAND_COPY",
                             "multiple ligand copies are equally plausible; set ligand_resnum= and ligand_chain=")); continue
            site_source, ligand_used = f"ligand:{ligand}", ligand
        elif tier == "fallback":
            if acc:
                positions, seen = uniprot_sites(acc, cdir)
                site = [up_map[p] for p in (positions or []) if p in up_map]
                site_source, ligand_used = "uniprot-fallback", None
            elif _yes(cand.get("allow_exploratory_site")) or CONFIG.get("allow_exploratory_site", False):
                site, site_source, ligand_used = [], "exploratory-structural-centroid", None
            else:
                rows.append((name, "NO_UNIPROT", "fallback structure needs accession or manual site")); continue
        else:
            rank = ligand_candidates(ligands)
            if _yes(cand.get("allow_exploratory_site")) or CONFIG.get("allow_exploratory_site", False):
                site, site_source, ligand_used = [], "exploratory-structural-centroid", None
            else:
                hint = "set ligand= or site="
                if rank:
                    hint += "; candidates: " + ", ".join(f"{x}({n})" for x, n in rank[:5])
                rows.append((name, "NO_SOURCE_SITE", hint)); continue
        source_role = (cand.get("source_role") or "").strip()
        site = sorted(set(site), key=lambda rid: residue_by_id[rid]["order"])
        if not site and (_yes(cand.get("allow_exploratory_site")) or CONFIG.get("allow_exploratory_site", False)):
            # Last-resort, explicitly labelled structural control. Prefer assayed residues,
            # and choose the residue nearest their CA centroid. This makes the run defined
            # without pretending that a biological ligand/site was identified.
            pool_ids = sorted(set(truth_map.values()), key=lambda rid: residue_by_id[rid]["order"])
            if not pool_ids:
                pool_ids = [r["rid"] for r in residues]
            if pool_ids:
                xyz = [residue_by_id[rid]["ca"] for rid in pool_ids]
                centroid = tuple(sum(q[k] for q in xyz) / len(xyz) for k in range(3))
                chosen = min(pool_ids, key=lambda rid: math.dist(residue_by_id[rid]["ca"], centroid))
                site = [chosen]
                site_source = "exploratory-structural-centroid"
                ligand_used = None
                if not source_role:
                    source_role = "exploratory-structural-control"
        if (CONFIG.get("require_source_role", False) and tier == "primary"
                and site_source != "uniprot-fallback" and not source_role):
            rows.append((name, "NO_SOURCE_ROLE",
                         "set source_role (for example orthosteric-substrate, orthosteric-nucleotide, catalytic-site, or allosteric-site)")); continue
        if not site:
            rows.append((name, "NO_SITE", f"{site_source} produced no mapped graph residues")); continue

        sxyz = [residue_by_id[r]["ca"] for r in site]
        far = sum(min(math.dist(residue_by_id[rid]["ca"], q) for q in sxyz) > CONFIG["advise_r"]
                  for rid in truth_map.values())
        offset = _constant_author_offset(truth_map, residue_by_id)
        warnings = []
        if mapping_method == "mutation-anchor-constant-shift": warnings.append("construct-numbering-shift")
        if numbering["ambiguous"]: warnings.append("assay-numbering-tie")
        if adiag["ambiguous"]: warnings.append("sequence-alignment-tie")
        if chain_ambiguous: warnings.append("equivalent-chain-tie")
        if up_diag.get("ambiguous"): warnings.append("uniprot-alignment-tie")
        if ligand_copy and ligand_copy.get("ambiguous_tie"):
            warnings.append("equivalent-ligand-copy-tie")
        if site_source == "exploratory-structural-centroid": warnings.append("exploratory-nonbiological-source")

        man = {"name": name, "uniprot": acc, "dms_id": dms, "n_positions": npos,
               "structure": str(spath), "structure_source": structure_source,
               "pdb_id": pdb_id, "analysis_tier": tier,
               "truth": str(tpath), "assay_sequence": str(seqpath) if assay_seq else None,
               "reference_source": reference_source, "chain": chain,
               "mapping_method": mapping_method, "assay_numbering_shift": numbering_shift,
               "offset": offset, "truth_map": {str(p): rid for p, rid in truth_map.items()},
               "mapping_identity": round(adiag["identity"], 6),
               "mapping_wt_fraction": round(tdiag["wt_fraction"], 6),
               "mapping_warnings": warnings,
               "site": site, "site_source": site_source, "ligand": ligand_used,
               "site_chain": site_chain,
               "source_role": source_role or None,
               "truth_coverage": round(truth_coverage, 6),
               "ligand_copy": ligand_copy, "ligand_resnum": ligand_resnum,
               "ligand_chain": lchain, "lig_cutoff": CONFIG["lig_cutoff"],
               "n_overlap": len(truth_map), "n_beyond_10A": far,
               "wt_match": round(tdiag["wt_fraction"], 4),
               "dropped_wt": len(tdiag["mismatches"]), "modified_residues": modified,
               "log": str(WS / f"{name}_out.txt"),
               "resolved": time.strftime("%Y-%m-%dT%H:%M:%S")}
        (odir / f"{name}.json").write_text(json.dumps(man, indent=1))
        map_note = f"offset={offset}" if offset is not None else "nonconstant-map"
        warn_note = (" warnings=" + ",".join(warnings)) if warnings else ""
        rows.append((name, "OK", f"{tier} {structure_source} {site_source} chain={chain} "
                                 f"n={len(truth_map)} (>{CONFIG['advise_r']:.0f}A:{far}) "
                                 f"site={len(site)} {map_note} wt={tdiag['wt_fraction']:.3f}"
                                 + (f" dropped={len(tdiag['mismatches'])}" if tdiag["mismatches"] else "")
                                 + warn_note))

    w = max((len(r[0]) for r in rows), default=4)
    cpp, cpp_tried = find_cpp()
    cpp_note = cpp if cpp else "NOT FOUND -- tried " + "  ".join(str(t) for t in cpp_tried)
    if cpp:
        probe = "4 4\n1 2\n2 3\n3 4\n1 4\n1\n1\n"
        try:
            r = subprocess.run([cpp], input=probe, capture_output=True, text=True, timeout=60)
            if r.returncode != 0:
                cpp_note += f"  [SMOKE TEST FAILED rc={r.returncode} " \
                            f"{(r.stderr.strip().splitlines() or [''])[-1][:60]}]"
            elif not r.stdout.strip():
                cpp_note += "  [SMOKE TEST FAILED: no output on a 4-node graph]"
        except Exception as e:
            cpp_note += f"  [SMOKE TEST FAILED {type(e).__name__}: {e}]"
    rep = [f"resolve  {time.strftime('%Y-%m-%d %H:%M')}",
           f"assays: {DMS['dir'] if DMS['dir'] else 'NOT FOUND'}",
           f"mincut: {cpp_note}",
           f"method: residue-level sequence mapping; experimental+ligand primary; "
           f"AlphaFold+UniProt fallback; ligand cutoff={CONFIG['lig_cutoff']}A heavy-atom", ""]
    rep += [f"{n:<{w}}  {status:<22}  {detail}" for n, status, detail in rows]
    rep += ["", f"{sum(r[1] == 'OK' for r in rows)}/{len(rows)} resolved"]
    rep += [f"  {sum(r[1].split(':')[0] == c for r in rows):>3}  {c}"
            for c in sorted({r[1].split(':')[0] for r in rows if r[1] != 'OK'})]
    print("\n".join(rep))
    (WS / "resolve.txt").write_text("\n".join(rep) + "\n")
    print(f"\n-> {WS / 'resolve.txt'}")


# =================================== ONE ====================================
# Body below is pipeline.py with one deliberate portability change: Graphein's
# construct_graph() is not used.  On Windows, its native dependency stack can
# terminate the interpreter with 0xC0000409 before Python can raise an exception.
# We only need one node per CA residue plus the heavy-atom table, so parsing the
# fixed-width PDB records directly is smaller, deterministic, and avoids that crash.

def load_pdb_graph_data(path, chain):
    """Load one or more resolved chains while preserving residue IDs and sequence order."""
    import numpy as np
    import networkx as nx
    chains, ligands, _modified = _parse_pdb_models(path)
    try:
        data = combine_chain_data(chains, chain)
    except KeyError as e:
        raise SystemExit(f"chain specification {chain!r} invalid for {path}: {e}")
    residues = data["residues"]
    g = nx.Graph()
    g.add_nodes_from(r["rid"] for r in residues)
    seqidx = {r["rid"]: r["order"] for r in residues}
    atom_rid, atom_xyz = [], []
    for rid, xyz in data["all_atoms"]:
        atom_rid.append(rid); atom_xyz.append(xyz)
    if not atom_xyz:
        raise SystemExit(f"no heavy atoms found on chain specification {chain!r} in {path}")
    rid = np.asarray(atom_rid, dtype=object)
    xyz = np.asarray(atom_xyz, dtype=float)
    atoms = defaultdict(list)
    for j, r in enumerate(rid):
        atoms[r].append(j)
    atoms = {r: np.asarray(v, dtype=int) for r, v in atoms.items()}
    return g, rid, xyz, seqidx, atoms

_CPP_HASH = []


def _cpp_hash():
    """SHA256 of the min-cut binary, computed once per process. It was previously
    re-read and re-hashed for every protein, in both the parent and each child."""
    if not _CPP_HASH:
        cpp, _ = find_cpp()
        val = None
        if cpp and Path(cpp).is_file():
            h = hashlib.sha256()
            with open(cpp, "rb") as fh:
                for block in iter(lambda: fh.read(1 << 20), b""):
                    h.update(block)
            val = h.hexdigest()
        _CPP_HASH.append(val)
    return _CPP_HASH[0]


def analysis_fingerprint(mpath):
    """Hash every frozen input and setting that changes a result.

    This prevents `rerun=False` from reusing JSON produced by an older structure, site,
    cutoff, script method, or C++ binary.
    """
    manifest = json.loads(Path(mpath).read_text())
    relevant = {k: CONFIG[k] for k in (
        "threshold", "seq_sep", "damaging_pct", "burial_r", "burial_atoms",
        "controls", "wcn_p", "floor_seeds", "random_seeds", "nested")}
    cpp_hash = _cpp_hash()
    payload = {"method": METHOD_VERSION, "manifest": manifest,
               "config": relevant, "cpp_sha256": cpp_hash}
    return hashlib.sha256(json.dumps(payload, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def cmd_one(mpath, opath):
    import numpy as np
    import networkx as nx
    from scipy.spatial import cKDTree
    from scipy.stats import spearmanr, rankdata

    MAN = json.loads(Path(mpath).read_text())
    INPUT_HASH = analysis_fingerprint(mpath)
    PROTEIN, PATH, CHAIN = MAN["name"], MAN["structure"], MAN["chain"]
    ACTIVE_SITE, TRUTH_TSV = MAN["site"], MAN["truth"]
    TRUTH_MAP = {int(p): rid for p, rid in (MAN.get("truth_map") or {}).items()}
    CPP_BIN, tried = find_cpp()
    if CPP_BIN is None and not CONFIG.get("python_mincut_fallback", True):
        raise SystemExit("min-cut binary not found. Tried: "
                         + "  ".join(str(t) for t in tried)
                         + "   -- set CONFIG['cpp_bin'] to its full path.")
    THRESHOLD, SEQ_SEP = CONFIG["threshold"], CONFIG["seq_sep"]
    DAMAGING_PCT = CONFIG["damaging_pct"]
    BURIAL_R, BURIAL_ATOMS = CONFIG["burial_r"], CONFIG["burial_atoms"]
    CONTROLS, WCN_P, FLOOR_SEEDS = CONFIG["controls"], CONFIG["wcn_p"], CONFIG["floor_seeds"]
    BASE_DIR, BASE_KEEP, H2H = CONFIG["baseline_dir"], CONFIG["baselines"], CONFIG["head_to_head"]

    _T0 = time.perf_counter(); _TL = [_T0]

    def stage(msg):
        now = time.perf_counter()
        print(f"{msg}   [+{now - _TL[0]:.1f}s, total {now - _T0:.1f}s]", flush=True)
        _TL[0] = now

    print(f"[1/5] start {PROTEIN}  structure={PATH}", flush=True)
    print(f"tier={MAN.get('analysis_tier', 'unknown')} "
          f"structure_source={MAN.get('structure_source', 'unknown')} "
          f"site_source={MAN.get('site_source', 'unknown')} "
          f"ligand={MAN.get('ligand') or '-'}", flush=True)

    g, rid, xyz, seqidx, atoms = load_pdb_graph_data(PATH, CHAIN)
    stage(f"[2/5] graph built: {g.number_of_nodes()} nodes")
    node_ids = set(g.nodes())

    chain = CHAIN
    print(f"chain={chain}")

    tree = cKDTree(xyz)

    dropped = sorted({r for r in atoms if r not in node_ids and r.split(":")[1] in AA3})
    if dropped:
        print(f"WARNING: {len(dropped)} amino-acid residues in the PDB are NOT graph nodes "
              f"(usually altloc/insertion codes). First 5: {dropped[:5]}")

    site_res = {r for r in ACTIVE_SITE if r in node_ids}
    missing  = set(ACTIVE_SITE) - site_res
    if missing:
        raise SystemExit(f"ACTIVE_SITE ids not found as graph nodes: {sorted(missing)}")
    if not site_res:
        raise SystemExit("active site is empty")

    pairs = tree.query_pairs(THRESHOLD, output_type="ndarray")
    E = set()
    for a, b in pairs:
        ra, rb = rid[a], rid[b]
        if ra == rb or ra not in node_ids or rb not in node_ids:
            continue
        if abs(seqidx[ra] - seqidx[rb]) < SEQ_SEP:
            continue
        E.add((ra, rb) if ra < rb else (rb, ra))
    g.add_edges_from(E)

    h    = nx.convert_node_labels_to_integers(g, first_label=1, label_attribute="orig")
    orig = nx.get_node_attributes(h, "orig")
    idof = {v: k for k, v in orig.items()}
    site = sorted(idof[r] for r in site_res if r in idof)

    def python_mincut_scores(graph, site_nodes):
        """Compute the same scores as mincut.cpp using its directed node split."""
        from networkx.algorithms.flow import shortest_augmenting_path

        nn = graph.number_of_nodes()
        super_site = 2 * nn + 1
        sink = 3 * nn + 1
        site_set = set(site_nodes)
        parent = {i: (super_site if i in site_set else i) for i in graph.nodes()}
        fg = nx.DiGraph()

        def add_capacity(u, v, capacity):
            if fg.has_edge(u, v):
                fg[u][v]["capacity"] += capacity
            else:
                fg.add_edge(u, v, capacity=capacity)

        for i in graph.nodes():
            add_capacity(i + nn, i, 1)

        inf = 1_000_000_000
        for a, b in graph.edges():
            u, v = parent[a], parent[b]
            add_capacity(u, v + nn, inf)
            add_capacity(v, u + nn, inf)

        scores = {}
        for i in sorted(graph.nodes()):
            if i in site_set:
                scores[i] = -1
                continue
            value = nx.minimum_cut_value(
                fg, i, sink, capacity="capacity",
                flow_func=shortest_augmenting_path,
            )
            scores[i] = -1 if value >= inf else int(value)
        return scores

    stage(f"[3/5] contacts: {h.number_of_nodes()} nodes {h.number_of_edges()} edges, "
          f"calling {CPP_BIN or 'Python fallback'}")
    lines  = [f"{h.number_of_nodes()} {h.number_of_edges()}"]
    lines += [f"{u} {v}" for u, v in h.edges()]
    lines += [str(len(site)), " ".join(map(str, site))]
    payload = "\n".join(lines) + "\n"

    score = None
    failure = None
    if CPP_BIN is not None:
        try:
            proc = subprocess.run(
                [CPP_BIN], input=payload, capture_output=True, text=True,
                timeout=CONFIG.get("mincut_timeout", 3600), check=False,
            )
            if proc.returncode != 0:
                failure = (f"mincut.exe exited with code {proc.returncode}; "
                           f"stderr={(proc.stderr or '<empty>')[-1000:]}")
            else:
                rows = [ln.split() for ln in proc.stdout.strip().splitlines() if ln.strip()]
                if rows and all(len(r) == 2 for r in rows):
                    score = {int(a): int(b) for a, b in rows}
                elif rows and all(len(r) == 1 for r in rows):
                    score = {i: int(r[0]) for i, r in enumerate(rows, 1)}
                else:
                    failure = f"unexpected mincut.exe output; first rows: {rows[:3]}"
                if score is not None and len(score) != h.number_of_nodes():
                    failure = (f"mincut.exe returned {len(score)} scores for "
                               f"{h.number_of_nodes()} nodes")
                    score = None
        except subprocess.TimeoutExpired:
            failure = f"mincut.exe timed out after {CONFIG.get('mincut_timeout', 3600)} seconds"
        except OSError as exc:
            failure = f"mincut.exe could not start: {exc}"

    if score is None:
        if not CONFIG.get("python_mincut_fallback", True):
            raise RuntimeError(failure or "mincut.exe unavailable")
        print(f"WARNING: {failure or 'mincut.exe unavailable'}", flush=True)
        print("WARNING: using equivalent Python node-split min-cut fallback", flush=True)
        score = python_mincut_scores(h, site)

    stage("[4/5] min-cut returned")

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

    truth_by_pos = {pos: eff for _wt, pos, eff in truth_raw}
    if TRUTH_MAP:
        truth = {rid: truth_by_pos[p] for p, rid in TRUTH_MAP.items() if p in truth_by_pos}
        offset = MAN.get("offset")
    else:
        # Backward compatibility for manifests created before residue-level mapping.
        offset = MAN.get("offset", 0)
        truth = {}
        for _wt, pos, eff in truth_raw:
            target_num = pos + offset
            for node in node_ids:
                token = node.rsplit(":", 1)[-1]
                digits = "".join(c for c in token if c in "-0123456789")
                if digits and int(digits) == target_num:
                    truth[node] = eff

    # ---------------- metrics, all keyed by integer node id ----------------
    cent  = {idof[r]: xyz[atoms[r]].mean(axis=0) for r in node_ids if r in atoms}
    ids   = sorted(cent)
    C     = np.array([cent[i] for i in ids])

    from scipy.spatial.distance import cdist
    D     = cdist(C, C)          # same values, no N*N*3 temporary
    np.fill_diagonal(D, np.inf)
    wcn   = dict(zip(ids, (1.0 / D**WCN_P).sum(axis=1)))
    bidx  = np.concatenate([atoms[r] for r in sorted(node_ids) if r in atoms])
    btree = cKDTree(xyz[bidx]) if BURIAL_ATOMS == "protein" else tree
    bur   = dict(zip(ids, [len(t) for t in btree.query_ball_point(C, r=BURIAL_R)]))
    print(f"burial atoms: {BURIAL_ATOMS} ({btree.n} of {tree.n} heavy atoms on chain)")

    stree = cKDTree(np.vstack([xyz[atoms[r]] for r in site_res if r in atoms]))
    dsite = {idof[r]: stree.query(xyz[atoms[r]])[0].min() for r in node_ids if r in atoms}

    hops = {}
    for s_ in site:
        for nd, d_ in nx.single_source_shortest_path_length(h, s_).items():
            hops[nd] = min(hops.get(nd, 1 << 30), d_)
    far = (max(hops.values()) + 1) if hops else 1
    for nd in h.nodes():
        hops.setdefault(nd, far)

    # ---------------- external ProteinGym baselines, collapsed per position ----------------
    BASE = {}
    if BASE_DIR:
        root = Path(BASE_DIR)
        srcs = []
        if (root / f"{PROTEIN}.csv").exists():
            srcs.append((None, root / f"{PROTEIN}.csv"))
        if root.is_dir():
            srcs += [(d.name, d / f"{PROTEIN}.csv") for d in sorted(root.iterdir())
                     if d.is_dir() and (d / f"{PROTEIN}.csv").exists()]
        skip = {"mutant", "mutated_sequence", "dms_score", "dms_score_bin",
                "position", "pos", "wt", "mt", "target_seq", "unnamed: 0"}
        for tag, path in srcs:
            rd = list(csv.DictReader(open(path)))
            if not rd or "mutant" not in rd[0]:
                continue
            cols = [c for c in rd[0] if c.lower().strip() not in skip]
            for c in cols:
                label = c if tag is None else (tag if len(cols) == 1 else f"{tag}:{c}")
                if BASE_KEEP and label not in BASE_KEEP:
                    continue
                acc = defaultdict(list)
                for r in rd:
                    tok = (r.get("mutant") or "").strip()
                    if not tok or ":" in tok:
                        continue
                    digits = "".join(ch for ch in tok[1:-1] if ch.isdigit())
                    try:
                        val = float(r[c])
                    except (TypeError, ValueError):
                        continue
                    if digits:
                        acc[int(digits)].append(val)
                per = {}
                for pos, vals in acc.items():
                    rid = TRUTH_MAP.get(pos)
                    if rid is not None and rid in idof:
                        per[idof[rid]] = sum(vals) / len(vals)
                if len(per) >= 10:
                    BASE[label] = per
        print(f"baselines loaded: {', '.join(sorted(BASE)) or 'none'}"
              f"  (per-position {CONFIG['collapse']} of per-variant scores)", flush=True)

    _bk = int(CONFIG.get("betweenness_k", 0) or 0)
    if _bk and _bk < h.number_of_nodes():
        # sampled pivots: an APPROXIMATION of betweenness. Leave betweenness_k=0 for the
        # reported panel; only use this for exploratory sweeps on very large graphs.
        print(f"WARNING: betweenness approximated with k={_bk} pivots (not exact)", flush=True)
        btw = nx.betweenness_centrality(h, k=_bk, seed=0)
    else:
        btw = nx.betweenness_centrality(h)
    stage("centrality: betweenness done")
    clo = nx.closeness_centrality(h)
    pr  = nx.pagerank(h)
    rnd = dict(zip(sorted(h.nodes()), np.random.default_rng(0).random(h.number_of_nodes())))

    # ---------------- per-residue feature table (written for EVERY protein) ----------------
    # Previously this ran only inside the `len(keep) < 10` branch, so the proteins that
    # actually produced a panel wrote no feature table and could not be re-scored offline.
    def write_residue_csv():
        residue_path = Path(opath).with_name(f"{PROTEIN}_residues.csv")
        fields = ["node_id", "residue_id", "is_source_site", "has_truth", "truth_score",
                  "min_cut", "degree", "cut_deficit", "relative_cut_deficit",
                  "wcn", "burial_atoms", "dist_to_site", "hops_to_site",
                  "betweenness", "closeness", "pagerank", "random_control"]
        with open(residue_path, "w", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=fields)
            wr.writeheader()
            for i in sorted(h.nodes()):
                residue_id = orig.get(i)
                degree_i = float(h.degree(i))
                mincut_i = float(score.get(i, -1))
                deficit = degree_i - mincut_i if mincut_i >= 0 else None
                rel_deficit = (deficit / degree_i) if deficit is not None and degree_i else None
                wr.writerow({
                    "node_id": i,
                    "residue_id": residue_id,
                    "is_source_site": int(i in site),
                    "has_truth": int(residue_id in truth),
                    "truth_score": truth.get(residue_id, ""),
                    "min_cut": mincut_i,
                    "degree": degree_i,
                    "cut_deficit": "" if deficit is None else deficit,
                    "relative_cut_deficit": "" if rel_deficit is None else rel_deficit,
                    "wcn": wcn.get(i, ""),
                    "burial_atoms": bur.get(i, ""),
                    "dist_to_site": dsite.get(i, ""),
                    "hops_to_site": hops.get(i, ""),
                    "betweenness": btw.get(i, ""),
                    "closeness": clo.get(i, ""),
                    "pagerank": pr.get(i, ""),
                    "random_control": rnd.get(i, ""),
                })
        return residue_path

    # ---------------- evaluation set ----------------
    keep = [i for i in sorted(score)
            if score[i] >= 0 and orig.get(i) in truth and i in wcn]
    if len(keep) < 10:
        # Always emit usable per-residue structural results, even when there are too few
        # assay-overlap residues for correlation/AUROC inference.
        residue_path = write_residue_csv()

        print(f"nodes={h.number_of_nodes()} edges={h.number_of_edges()} scored={len(keep)}")
        print(f"INSUFFICIENT_OVERLAP: only {len(keep)} scorable residues; "
              "rho/AUROC/permutation tests are not reported.")
        print(f"per-residue features -> {residue_path}")
        json.dump({"name": PROTEIN, "input_hash": INPUT_HASH,
                   "method_version": METHOD_VERSION,
                   "status": "insufficient_overlap",
                   "evaluable": False,
                   "n": len(keep), "n_damaging": None,
                   "identity": None, "rho": None, "p": None,
                   "nodes": h.number_of_nodes(), "edges": h.number_of_edges(),
                   "offset": offset, "mapping_method": MAN.get("mapping_method", "offset"),
                   "mapping_identity": MAN.get("mapping_identity"),
                   "mapping_warnings": MAN.get("mapping_warnings", []), "site": len(site),
                   "analysis_tier": MAN.get("analysis_tier", "unknown"),
                   "structure_source": MAN.get("structure_source", "unknown"),
                   "site_source": MAN.get("site_source", "unknown"),
                   "structure": MAN.get("structure"), "pdb_id": MAN.get("pdb_id"),
                   "chain": MAN.get("chain"), "ligand": MAN.get("ligand"),
                   "ligand_resnum": MAN.get("ligand_resnum"),
                   "lig_cutoff": MAN.get("lig_cutoff"),
                   "residue_features_csv": str(residue_path),
                   "heuristics": {}},
                  open(opath, "w"), indent=1)
        print("[done: insufficient overlap]", flush=True)
        return
    ty   = np.array([truth[orig[i]] for i in keep])
    lab  = (ty <= np.quantile(ty, DAMAGING_PCT)).astype(int)
    degv = np.array([h.degree(i) for i in keep], float)
    mcv  = np.array([score[i] for i in keep], float)
    dfc  = {i: float(h.degree(i) - score[i]) for i in keep}
    rdfc = {i: (h.degree(i) - score[i]) / h.degree(i) for i in keep if h.degree(i)}
    CTRL = {"degree":        degv,
            "wcn":           np.array([wcn[i] for i in keep], float),
            "burial(atoms)": np.array([bur[i] for i in keep], float),
            "min-cut":       mcv,
            "dist-to-site":  np.array([dsite[i] for i in keep], float),
            "hops-to-site":  np.array([hops[i] for i in keep], float)}
    for b, dct in BASE.items():
        v = np.array([dct.get(i, np.nan) for i in keep], float)
        if not np.isnan(v).any():
            CTRL[b] = v
    unknown = [c for c in CONTROLS if c not in CTRL]
    if unknown:
        print(f"WARNING: dropping controls not available for this protein: {unknown}")
    CONTROLS = [c for c in CONTROLS if c in CTRL]
    if not CONTROLS:
        raise SystemExit(f"no usable CONTROLS; available: {sorted(CTRL)}")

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

    def partial(x, y, z, xk=None, yk=None, zk=None):
        rx = rcache(xk, x) if xk else rankdata(x)
        ry = rcache(yk, y) if yk else rankdata(y)
        rz = rcache(zk, z) if zk else rankdata(z)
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
    rty = rankdata(ty)
    FL  = {}
    RANKC = {}

    def rcache(key, v):
        """rankdata(v) memoised -- the panel re-ranks the same vectors dozens of times."""
        if key not in RANKC:
            RANKC[key] = rankdata(v)
        return RANKC[key]

    def fastrank(X):
        """Row-wise ranks for tie-free float rows. Matches rankdata(X, axis=1) exactly
        when no row contains duplicates, which holds for ft + permuted continuous
        residuals; ~3x faster because it skips tie-averaging."""
        o = np.argsort(X, axis=1, kind="stable")
        r = np.empty(o.shape, dtype=np.int64)
        np.put_along_axis(r, o, np.arange(1, X.shape[1] + 1, dtype=np.int64)[None, :], axis=1)
        return r.astype(float)

    def flof(key, z):
        """Freedman-Lane null for one CONTROL, built ONCE and shared by every heuristic.
        The permuted-truth matrix depends only on the control, never on the heuristic,
        so the old per-(heuristic, control) rebuild was ~12x redundant. Consequence:
        every heuristic in a column now sees the SAME permutation draws, which removes
        Monte-Carlo noise between heuristics being compared in that column."""
        if key not in FL:
            rz = rankdata(z)
            ft = np.polyval(np.polyfit(rz, rty, 1), rz)
            rs = rty - ft
            if rz.std() == 0:
                FL[key] = None
            else:
                # NOT hash(): Python randomises string hashing per process, which would
                # make every floor irreproducible across runs and break `golden`.
                kseed = int(hashlib.sha256(str(key).encode()).hexdigest()[:8], 16)
                rg = np.random.default_rng([1, kseed])
                RY = fastrank(ft[None, :] + np.stack(
                    [rg.permutation(rs) for _ in range(FLOOR_SEEDS)]))
                cz = rz - rz.mean()
                sz = np.sqrt(cz @ cz)
                CY = RY - RY.mean(1, keepdims=True)
                sy = np.sqrt((CY * CY).sum(1))
                ok = sy > 0
                d  = np.where(ok, sy, 1.0)
                FL[key] = dict(rz=rz, cz=cz, sz=sz, CY=CY, d=d, ok=ok,
                               ryz=(CY @ cz) / (d * sz))
        return FL[key]

    def pfloor(v, z, key, seed=None, vkey=None):
        """Same estimator and same null as before; the heavy part is now cached per
        control, so this is a couple of dot products."""
        F = flof(key, z)
        if F is None:
            return float("nan")
        rv = rcache(vkey, v) if vkey is not None else rankdata(v)
        if rv.std() == 0:
            return float("nan")
        cx = rv - rv.mean()
        sx = np.sqrt(cx @ cx)
        rxy = (F["CY"] @ cx) / (F["d"] * sx)
        rxz = (cx @ F["cz"]) / (sx * F["sz"])
        den = np.sqrt((1 - rxz ** 2) * (1 - F["ryz"] ** 2))
        p = np.abs((rxy - rxz * F["ryz"]) / np.where(den > 0, den, np.nan))[F["ok"]]
        p = p[~np.isnan(p)]
        return float(np.quantile(p, 0.95)) if p.size else float("nan")

    NPOS = int(lab.sum()); NNEG = len(lab) - NPOS
    POS  = lab == 1

    def afloor(v, hi, vkey=None):
        """Vectorised: permute the rank vector FLOOR_SEEDS times in one array and take
        all AUROCs at once. Same Mann-Whitney statistic as the scalar loop."""
        if NPOS == 0 or NNEG == 0:
            return float("nan")
        rg = np.random.default_rng([2, hi])
        rv = rcache(vkey, v) if vkey is not None else rankdata(v)
        R  = np.stack([rg.permutation(rv) for _ in range(FLOOR_SEEDS)])
        au = (R[:, POS].sum(1) - NPOS * (NPOS + 1) / 2) / (NPOS * NNEG)
        return float(np.quantile(np.abs(au - 0.5), 0.95))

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
        # deficit = degree - min-cut >= 0. High deficit = residue sits behind a bottleneck,
        # so fewer of its contacts actually reach the site -> predicted MORE tolerant.
        ("cut-deficit",     dfc,                       "bigger"),
        ("rel-cut-deficit", rdfc,                      "bigger"),
    ]
    # ProteinGym scores are log-likelihood-style: higher = fitter -> "bigger"
    HEUR += [(b, BASE[b], "bigger") for b in sorted(BASE)]

    residue_path = write_residue_csv() if CONFIG.get("write_residues", True) else None
    if residue_path:
        print(f"per-residue features -> {residue_path}", flush=True)

    stage("[5/5] scoring panel")
    print(f"\n--- heuristic panel (n={len(keep)}, {int(lab.sum())} damaging) ---")
    print(f"'better' = which direction of rho means the heuristic is working (signed, not magnitude).")
    print(f"auroc reads the opposite way: 'smaller' rho -> auroc above 0.500; 'bigger' rho -> below.")
    print(f"floors are per-heuristic 95th pct of {FLOOR_SEEDS} permutations; * and + mark exceedance.")
    print(f"one partial column per control in CONTROLS; a heuristic is n/a in its own column.\n")

    hdr = f"{'heuristic':<16}{'better':>8}{'rho':>8}{'auroc':>9}{'a-floor':>9}"
    for c in CONTROLS:
        hdr += f"{'partial|' + c.split('(')[0]:>16}{'floor':>9}"
    print(hdr)

    RES = {}
    for hi, (name, dct, betr) in enumerate(HEUR):
        v = np.array([dct.get(i, np.nan) for i in keep], float)
        if np.isnan(v).any():
            print(f"{name:<16}{betr:>8}{'--missing--':>30}"); continue
        af   = afloor(v, hi, vkey=name)
        rho_ = spearmanr(v, ty)[0]
        au   = auroc(v, lab)
        RES[name] = {"better": betr, "rho": float(rho_), "auroc": float(au),
                     "auroc_floor": float(af)}
        row  = (f"{name:<16}{betr:>8}{rho_:>+8.3f}{au:>8.3f}"
                + ("+" if abs(au - 0.5) > af else " ") + f"{af:>9.3f}")
        for ci, c in enumerate(CONTROLS):
            if name == c:
                row += f"{'n/a':>16}{'n/a':>9}"; continue
            pa = partial(v, ty, CTRL[c], xk=name, yk="__truth__", zk=c)
            if np.isnan(pa):
                row += f"{'collinear':>16}{'n/a':>9}"; continue
            pf  = pfloor(v, CTRL[c], c, vkey=name)
            RES[name][f"partial_{c.split('(')[0]}"] = float(pa)
            RES[name][f"floor_{c.split('(')[0]}"]   = float(pf)
            row += f"{pa:>+15.3f}" + ("*" if abs(pa) > pf else " ") + f"{pf:>9.3f}"
        print(row)
        if name == "dist-to-site" and abs(au - 0.5) <= af:
            print("\nCHECK: dist-to-site is at chance. Either the active site is wrong "
                  "(check the ligand line above) or this protein has no site-proximal "
                  "sensitivity. Do not interpret the panel until this is resolved.")



    # ---------------- RANDOM sentinel, averaged over CONFIG["random_seeds"] draws ----------------
    # A single draw is far too noisy at small n to act as a validity check: on the previous
    # run a lone seed produced |rho| up to 0.505 on n=26 assays. Exceedance is now a RATE
    # over NSEED draws and should sit near 0.05 by construction of the 95th-pct floor.
    NSEED = int(CONFIG.get("random_seeds", 20))
    rgs = np.random.default_rng(12345)
    acc = {"rho": [], "auroc": [], "auroc_floor": [], "auroc_exc": []}
    for c in CONTROLS:
        acc[f"partial_{c}"] = []; acc[f"floor_{c}"] = []; acc[f"exc_{c}"] = []
    for sd in range(NSEED):
        v = rgs.random(len(keep))
        RANKC.pop(f"__rand{sd}__", None)
        af = afloor(v, 900 + sd, vkey=f"__rand{sd}__")
        au = auroc(v, lab)
        acc["rho"].append(spearmanr(v, ty)[0])
        acc["auroc"].append(au); acc["auroc_floor"].append(af)
        acc["auroc_exc"].append(abs(au - 0.5) > af)
        for c in CONTROLS:
            pa = partial(v, ty, CTRL[c], xk=f"__rand{sd}__", yk="__truth__", zk=c)
            if np.isnan(pa):
                continue
            pf = pfloor(v, CTRL[c], c, vkey=f"__rand{sd}__")
            acc[f"partial_{c}"].append(pa); acc[f"floor_{c}"].append(pf)
            acc[f"exc_{c}"].append(abs(pa) > pf)
    rname = f"RANDOM({NSEED} seeds)"
    def mean(k):
        return float(np.nanmean(acc[k])) if len(acc[k]) else float("nan")

    def rate(k):
        return float(np.mean(acc[k])) if len(acc[k]) else float("nan")
    RES[rname] = {"better": "n/a", "rho": mean("rho"), "auroc": mean("auroc"),
                  "auroc_floor": mean("auroc_floor"),
                  "auroc_exceed_rate": rate("auroc_exc"), "seeds": NSEED}
    row = (f"{rname:<16}{'n/a':>8}{mean('rho'):>+8.3f}{mean('auroc'):>8.3f}"
           + ("+" if rate("auroc_exc") > 0.10 else " ") + f"{mean('auroc_floor'):>9.3f}")
    for c in CONTROLS:
        k = c.split("(")[0]
        RES[rname][f"partial_{k}"] = mean(f"partial_{c}")
        RES[rname][f"floor_{k}"] = mean(f"floor_{c}")
        RES[rname][f"exceed_rate_{k}"] = rate(f"exc_{c}")
        row += f"{mean(f'partial_{c}'):>+15.3f}" + ("*" if rate(f"exc_{c}") > 0.10 else " ") \
               + f"{mean(f'floor_{c}'):>9.3f}"
    print(row)
    print(f"  RANDOM exceedance rates over {NSEED} seeds -- expect ~0.05; "
          f"auroc {rate('auroc_exc'):.2f}, "
          + ", ".join(f"{c.split('(')[0]} {rate(f'exc_{c}'):.2f}" for c in CONTROLS)
          + "   (* marks a rate above 0.10, i.e. a suspect run)")

    # ---------------- nested test: what does min-cut add to the FULL control model? ----------------
    # Pairwise partials cannot answer this: they only ever condition on one control at a
    # time. Here the baseline holds every CONTROL at once and min-cut is added on top;
    # the null permutes min-cut only, leaving the baseline fit intact.
    NESTED = None
    if CONFIG.get("nested", True) and "min-cut" in CTRL:
        base_cols = [c for c in CONTROLS if c != "min-cut"]
        if base_cols:
            ry_ = rankdata(ty); ry_ = ry_ - ry_.mean()
            X0 = np.c_[np.ones(len(keep)),
                       np.column_stack([rankdata(CTRL[c]) - rankdata(CTRL[c]).mean()
                                        for c in base_cols])]
            t_ = rankdata(CTRL["min-cut"]); t_ = t_ - t_.mean()
            sst = float(ry_ @ ry_)
        if base_cols and sst > 0:
            r0 = ry_ - X0 @ np.linalg.lstsq(X0, ry_, rcond=None)[0]
            X1 = np.c_[X0, t_]
            r1 = ry_ - X1 @ np.linalg.lstsq(X1, ry_, rcond=None)[0]
            dr2 = float((r0 @ r0 - r1 @ r1) / sst) if sst > 0 else float("nan")
            rgn = np.random.default_rng(777)
            P = np.stack([rgn.permutation(len(keep)) for _ in range(FLOOR_SEEDS)])
            TP = t_[P]
            tp_r = TP - (X0 @ np.linalg.pinv(X0) @ TP.T).T
            den_ = np.einsum("ij,ij->i", tp_r, tp_r)
            null = (tp_r @ r0) ** 2 / np.maximum(den_, 1e-12) / sst
            fl = float(np.quantile(null, 0.95))
            NESTED = {"baseline": base_cols, "target": "min-cut",
                      "r2_base": float(1 - r0 @ r0 / sst), "r2_full": float(1 - r1 @ r1 / sst),
                      "delta_r2": dr2, "delta_r2_floor": fl, "exceeds": bool(dr2 > fl)}
            print(f"\n--- nested: does min-cut add to a model already holding "
                  f"{', '.join(base_cols)}? ---")
            print(f"R2 baseline {NESTED['r2_base']:.4f} -> with min-cut {NESTED['r2_full']:.4f}   "
                  f"delta_R2 {dr2:.4f}" + ("*" if NESTED["exceeds"] else " ")
                  + f" (floor {fl:.4f}, {FLOOR_SEEDS} permutations of min-cut only)")

    H2HRES = {}
    HD = {n: (d, b) for n, d, b in HEUR}
    if H2H in HD:
        rv = np.array([HD[H2H][0].get(i, np.nan) for i in keep], float)
        sgn = {"smaller": -1, "bigger": 1}
        print(f"\n--- head-to-head vs {H2H} "
              f"(each pair conditioned on the other; * = beats its own floor) ---")
        print(f"{'heuristic':<20}{H2H + '|heur':>15}{'floor':>9}"
              f"{'heur|' + H2H:>15}{'floor':>9}   verdict")
        for hi, (name, dct, betr) in enumerate(HEUR):
            if name == H2H or np.isnan(rv).any():
                continue
            v = np.array([dct.get(i, np.nan) for i in keep], float)
            if np.isnan(v).any():
                continue
            a, b = (partial(rv, ty, v, xk=H2H, yk="__truth__", zk=name),
                    partial(v, ty, rv, xk=name, yk="__truth__", zk=H2H))
            if np.isnan(a) or np.isnan(b):
                print(f"{name:<20}{'collinear':>15}{'':>9}{'collinear':>15}"); continue
            af_ = pfloor(rv, v, f"h2h:{name}", vkey=H2H)
            bf_ = pfloor(v, rv, H2H, vkey=name)
            ea = sgn.get(HD[H2H][1]); eb = sgn.get(betr)
            aw = abs(a) > af_ and (ea is None or a * ea > 0)
            bw = abs(b) > bf_ and (eb is None or b * eb > 0)
            verdict = (f"{H2H} only" if aw and not bw else
                       f"{name} only" if bw and not aw else
                       "both survive" if aw else "neither")
            H2HRES[name] = {"ref_given_heur": float(a), "ref_floor": float(af_),
                            "heur_given_ref": float(b), "heur_floor": float(bf_),
                            "ref_survives": bool(aw), "heur_survives": bool(bw)}
            print(f"{name:<20}{a:>+14.3f}" + ("*" if abs(a) > af_ else " ") + f"{af_:>9.3f}"
                  f"{b:>+14.3f}" + ("*" if abs(b) > bf_ else " ") + f"{bf_:>9.3f}"
                  f"   {verdict}")

    json.dump({"name": PROTEIN, "input_hash": INPUT_HASH,
               "method_version": METHOD_VERSION,
               "head_to_head_ref": H2H, "head_to_head": H2HRES,
               "n": len(keep), "n_damaging": int(lab.sum()),
               "identity": float(ident), "rho": float(rho), "p": float(pval),
               "nodes": h.number_of_nodes(), "edges": h.number_of_edges(),
               "offset": offset, "mapping_method": MAN.get("mapping_method", "offset"),
               "mapping_identity": MAN.get("mapping_identity"),
               "mapping_warnings": MAN.get("mapping_warnings", []), "site": len(site),
               "analysis_tier": MAN.get("analysis_tier", "unknown"),
               "structure_source": MAN.get("structure_source", "unknown"),
               "site_source": MAN.get("site_source", "unknown"),
               "structure": MAN.get("structure"), "pdb_id": MAN.get("pdb_id"),
               "chain": MAN.get("chain"), "ligand": MAN.get("ligand"),
               "ligand_resnum": MAN.get("ligand_resnum"),
               "lig_cutoff": MAN.get("lig_cutoff"),
               "residue_features_csv": (str(residue_path) if residue_path else None),
               "nested": NESTED, "heuristics": RES},
              open(opath, "w"), indent=1)
    stage("[done]")


# ================================== BATCH ===================================

def run_one(mpath):
    """One isolated child per protein. Its stdout+stderr go directly to the protein's log
    file, so even a native crash (Windows 0xC0000409) leaves everything written so far."""
    name = mpath.stem
    out = JDIR / f"{name}.json"
    expected_hash = analysis_fingerprint(mpath)
    if out.exists() and not CONFIG["rerun"]:
        try:
            old = json.loads(out.read_text())
            if old.get("input_hash") == expected_hash:
                return name, "CACHED", ""
        except Exception:
            pass
    log = Path(json.loads(mpath.read_text())["log"])
    log.parent.mkdir(parents=True, exist_ok=True)
    cmd = [sys.executable, "-X", "faulthandler", "-u",
           str(Path(__file__).resolve()), "one", str(mpath), str(out)]
    try:
        with open(log, "w") as fh:
            p = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT,
                               timeout=CONFIG["timeout"])
    except subprocess.TimeoutExpired:
        return name, "TIMEOUT", f"{CONFIG['timeout']}s"
    tail = [q for q in log.read_text(errors="replace").splitlines() if q.strip()]
    if p.returncode != 0:
        where = next((q for q in reversed(tail) if q.startswith("[")), "never started")
        noise = ("Extension modules", "Current thread", "Stack (most recent")
        why = next((q.strip() for q in reversed(tail)
                    if not q.startswith(noise) and not q.startswith("[")), "")
        fatal = next((q.strip() for q in tail
                      if "Fatal Python error" in q or "fatal exception" in q), "")
        return name, "CRASH", f"rc={p.returncode} died after {where} | {fatal or why}"[:160]
    if not out.exists():
        return name, "NO_OUTPUT", tail[-1][:90] if tail else str(log)
    return name, "OK", ""


def cmd_batch():
    mans = sorted(MDIR.glob("*.json"))
    JDIR.mkdir(parents=True, exist_ok=True)
    nw = CONFIG["workers"] or max(1, (os.cpu_count() or 2) - 1)
    print(f"workers={nw}", flush=True)
    if nw > 1:
        with Pool(nw) as pool:
            rows = pool.map(run_one, mans)
    else:
        rows = []
        for m in mans:
            r = run_one(m)
            rows.append(r)
            print(f"  {r[0]:<8} {r[1]:<10} {r[2]}", file=sys.stderr)

    w = max((len(r[0]) for r in rows), default=4)
    ok = [n for n, s, _ in rows if s in ("OK", "CACHED")]
    rep = [f"batch  {time.strftime('%Y-%m-%d %H:%M')}",
           f"threshold={CONFIG['threshold']}A seq_sep={CONFIG['seq_sep']} "
           f"damaging_pct={CONFIG['damaging_pct']} burial_r={CONFIG['burial_r']}A "
           f"controls={CONFIG['controls']} floor_seeds={CONFIG['floor_seeds']}", ""]
    rep += [f"{n:<{w}}  {s:<12}  {d}" for n, s, d in rows]
    rep += ["", f"{len(ok)}/{len(rows)} ran"]
    rep += [f"  {sum(s == c for _, s, _ in rows):>3}  {c}"
            for c in sorted({s for _, s, _ in rows if s not in ("OK", "CACHED")})]

    docs = [json.loads((JDIR / f"{n}.json").read_text()) for n in ok]
    if not docs:
        print("\n".join(rep))
        (WS / "summary.txt").write_text("\n".join(rep) + "\n")
        return

    keys = sorted({k for d in docs for k in d.get("heuristics", {})})
    cols = sorted({c for d in docs for h in d["heuristics"].values() for c in h})
    meta_cols = ["analysis_tier", "structure_source", "site_source", "source_role", "pdb_id",
                 "chain", "ligand", "ligand_resnum", "lig_cutoff",
                 "mapping_method", "mapping_identity", "offset"]
    with open(WS / "panel.csv", "w", newline="") as fh:
        out = csv.writer(fh)
        out.writerow(["protein", "n", *meta_cols, "heuristic", *cols])
        for d in docs:
            for k in keys:
                hh = d["heuristics"].get(k, {})
                out.writerow([d["name"], d.get("n", ""),
                              *(d.get(c, "") if d.get(c) is not None else "" for c in meta_cols),
                              k, *(hh.get(c, "") for c in cols)])

    tiers = sorted({d.get("analysis_tier", "unknown") for d in docs},
                   key=lambda x: (x != "primary", x))
    rep += ["", "analysis tiers: " + "  ".join(
        f"{t}={sum(d.get('analysis_tier', 'unknown') == t for d in docs)}" for t in tiers)]
    for tier in tiers:
        td = [d for d in docs if d.get("analysis_tier", "unknown") == tier]
        rep += ["", f"survival [{tier}] (protein is the unit, |partial| > its own floor)"]
        rep += ["  (survive = |partial| beats own floor; signed = AND points the predicted way)"]
        rep += [f"  {'heuristic':<18}{'control':<22}{'survive':>9}{'signed':>9}{'sign-ok':>9}"]
        want = {"smaller": -1, "bigger": 1}
        for k in keys:
            for c in [c for c in cols if c.startswith("partial_")]:
                f = "floor_" + c.split("_", 1)[1]
                u = [d for d in td if c in d["heuristics"].get(k, {}) and f in d["heuristics"][k]]
                if not u:
                    continue
                e = want.get(next((d["heuristics"][k].get("better") for d in u), None))
                sv = [d for d in u if abs(d["heuristics"][k][c]) > d["heuristics"][k][f]]
                sg = [d for d in sv if e is None or d["heuristics"][k][c] * e > 0]
                pct = f"{100 * len(sg) / len(sv):.0f}%" if sv else "-"
                rep.append(f"  {k:<18}{c:<22}{len(sv):>4}/{len(u):<4}{len(sg):>9}{pct:>9}")

    ref = next((d.get("head_to_head_ref") for d in docs if d.get("head_to_head")), None)
    if ref:
        hk = sorted({k for d in docs for k in d.get("head_to_head", {})})
        with open(WS / "head_to_head.csv", "w", newline="") as fh:
            hw = csv.writer(fh)
            hw.writerow(["protein", "n", "reference", "heuristic", "ref_given_heur", "ref_floor",
                         "heur_given_ref", "heur_floor", "ref_survives", "heur_survives"])
            for d in docs:
                for k, r in sorted(d.get("head_to_head", {}).items()):
                    hw.writerow([d["name"], d.get("n", ""), ref, k, r["ref_given_heur"],
                                 r["ref_floor"], r["heur_given_ref"], r["heur_floor"],
                                 int(r["ref_survives"]), int(r["heur_survives"])])
        rep += ["", f"head-to-head vs {ref} (assays where each side survives conditioning on the other)",
                f"  {'heuristic':<20}{'assays':>7}{ref + ' only':>16}{'heur only':>11}{'both':>7}{'neither':>9}"]
        for k in hk:
            u = [d["head_to_head"][k] for d in docs if k in d.get("head_to_head", {})]
            a = sum(r["ref_survives"] and not r["heur_survives"] for r in u)
            b = sum(r["heur_survives"] and not r["ref_survives"] for r in u)
            c2 = sum(r["ref_survives"] and r["heur_survives"] for r in u)
            rep.append(f"  {k:<20}{len(u):>7}{a:>16}{b:>11}{c2:>7}{len(u)-a-b-c2:>9}")

    v = sorted(d["identity"] for d in docs if d.get("identity") is not None)
    if v:
        rep += ["", f"min-cut == degree: median {v[len(v)//2]:.3f}  "
                    f"range {v[0]:.3f}-{v[-1]:.3f}  n={len(v)}"]
    rep += ["", "per-protein n: " + "  ".join(f"{d['name']}={d.get('n','?')}" for d in docs)]

    print("\n".join(rep))
    (WS / "summary.txt").write_text("\n".join(rep) + "\n")
    print(f"\n-> {WS / 'summary.txt'}   {WS / 'panel.csv'}"
          + (f"   {WS / 'head_to_head.csv'}" if ref else ""))


# ================================== GOLDEN ==================================

def flat(d, pre=""):
    out = {}
    for k, v in d.items():
        if isinstance(v, dict):
            out |= flat(v, f"{pre}{k}.")
        elif isinstance(v, list):
            out[f"{pre}{k}"] = tuple(v)
        else:
            out[f"{pre}{k}"] = v
    return out


def cmd_golden(mpath):
    gold = WS / "golden.json"
    if not gold.exists():
        cmd_one(mpath, gold)
        print(f"froze {gold} from {mpath}")
        return 0
    tmp = Path(tempfile.mkdtemp()) / "now.json"
    cmd_one(mpath, tmp)
    a, b = flat(json.loads(gold.read_text())), flat(json.loads(tmp.read_text()))

    bad = []
    for k in sorted(set(a) | set(b)):
        if k not in a:
            bad.append((k, "ADDED", "", b[k]))
        elif k not in b:
            bad.append((k, "REMOVED", a[k], ""))
        else:
            x, y = a[k], b[k]
            num = isinstance(x, (int, float)) and isinstance(y, (int, float)) and not isinstance(x, bool)
            if num and abs(x - y) > CONFIG["tol"]:
                bad.append((k, f"{y - x:+.3g}", x, y))
            elif not num and x != y:
                bad.append((k, "CHANGED", x, y))

    if not bad:
        print(f"golden OK  ({len(a)} fields match)")
        return 0
    for k, note, x, y in bad:
        print(f"{k:<40} {note:<12} {x} -> {y}")
    print(f"\n{len(bad)} field(s) drifted", file=sys.stderr)
    return 1


# ================================= DISPATCH =================================

if __name__ == "__main__":                       # the guard is required on Windows (spawn)
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    if mode in ("all", "resolve"):
        cmd_resolve()
    if mode in ("all", "batch"):
        if not sorted(MDIR.glob("*.json")):
            sys.exit(f"\nnothing to run: no manifests in {MDIR}. "
                     f"Fix the failures above in {CONFIG['candidates']} and run again.")
        print()
        cmd_batch()
    elif mode == "one" and len(sys.argv) > 3:
        cmd_one(sys.argv[2], sys.argv[3])
    elif mode == "golden":
        g = sorted(MDIR.glob("*.json"))
        if len(sys.argv) < 3 and not g:
            sys.exit("no manifests; run resolve first")
        sys.exit(cmd_golden(sys.argv[2] if len(sys.argv) > 2 else g[0]))
    elif mode not in ("all", "resolve", "batch"):
        sys.exit("usage: srsi.py [resolve | batch | one <manifest> <out> | golden [manifest]]\n"
                 "       no argument = resolve, then batch")