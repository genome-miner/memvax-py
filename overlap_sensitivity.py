"""
overlap_sensitivity.py
1) BLASTs ALL validation proteins (positives and controls) against IAPred's training data.
2) Recomputes the antigenicity and full-model AUC on subsets without overlap.
Read-only: it changes no existing result.
"""
import io
import subprocess
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd
from Bio import SeqIO
from sklearn.metrics import roc_auc_score

current_dir = Path(__file__).parent
IAPRED_TRAINING_FOLDER = current_dir / "IAPred" / "IApred-training"
results_csv = current_dir / "validation" / "output" / "validation_results_scored.csv"
val_fasta = current_dir / "validation" / "output" / "validation_proteins.fasta"
output_hits_csv = current_dir / "validation" / "output" / "iapred_overlap_all_proteins.csv"
output_sens_csv = current_dir / "validation" / "output" / "iapred_overlap_sensitivity.csv"

NEAR_IDENTICAL_ID, NEAR_IDENTICAL_COV = 90.0, 80.0
SIMILAR_ID, SIMILAR_COV = 40.0, 60.0
N_BOOT, SEED = 2000, 42

for p in (IAPRED_TRAINING_FOLDER, results_csv, val_fasta):
    if not p.exists():
        raise FileNotFoundError(f"Missing: {p}")


def run(cmd, cwd):
    """Run a command inside cwd with relative file names. Show stderr on failure."""
    try:
        return subprocess.run(cmd, cwd=str(cwd), check=True, capture_output=True, text=True)
    except subprocess.CalledProcessError as error:
        raise RuntimeError(f"{cmd[0]} failed:\n{error.stderr}") from error


def read_fasta_tolerant(path):
    text = Path(path).read_text(encoding="utf-8", errors="ignore")
    lines = [line.strip() for line in text.splitlines()]
    lines = [line for line in lines if line and line[0] not in "#;!"]
    start = next((i for i, line in enumerate(lines) if line.startswith(">")), None)
    if start is None:
        return []
    return list(SeqIO.parse(io.StringIO("\n".join(lines[start:])), "fasta"))


def auc_with_ci(y, score):
    """AUC with a stratified bootstrap 95% CI. Returns (auc, 'low - high')."""
    y = np.asarray(y)
    score = np.asarray(score, dtype=float)
    pos, neg = np.where(y == 1)[0], np.where(y == 0)[0]
    if len(pos) < 2 or len(neg) < 2:
        return (roc_auc_score(y, score) if len(pos) and len(neg) else np.nan), "n/a (too few)"
    rng = np.random.default_rng(SEED)
    vals = np.empty(N_BOOT)
    for b in range(N_BOOT):
        idx = np.concatenate([rng.choice(pos, len(pos)), rng.choice(neg, len(neg))])
        vals[b] = roc_auc_score(y[idx], score[idx])
    lo, hi = np.percentile(vals, [2.5, 97.5])
    return roc_auc_score(y, score), f"{lo:.3f} - {hi:.3f}"


# ---------------- PART 1: read training data ----------------
training = []
for class_folder, label in (("antigens", "ANT"), ("non-antigens", "NON")):
    sub = IAPRED_TRAINING_FOLDER / class_folder
    if not sub.exists():
        raise FileNotFoundError(f"Folder not found: {sub}")
    for f in sorted(sub.iterdir()):
        if f.suffix.lower() in (".fasta", ".fa", ".faa"):
            for rec in read_fasta_tolerant(f):
                if len(rec.seq) == 0:
                    continue
                rec.id = f"{label}__{f.stem}__{rec.id}"
                rec.description = ""
                training.append(rec)

if not training:
    raise ValueError("No training sequences were read. Check the IApred-training folder.")
print(f"Training sequences read: {len(training)}")

# ---------------- PART 2: BLAST ALL validation proteins ----------------
df = pd.read_csv(results_csv)
needed = ["Validation_ID", "Label", "Mod1_Antigenicity", "ACS"]
missing = [c for c in needed if c not in df.columns]
if missing:
    raise KeyError(f"Missing columns in results CSV: {missing}")
if df[needed].isna().any().any():
    raise ValueError("Results CSV has empty scores. Fix these first.")

by_id = {r.id: r for r in SeqIO.parse(val_fasta, "fasta")}
queries, name_map = [], {}
for i, vid in enumerate(df["Validation_ID"]):
    if vid not in by_id:
        raise KeyError(f"{vid} is in the results CSV but not in the FASTA file")
    rec = by_id[vid]
    safe = f"Q{i:04d}"
    name_map[safe] = vid
    queries.append(type(rec)(rec.seq, id=safe, description=""))
print(f"Validation proteins to check: {len(queries)}")

with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    SeqIO.write(training, tmp / "train.fasta", "fasta")
    SeqIO.write(queries, tmp / "queries.fasta", "fasta")
    run(["makeblastdb", "-in", "train.fasta", "-dbtype", "prot", "-out", "train_db"], tmp)
    result = run(
        ["blastp", "-query", "queries.fasta", "-db", "train_db",
         "-outfmt", "6 qseqid sseqid pident length qlen evalue bitscore",
         "-evalue", "0.001"],
        tmp,
    )

cols = ["query", "best_training_hit", "identity_pct", "aln_length", "query_length", "evalue", "bitscore"]
hits = pd.DataFrame([l.split("\t") for l in result.stdout.strip().splitlines()], columns=cols)
if not hits.empty:
    for c in ["identity_pct", "aln_length", "query_length", "evalue", "bitscore"]:
        hits[c] = pd.to_numeric(hits[c])
    hits = hits.sort_values("bitscore", ascending=False).drop_duplicates("query")
    hits["coverage_pct"] = (hits["aln_length"] / hits["query_length"] * 100).clip(upper=100)
    hits["Validation_ID"] = hits["query"].map(name_map)
    hits["Training class"] = hits["best_training_hit"].str.split("__").str[0]


def classify(r):
    if r["identity_pct"] >= NEAR_IDENTICAL_ID and r["coverage_pct"] >= NEAR_IDENTICAL_COV:
        return "NEAR-IDENTICAL"
    if r["identity_pct"] >= SIMILAR_ID and r["coverage_pct"] >= SIMILAR_COV:
        return "similar (homolog)"
    return "weak match"


keep = ["Validation_ID", "Best training hit", "Training class", "Identity %", "Coverage %", "Category"]
if hits.empty:
    overlap = pd.DataFrame(columns=keep)
else:
    hits["Category"] = hits.apply(classify, axis=1)
    overlap = hits.rename(columns={"best_training_hit": "Best training hit",
                                   "identity_pct": "Identity %",
                                   "coverage_pct": "Coverage %"})[keep]

extra = ["Pathogen"] if "Pathogen" in df.columns else []
merged = df[needed + extra].merge(overlap, on="Validation_ID", how="left")
merged["Category"] = merged["Category"].fillna("no match")
merged["Training class"] = merged["Training class"].fillna("none")
merged.to_csv(output_hits_csv, index=False, encoding="utf-8-sig")

print("\nOVERLAP BY GROUP (Label: 1 = positive, 0 = control)")
print(pd.crosstab(merged["Label"], merged["Category"]).to_string())
print("\nOVERLAP BY GROUP AND TRAINING CLASS (ANT = antigen, NON = non-antigen)")
print(pd.crosstab([merged["Label"], merged["Training class"]], merged["Category"]).to_string())

# ---------------- PART 3: AUC on overlap-free subsets ----------------
strong = ["NEAR-IDENTICAL", "similar (homolog)"]
subsets = {
    "All proteins": merged,
    "Excluding NEAR-IDENTICAL": merged[merged["Category"] != "NEAR-IDENTICAL"],
    "Excluding NEAR-IDENTICAL + similar homologs": merged[~merged["Category"].isin(strong)],
}

rows = []
for name, sub in subsets.items():
    y = sub["Label"].to_numpy(dtype=int)
    n_pos, n_neg = int((y == 1).sum()), int((y == 0).sum())
    if n_pos == 0 or n_neg == 0:
        rows.append({"Subset": name, "Positives": n_pos, "Controls": n_neg})
        continue
    a_auc, a_ci = auc_with_ci(y, sub["Mod1_Antigenicity"])
    f_auc, f_ci = auc_with_ci(y, sub["ACS"])
    rows.append({"Subset": name, "Positives": n_pos, "Controls": n_neg,
                 "Antigenicity AUC": round(a_auc, 3), "Antigenicity 95% CI": a_ci,
                 "Full model AUC": round(f_auc, 3), "Full model 95% CI": f_ci})

sens = pd.DataFrame(rows)
sens.to_csv(output_sens_csv, index=False, encoding="utf-8-sig")
print("\nSENSITIVITY ANALYSIS")
print(sens.to_string(index=False))
print(f"\n[SUCCESS] Saved: {output_hits_csv}")
print(f"[SUCCESS] Saved: {output_sens_csv}")