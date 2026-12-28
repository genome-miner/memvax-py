"""
check_iapred_overlap.py
Checks whether the 26 positive validation proteins (or close relatives) appear in
IAPred's training data (the "antigens" and "non-antigens" folders).
Read-only: it changes no existing result and leaves no temporary files behind.
"""
import io
import subprocess
import tempfile
from pathlib import Path
import pandas as pd
from Bio import SeqIO

# ======== Project paths ==========
current_dir = Path(__file__).parent
IAPRED_TRAINING_FOLDER = current_dir / "IAPred" / "IApred-training"
results_csv = current_dir / "validation" / "output" / "validation_results_scored.csv"
val_fasta = current_dir / "validation" / "output" / "validation_proteins.fasta"
output_csv = current_dir / "validation" / "output" / "iapred_overlap_check.csv"

# ======== Thresholds ==========
NEAR_IDENTICAL_ID, NEAR_IDENTICAL_COV = 90.0, 80.0
SIMILAR_ID, SIMILAR_COV = 40.0, 60.0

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
    """
    Read a FASTA file that has blank lines or comment lines
    (starting with '#', ';' or '!') before or between records.
    Returns a list of records.
    """
    text = Path(path).read_text(encoding="utf-8", errors="ignore")
    lines = [line.strip() for line in text.splitlines()]
    lines = [line for line in lines if line and line[0] not in "#;!"]
    start = next((i for i, line in enumerate(lines) if line.startswith(">")), None)
    if start is None:
        return []
    return list(SeqIO.parse(io.StringIO("\n".join(lines[start:])), "fasta"))


# ========= PART 1: read every training FASTA file and tag each sequence ==========

training_records = []
skipped_empty = 0
for class_folder, label in (("antigens", "ANT"), ("non-antigens", "NON")):
    sub = IAPRED_TRAINING_FOLDER / class_folder
    if not sub.exists():
        raise FileNotFoundError(f"Folder not found: {sub}")
    for f in sorted(sub.iterdir()):
        if f.suffix.lower() in (".fasta", ".fa", ".faa"):
            found = read_fasta_tolerant(f)
            print(f"{label}  {f.name}: {len(found)} sequences")
            for rec in found:
                if len(rec.seq) == 0:
                    skipped_empty += 1
                    continue
                rec.id = f"{label}__{f.stem}__{rec.id}"
                rec.description = ""
                training_records.append(rec)

if not training_records:
    raise ValueError("No training sequences were read. Check the IApred-training folder.")

print(f"\nTotal training sequences read: {len(training_records)}"
      + (f" ({skipped_empty} empty records skipped)" if skipped_empty else ""))


# ========= PART 2: pick the positive validation proteins ===========

df = pd.read_csv(results_csv)

for column in ("Validation_ID", "Label"):
    if column not in df.columns:
        raise KeyError(f"Missing column in results CSV: {column}")

if df["Label"].isna().any():
    raise ValueError("Label column has empty values. Fix these first.")

positive_ids = list(df.loc[df["Label"] == 1, "Validation_ID"])
fasta_by_id = {r.id: r for r in SeqIO.parse(val_fasta, "fasta")}

missing_ids = [v for v in positive_ids if v not in fasta_by_id]
if missing_ids:
    raise KeyError(f"In the results CSV but not in the FASTA file: {missing_ids}")

# Simple query IDs, so BLAST cannot change the names
name_map = {}
positives = []
for i, vid in enumerate(positive_ids):
    safe = f"Q{i:04d}"
    name_map[safe] = vid
    rec = fasta_by_id[vid]
    positives.append(type(rec)(rec.seq, id=safe, description=""))

print(f"Positive proteins to check: {len(positives)}\n")


# ========= PART 3: BLAST positives against the training proteins ===========

with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    SeqIO.write(training_records, tmp / "train.fasta", "fasta")
    SeqIO.write(positives, tmp / "positives.fasta", "fasta")

    run(["makeblastdb", "-in", "train.fasta", "-dbtype", "prot", "-out", "train_db"], tmp)
    result = run(
        ["blastp", "-query", "positives.fasta", "-db", "train_db",
         "-outfmt", "6 qseqid sseqid pident length qlen evalue bitscore",
         "-evalue", "0.001"],
        tmp,
    )

cols = ["query", "best_training_hit", "identity_pct", "aln_length", "query_length", "evalue", "bitscore"]
hits = pd.DataFrame([line.split("\t") for line in result.stdout.strip().splitlines()], columns=cols)
if not hits.empty:
    for c in ["identity_pct", "aln_length", "query_length", "evalue", "bitscore"]:
        hits[c] = pd.to_numeric(hits[c])
    hits = hits.sort_values("bitscore", ascending=False).drop_duplicates("query")
    hits["coverage_pct"] = (hits["aln_length"] / hits["query_length"] * 100).clip(upper=100)


# ======= PART 4: classify each positive and report ========

rows = []
for safe_id, vid in name_map.items():
    row = hits[hits["query"] == safe_id] if not hits.empty else hits
    if row.empty:
        rows.append({"Validation_ID": vid, "Best training hit": "none", "Training class": "none",
                     "Identity %": None, "Coverage %": None, "Category": "no match"})
        continue
    r = row.iloc[0]
    if r["identity_pct"] >= NEAR_IDENTICAL_ID and r["coverage_pct"] >= NEAR_IDENTICAL_COV:
        cat = "NEAR-IDENTICAL"
    elif r["identity_pct"] >= SIMILAR_ID and r["coverage_pct"] >= SIMILAR_COV:
        cat = "similar (homolog)"
    else:
        cat = "weak match"
    rows.append({"Validation_ID": vid, "Best training hit": r["best_training_hit"],
                 "Training class": r["best_training_hit"].split("__")[0],
                 "Identity %": round(r["identity_pct"], 1), "Coverage %": round(r["coverage_pct"], 1),
                 "Category": cat})

out = pd.DataFrame(rows)
out.to_csv(output_csv, index=False, encoding="utf-8-sig")

print(out.to_string(index=False))
print("\nSUMMARY (ANT = matched an antigen in training, NON = matched a non-antigen)")
print(out.groupby(["Category", "Training class"]).size().to_string())
print(f"\n[SUCCESS] Saved: {output_csv}")