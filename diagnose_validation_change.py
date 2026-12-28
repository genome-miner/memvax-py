"""
diagnose_validation_change.py

Explains WHY the new validation results differ from the old ones.
Read-only: it changes no file except printing to the screen.

Needs (all in validation/output/):
    validation_results_scored_OLD.csv   (the backup made by your validation script)
    validation_results_scored.csv       (the new results)
    validation_proteins.fasta

Part 1: compares EVERY score column (pandas only reports the first difference).
Part 2: checks that every strain BLAST database file exists.
Part 3: for each protein whose conservation changed, prints the contribution
        of each strain, so you can see which strain database explains it.
"""

from pathlib import Path
import io
import subprocess
import tempfile
import pandas as pd
from Bio import SeqIO
from Bio.Blast import NCBIXML

# Only names that exist in every version of memvax_core.py
from memvax_core import STRAIN_MAP, STRAINS_DIR, clean_sequence, current_dir


def strain_value(sequence, db_name):
    """Same rule as Module 4 for ONE strain: identity x coverage of the best significant HSP."""
    with tempfile.NamedTemporaryFile(mode="w", suffix=".fasta", delete=False) as handle:
        handle.write(f">query\n{sequence}\n")
        temp_path = Path(handle.name)
    try:
        result = subprocess.run(
            ["blastp", "-query", str(temp_path), "-db", db_name, "-outfmt", "5"],
            cwd=str(STRAINS_DIR), text=True, check=True, capture_output=True,
        )
        record = NCBIXML.read(io.StringIO(result.stdout))
        hits = [h for a in record.alignments for h in a.hsps if h.expect <= 0.001]
        if not hits:
            return 0.0
        best = max(hits, key=lambda h: getattr(h, "bits", 0))
        return (best.identities / best.align_length) * min(1, best.align_length / len(sequence))
    finally:
        temp_path.unlink(missing_ok=True)

PATHOGEN_TO_STRAIN_KEY = {
    "Bordetella pertussis": "bordetella",
    "Hepatitis B virus": "hepatitis",
    "Human papillomavirus": "hpv",
    "Mycobacterium tuberculosis": "mycobacterium",
    "Neisseria meningitidis": "neisseria",
    "Respiratory syncytial virus": "rsv",
    "SARS-CoV-2": "sars",
    "Streptococcus pneumoniae": "streptococcus",
}

SCORE_COLUMNS = [
    "Mod1_Antigenicity",
    "Mod2_Topology",
    "Mod3_HostSim",
    "Mod4_Conservation",
    "Mod5_UsableRegion",
    "ACS",
]

TOLERANCE = 1e-6

out_dir = current_dir / "validation" / "output"
old_path = out_dir / "validation_results_scored_OLD.csv"
new_path = out_dir / "validation_results_scored.csv"
fasta_path = out_dir / "validation_proteins.fasta"

for path in (old_path, new_path, fasta_path):
    if not path.exists():
        raise FileNotFoundError(f"Missing file: {path}")

old = pd.read_csv(old_path).set_index("Validation_ID").sort_index()
new = pd.read_csv(new_path).set_index("Validation_ID").sort_index()

if not old.index.equals(new.index):
    raise SystemExit("The old and new files do not contain the same Validation_IDs.")

# -----------------------------------------------------------------------------
# PART 1: every column
# -----------------------------------------------------------------------------
print("=" * 60)
print("PART 1: old vs new, every score column")
print("=" * 60)

for column in SCORE_COLUMNS:
    a, b = old[column], new[column]
    same = (a.isna() & b.isna()) | ((a - b).abs() <= TOLERANCE)
    n_diff = int((~same).sum())
    line = f"{column:20s} {n_diff:3d} of {len(a)} differ"
    if n_diff:
        line += f"   (largest absolute change: {(a - b).abs().max():.4f})"
    print(line)

changed = ~(
    (old["Mod4_Conservation"].isna() & new["Mod4_Conservation"].isna())
    | ((old["Mod4_Conservation"] - new["Mod4_Conservation"]).abs() <= TOLERANCE)
)
changed_ids = list(old.index[changed])

# -----------------------------------------------------------------------------
# PART 2: do the strain database files exist?
# -----------------------------------------------------------------------------
print("\n" + "=" * 60)
print("PART 2: strain BLAST database files")
print("=" * 60)

for key, strain_list in STRAIN_MAP.items():
    for strain_db in strain_list:
        files = sorted(p.name for p in STRAINS_DIR.glob(strain_db.name + ".p*"))
        status = f"{len(files)} files found" if files else "NO DATABASE FILES FOUND"
        print(f"{key:14s} {strain_db.name:42s} {status}")

# -----------------------------------------------------------------------------
# PART 3: per-strain breakdown for proteins whose conservation changed
# -----------------------------------------------------------------------------
print("\n" + "=" * 60)
print(f"PART 3: per-strain conservation for the {len(changed_ids)} changed proteins")
print("(each strain value is 0-1; the Mod4 score = average x 25)")
print("=" * 60)

sequences = {rec.id: clean_sequence(rec.seq) for rec in SeqIO.parse(fasta_path, "fasta")}

for val_id in changed_ids:
    pathogen = new.loc[val_id, "Pathogen"]
    strain_list = STRAIN_MAP[PATHOGEN_TO_STRAIN_KEY[pathogen]]
    sequence = sequences[val_id]

    parts = []
    usable = []

    for strain_db in strain_list:
        label = strain_db.name.split("_")[-1]
        try:
            value = strain_value(sequence, strain_db.name)
            parts.append(f"{label}={value:.3f}")
            usable.append(value)
        except (subprocess.CalledProcessError, FileNotFoundError, ValueError):
            parts.append(f"{label}=ERROR")

    recomputed = round(sum(usable) / len(usable) * 25, 2) if usable else None

    print(
        f"{val_id[:30]:30s} old={old.loc[val_id, 'Mod4_Conservation']:<6} "
        f"new={new.loc[val_id, 'Mod4_Conservation']:<6} recomputed={recomputed}"
    )
    print("    " + "  ".join(parts))

print("\nDone.")
