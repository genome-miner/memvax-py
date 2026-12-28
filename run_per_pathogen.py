# ========= Import Libraries ===========
import pandas as pd
from pathlib import Path
from sklearn.metrics import roc_auc_score
from scipy.stats import mannwhitneyu

# ========= Define Paths =============
current_dir = Path(__file__).parent
results_csv = current_dir / "validation" / "output" / "validation_results_scored.csv"
output_per_pathogen_csv = current_dir / "validation" / "output" / "per_pathogen_summary.csv"

# ======= With fewer positives than this, an AUC is too unstable to interpret ========
MIN_POSITIVES = 3

if not results_csv.exists():
    raise FileNotFoundError(f"Could not find {results_csv}. Run validation first.")

df = pd.read_csv(results_csv)

# ======= Fail early and clearly if the results file is incomplete ========
needed = ['Pathogen', 'Label', 'ACS']
missing_cols = [c for c in needed if c not in df.columns]
if missing_cols:
    raise KeyError(f"Missing columns in results CSV: {missing_cols}")
if df[needed].isna().any().any():
    raise ValueError("Results CSV has empty Pathogen/Label/ACS values. Fix the failed proteins first.")

pathogen_summary = []

for pathogen in sorted(df['Pathogen'].unique()):
    sub = df[df['Pathogen'] == pathogen]
    pos = sub[sub['Label'] == 1]
    neg = sub[sub['Label'] == 0]

    # AUC needs at least one positive and one control
    if len(pos) == 0 or len(neg) == 0:
        print(f"Skipping {pathogen}: needs at least one positive and one control.")
        continue

    auc = roc_auc_score(sub['Label'], sub['ACS'])
    stat, pval = mannwhitneyu(pos['ACS'], neg['ACS'], alternative='greater')

    pathogen_summary.append({
        'Pathogen': pathogen,
        'Positives (n)': len(pos),
        'Controls (n)': len(neg),
        'Pos Mean ACS': round(pos['ACS'].mean(), 2),
        'Control Mean ACS': round(neg['ACS'].mean(), 2),
        'ROC-AUC': round(auc, 3),
        'p-value (one-sided)': f"{pval:.2e}" if pval < 0.001 else f"{pval:.3f}",
        'Note': f"Unstable: fewer than {MIN_POSITIVES} positives" if len(pos) < MIN_POSITIVES else ""
    })

path_df = pd.DataFrame(pathogen_summary)

# ======= Check that no protein was dropped ========
if path_df['Positives (n)'].sum() != (df['Label'] == 1).sum():
    print("WARNING: positives in this table do not add up to the total number of positives.")

path_df.to_csv(output_per_pathogen_csv, index=False)

print(path_df.to_string(index=False))
print(f"\n[SUCCESS] Per-pathogen summary saved to: {output_per_pathogen_csv}")