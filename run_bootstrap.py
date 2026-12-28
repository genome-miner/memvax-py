"""
run_bootstrap.py
Stratified bootstrap 95% confidence intervals for MemVax-Py validation AUCs,
plus the per-module summary table used in the README.

Reads only validation/output/validation_results_scored.csv. It does not change
any existing result and does not import memvax_core.py.

Method
------
- Positives (Label == 1) and controls (Label == 0) are resampled separately with
  replacement, so every bootstrap sample keeps the original group sizes.
- 2,000 resamples, seed 42, percentile 95% CI.
- The same resample is used for every model condition, so differences between
  conditions are PAIRED (e.g. "antigenicity alone" minus "full model").

Note: proteins are resampled as if independent. Proteins from the same pathogen
are not fully independent, so the intervals are, if anything, slightly optimistic.
"""

from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score
from scipy.stats import mannwhitneyu

# ========= Paths =========
current_dir = Path(__file__).parent
results_csv = current_dir / "validation" / "output" / "validation_results_scored.csv"
output_auc_csv = current_dir / "validation" / "output" / "bootstrap_auc_ci.csv"
output_diff_csv = current_dir / "validation" / "output" / "bootstrap_auc_differences.csv"
output_module_csv = current_dir / "validation" / "output" / "module_summary.csv"

# ========= Settings =========
N_BOOT = 2000
SEED = 42

# Must match calculate_acs() in memvax_core.py (checked below against the ACS column)
WEIGHTS = {
    "Mod1_Antigenicity": 0.30,
    "Mod2_Topology": 0.25,
    "Mod3_HostSim": 0.15,
    "Mod4_Conservation": 0.20,
    "Mod5_UsableRegion": 0.10,
}

SHORT = {
    "Mod1_Antigenicity": "Antigenicity",
    "Mod2_Topology": "Topology",
    "Mod3_HostSim": "Host Similarity",
    "Mod4_Conservation": "Conservation",
    "Mod5_UsableRegion": "Usable Region",
}


def composite(df, weights):
    """Weighted composite on the 0-25 scale (x4 later for 0-100; AUC is unaffected)."""
    total = sum(weights.values())
    return sum(df[col].to_numpy(dtype=float) * (w / total) for col, w in weights.items())


def format_p(p):
    return f"{p:.2e}" if p < 0.001 else f"{p:.3f}"


def main():
    if not results_csv.exists():
        raise FileNotFoundError(f"Could not find {results_csv}. Run validation first.")

    df = pd.read_csv(results_csv)

    needed = ["Label", "ACS"] + list(WEIGHTS.keys())
    missing = [c for c in needed if c not in df.columns]
    if missing:
        raise KeyError(f"Missing columns in CSV: {missing}")
    if df[needed].isna().any().any():
        raise ValueError("The CSV has empty (NaN) values in score columns. Fix these first.")

    y = df["Label"].to_numpy(dtype=int)
    pos_idx = np.where(y == 1)[0]
    neg_idx = np.where(y == 0)[0]
    if not set(np.unique(y)) <= {0, 1}:
        raise ValueError("Label must contain only 0 and 1.")

    if len(pos_idx) == 0 or len(neg_idx) == 0:
        raise ValueError("Need both positives and controls.")

    print(f"Loaded {len(df)} proteins: {len(pos_idx)} positives, {len(neg_idx)} controls")

    # ---- Build every score vector (one per model condition) ----
    scores = {"Full model (ACS)": composite(df, WEIGHTS)}
    for col, name in SHORT.items():
        scores[f"{name} alone"] = df[col].to_numpy(dtype=float)
    for col, name in SHORT.items():
        remaining = {k: v for k, v in WEIGHTS.items() if k != col}
        scores[f"Full model without {name}"] = composite(df, remaining)

    # ---- Integrity check: rebuilt full model must reproduce the ACS column ----
    max_gap = np.abs(scores["Full model (ACS)"] * 4 - df["ACS"].to_numpy(dtype=float)).max()
    if max_gap > 0.01:
        raise ValueError(
            f"Weights here do not reproduce the ACS column (max gap {max_gap:.4f}). "
            "Check WEIGHTS against calculate_acs() in memvax_core.py."
        )
    print(f"Integrity check passed: rebuilt ACS matches the ACS column (max gap {max_gap:.4f})")
    print(f"Full-model AUC (ACS column): {roc_auc_score(y, df['ACS']):.4f}")
    print(f"Full-model AUC (rebuilt):    {roc_auc_score(y, scores['Full model (ACS)']):.4f}\n")

    # ---- Stratified bootstrap ----
    rng = np.random.default_rng(SEED)
    boot = {name: np.empty(N_BOOT) for name in scores}

    for b in range(N_BOOT):
        idx = np.concatenate([
            rng.choice(pos_idx, size=len(pos_idx), replace=True),
            rng.choice(neg_idx, size=len(neg_idx), replace=True),
        ])
        yb = y[idx]
        for name, s in scores.items():
            boot[name][b] = roc_auc_score(yb, s[idx])

    # ---- Table 1: AUC with 95% CI ----
    rows = []
    for name, s in scores.items():
        lo, hi = np.percentile(boot[name], [2.5, 97.5])
        rows.append({
            "Model condition": name,
            "ROC-AUC": round(roc_auc_score(y, s), 3),
            "95% CI low": round(lo, 3),
            "95% CI high": round(hi, 3),
            "95% CI": f"{lo:.3f} - {hi:.3f}",
        })
    auc_df = pd.DataFrame(rows)

    # ---- Table 2: paired differences vs the full model ----
    rows = []
    full_obs = roc_auc_score(y, scores["Full model (ACS)"])
    for name, s in scores.items():
        if name == "Full model (ACS)":
            continue
        diff_boot = boot[name] - boot["Full model (ACS)"]
        lo, hi = np.percentile(diff_boot, [2.5, 97.5])
        rows.append({
            "Condition": name,
            "AUC difference vs full model": round(roc_auc_score(y, s) - full_obs, 3),
            "95% CI": f"{lo:+.3f} to {hi:+.3f}",
            "CI excludes 0": "Yes" if (lo > 0 or hi < 0) else "No",
        })
    diff_df = pd.DataFrame(rows)

    # ---- Table 3: per-module summary for the README ----
    rows = []
    for col, name in list(SHORT.items()) + [("ACS", "Full model (ACS)")]:
        pos_v = df.loc[y == 1, col]
        neg_v = df.loc[y == 0, col]
        _, p = mannwhitneyu(pos_v, neg_v, alternative="greater")
        rows.append({
            "Module": name,
            "Antigens mean ± SD": f"{pos_v.mean():.2f} ± {pos_v.std():.2f}",
            "Controls mean ± SD": f"{neg_v.mean():.2f} ± {neg_v.std():.2f}",
            "ROC-AUC": round(roc_auc_score(y, df[col]), 3),
            "p-value (one-sided)": format_p(p),
        })
    module_df = pd.DataFrame(rows)

    output_auc_csv.parent.mkdir(parents=True, exist_ok=True)
    auc_df.to_csv(output_auc_csv, index=False)
    diff_df.to_csv(output_diff_csv, index=False)
    module_df.to_csv(output_module_csv, index=False, encoding="utf-8-sig")

    print(f"Stratified bootstrap, {N_BOOT} resamples, seed {SEED}\n")
    print("TABLE 1: ROC-AUC with 95% CI")
    print(auc_df[["Model condition", "ROC-AUC", "95% CI"]].to_string(index=False))
    print("\nTABLE 2: paired difference vs full model (condition minus full)")
    print(diff_df.to_string(index=False))
    print("\nTABLE 3: per-module summary (SD = sample SD)")
    print(module_df.to_string(index=False))
    print(f"\n[SUCCESS] Saved: {output_auc_csv}")
    print(f"[SUCCESS] Saved: {output_diff_csv}")
    print(f"[SUCCESS] Saved: {output_module_csv}")


if __name__ == "__main__":
    main()