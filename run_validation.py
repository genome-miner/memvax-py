import os
import shutil
import tempfile
from pathlib import Path
import pandas as pd
from Bio import SeqIO

# Import core pipeline functions from memvax_core.py
from memvax_core import (
    antigenicity_score,
    antigenicity_normalization,
    analyze_topology,
    score_homology,
    conservation_score,
    calculate_module5_from_module2,
    calculate_acs,
    clean_sequence,
    current_dir,
    STRAIN_MAP
)

# Map the exact pathogen names from the metadata CSV to the keys in STRAIN_MAP
PATHOGEN_TO_STRAIN_KEY = {
    "Bordetella pertussis": "bordetella",
    "Hepatitis B virus": "hepatitis",
    "Human papillomavirus": "hpv",
    "Mycobacterium tuberculosis": "mycobacterium",
    "Neisseria meningitidis": "neisseria",
    "Respiratory syncytial virus": "rsv",
    "SARS-CoV-2": "sars",
    "Streptococcus pneumoniae": "streptococcus"
}

SCORE_COLUMNS = [
    "Mod1_Antigenicity",
    "Mod2_Topology",
    "Mod3_HostSim",
    "Mod4_Conservation",
    "Mod5_UsableRegion",
    "ACS"
]

COMPARE_COLUMNS = ["Validation_ID"] + SCORE_COLUMNS


def backup_old_results(output_csv_path):
    """Copy the existing results file to *_OLD.csv once. Never overwrite the backup."""

    backup_path = output_csv_path.with_name(output_csv_path.stem + "_OLD.csv")

    if output_csv_path.exists() and not backup_path.exists():
        shutil.copy2(output_csv_path, backup_path)
        print(f"Old results saved as: {backup_path}")

    return backup_path


def compare_with_old(backup_path, output_csv_path):
    """Compare the new scores with the backed-up old scores."""

    if not backup_path.exists():
        print("No old results file found. Comparison skipped.")
        return

    old_df = pd.read_csv(backup_path)
    new_df = pd.read_csv(output_csv_path)

    for name, frame in (("old", old_df), ("new", new_df)):
        missing = [c for c in COMPARE_COLUMNS if c not in frame.columns]

        if missing:
            print(f"Comparison skipped. The {name} file lacks columns: {missing}")
            return

    old_df = old_df[COMPARE_COLUMNS].set_index("Validation_ID").sort_index()
    new_df = new_df[COMPARE_COLUMNS].set_index("Validation_ID").sort_index()

    try:
        pd.testing.assert_frame_equal(old_df, new_df, check_dtype=False)
        print("NEW OUTPUT MATCHES OLD OUTPUT")
    except AssertionError as error:
        print("NEW OUTPUT DIFFERS FROM OLD OUTPUT")
        print(error)


def run_validation_pipeline(fasta_path, metadata_path, output_csv_path):
    print("Loading metadata and sequences")
    meta_df = pd.read_csv(metadata_path)

    # Check the metadata before any slow computation starts
    required_columns = {"Validation_ID", "Pathogen"}
    missing_columns = required_columns - set(meta_df.columns)

    if missing_columns:
        raise ValueError(f"Metadata is missing columns: {sorted(missing_columns)}")

    duplicate_meta_ids = meta_df.loc[
        meta_df["Validation_ID"].duplicated(), "Validation_ID"
    ].tolist()

    if duplicate_meta_ids:
        raise ValueError(f"Duplicate Validation_ID in metadata: {duplicate_meta_ids}")

    fasta_records = list(SeqIO.parse(fasta_path, "fasta"))
    fasta_ids = [rec.id for rec in fasta_records]
    duplicate_fasta_ids = sorted({i for i in fasta_ids if fasta_ids.count(i) > 1})

    if duplicate_fasta_ids:
        raise ValueError(f"Duplicate IDs in FASTA: {duplicate_fasta_ids}")

    # Clean once here so every module scores the same string
    records = {rec.id: clean_sequence(rec.seq) for rec in fasta_records}

    missing_ids = [v for v in meta_df["Validation_ID"] if v not in records]

    if missing_ids:
        raise ValueError(f"Validation_ID missing from FASTA: {missing_ids}")

    unknown_pathogens = sorted(set(meta_df["Pathogen"]) - set(PATHOGEN_TO_STRAIN_KEY))

    if unknown_pathogens:
        raise ValueError(f"Unknown pathogen names in metadata: {unknown_pathogens}")

    results = []

    print(f"Beginning pipeline execution for {len(meta_df)} proteins\n")

    for number, (_, row) in enumerate(meta_df.iterrows(), start=1):
        val_id = row["Validation_ID"]
        pathogen = row["Pathogen"]
        sequence = records[val_id]

        print(f"[{number}/{len(meta_df)}] Processing {val_id} ({pathogen})")

        entry = {
            "Validation_ID": val_id,
            "Raw_IAPred_Score": None,
            "Mod1_Antigenicity": None,
            "Mod2_Topology": None,
            "Mod3_HostSim": None,
            "Mod4_Conservation": None,
            "Mod5_UsableRegion": None,
            "ACS": None,
            "Error": ""
        }

        # Temporary FASTA file for Module 1 (IAPred requires a file path)
        with tempfile.NamedTemporaryFile(mode="w", suffix=".fasta", delete=False) as tmp_fasta:
            tmp_fasta.write(f">{val_id}\n{sequence}\n")
            tmp_fasta_path = Path(tmp_fasta.name)

        try:
            # MODULE 1: Antigenicity
            raw_ag, _category = antigenicity_score(tmp_fasta_path)
            entry["Raw_IAPred_Score"] = raw_ag
            mod1 = antigenicity_normalization(raw_ag) if raw_ag is not None else None
            entry["Mod1_Antigenicity"] = mod1

            # MODULE 2: Topology
            try:
                top_res = analyze_topology(sequence)
            except ValueError as error:
                print(f"    Topology failed for {val_id}: {error}")
                entry["Error"] = str(error)
                results.append(entry)
                continue

            mod2 = top_res["surface_normalized"]
            entry["Mod2_Topology"] = mod2

            # MODULE 3: Host Similarity
            mod3 = score_homology(sequence)
            entry["Mod3_HostSim"] = mod3

            # MODULE 4: Conservation
            strain_key = PATHOGEN_TO_STRAIN_KEY[pathogen]
            strain_list = STRAIN_MAP[strain_key]
            mod4 = conservation_score(sequence, strain_list)
            entry["Mod4_Conservation"] = mod4

            # MODULE 5: Usable Region
            mod5_res = calculate_module5_from_module2(sequence, top_res)
            mod5 = mod5_res["usable_region_score"]
            entry["Mod5_UsableRegion"] = mod5

            # FINAL ACS (None if any module score is missing)
            entry["ACS"] = calculate_acs(mod1, mod2, mod3, mod4, mod5)

            results.append(entry)

        finally:
            if tmp_fasta_path.exists():
                os.remove(tmp_fasta_path)

    # A left join keeps every protein
    results_df = pd.DataFrame(results)
    final_df = pd.merge(meta_df, results_df, on="Validation_ID", how="left")
    final_df.to_csv(output_csv_path, index=False)

    print("\n========================================")
    print(f"VALIDATION COMPLETE! Output saved to:\n{output_csv_path}")

    for column in SCORE_COLUMNS:
        missing_count = int(final_df[column].isna().sum())

        if missing_count:
            print(f"Missing values in {column}: {missing_count}")

    # Check the raw IAPred range used by the normalization (-3 to +3)
    raw_scores = final_df["Raw_IAPred_Score"].dropna().astype(float)

    if not raw_scores.empty:
        print(
            f"IAPred raw score range: min {raw_scores.min():.4f}, "
            f"max {raw_scores.max():.4f}"
        )

        if raw_scores.min() < -3 or raw_scores.max() > 3:
            print("RAW SCORES FALL OUTSIDE -3 TO +3. Normalization clamps them.")

    print("========================================\n")


if __name__ == "__main__":
    val_fasta = current_dir / "validation" / "output" / "validation_proteins.fasta"
    val_meta = current_dir / "validation" / "output" / "validation_metadata.csv"
    output_csv = current_dir / "validation" / "output" / "validation_results_scored.csv"

    # Step 1: back up the old results, if any
    backup_path = backup_old_results(output_csv)

    # Step 2: run the full validation
    run_validation_pipeline(val_fasta, val_meta, output_csv)

    # Step 3: compare the new scores with the old scores
    compare_with_old(backup_path, output_csv)