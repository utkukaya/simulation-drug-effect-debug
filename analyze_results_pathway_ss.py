import os
import re
import pandas as pd
from collections import defaultdict


# =====================================================
# CONFIG
# =====================================================

ROOT_DIR = (
    "/arf/scratch/acakmak/results_18_04_2026"
)

OUTPUT_FILE = (
    "/arf/scratch/acakmak/"
    "all_drug_summary_16features.csv"
)

EXPECTED_SHIFT_SCORES = 8
EXPECTED_MODEL_FEATURES = 16


# =====================================================
# SUMMARIZE DRUG RESULTS
# =====================================================

def summarize_drug_results_16features(
    root_dir,
    output_file
):

    # -------------------------------------------------
    # results[disease][drug]["healthy"]
    # results[disease][drug]["cancer"]
    # -------------------------------------------------

    results = defaultdict(
        lambda: defaultdict(
            lambda: {
                "healthy": set(),
                "cancer": set(),
                "folds": set()
            }
        )
    )

    # -------------------------------------------------
    # Extract disease and drug from directory path
    #
    # Example:
    # results_with_18_04_2026_xgboost_breast_DB00544_new
    #
    # disease = breast
    # drug    = DB00544
    # -------------------------------------------------

    directory_pattern = re.compile(
        r"results_with_18_04_2026_xgboost_"
        r"(.*?)_"
        r"(DB\d+)_new"
    )

    # -------------------------------------------------
    # Match prediction filenames
    #
    # Example:
    # DB00544_fold_1_predictions_16features.csv
    # -------------------------------------------------

    prediction_pattern = re.compile(
        r"(DB\d+)_fold_(\d+)_predictions_16features\.csv$"
    )

    print("=" * 100)
    print("SCANNING 16-FEATURE DRUG PREDICTION FILES")
    print("=" * 100)

    files_found = 0
    files_processed = 0
    total_rows = 0

    # =================================================
    # SCAN ALL FILES
    # =================================================

    for root, dirs, files in os.walk(root_dir):

        for file in files:

            # -----------------------------------------
            # Only prediction files
            # -----------------------------------------

            prediction_match = (
                prediction_pattern.match(file)
            )

            if prediction_match is None:
                continue

            files_found += 1

            full_path = os.path.join(
                root,
                file
            )

            print(
                "\nFound:",
                full_path
            )

            # -----------------------------------------
            # Extract disease + drug from full path
            # -----------------------------------------

            directory_match = (
                directory_pattern.search(
                    full_path
                )
            )

            if directory_match is None:

                print(
                    "Skipped: disease/drug could not "
                    "be extracted from path."
                )

                continue

            disease = (
                directory_match.group(1)
            )

            drug_id_from_path = (
                directory_match.group(2)
            )

            # -----------------------------------------
            # Extract drug + fold from filename
            # -----------------------------------------

            drug_id_from_file = (
                prediction_match.group(1)
            )

            fold = int(
                prediction_match.group(2)
            )

            # -----------------------------------------
            # Check drug ID consistency
            # -----------------------------------------

            if (
                drug_id_from_path
                !=
                drug_id_from_file
            ):

                print(
                    "WARNING: Drug ID mismatch:"
                )

                print(
                    "Path drug:",
                    drug_id_from_path
                )

                print(
                    "Filename drug:",
                    drug_id_from_file
                )

                continue

            drug_id = (
                drug_id_from_file
            )

            # =========================================
            # READ PREDICTION FILE
            # =========================================

            try:

                df = pd.read_csv(
                    full_path
                )

            except Exception as e:

                print(
                    "Failed to read:",
                    full_path
                )

                print(
                    "Error:",
                    e
                )

                continue

            # -----------------------------------------
            # Empty file
            # -----------------------------------------

            if df.empty:

                print(
                    "Skipped: empty file."
                )

                continue

            # =========================================
            # REQUIRED COLUMN CHECK
            # =========================================

            required_columns = [
                "SampleID",
                "CancerToHealthy"
            ]

            missing_columns = [
                col
                for col in required_columns
                if col not in df.columns
            ]

            if missing_columns:

                print(
                    "Skipped. Missing columns:",
                    missing_columns
                )

                continue

            # =========================================
            # CHECK SHIFT SCORES
            # =========================================

            shift_columns = [
                col
                for col in df.columns
                if col.endswith(
                    "_ShiftScore"
                )
            ]

            if (
                len(shift_columns)
                !=
                EXPECTED_SHIFT_SCORES
            ):

                print(
                    f"WARNING: Expected "
                    f"{EXPECTED_SHIFT_SCORES} "
                    f"Shift Scores, but found "
                    f"{len(shift_columns)}"
                )

            # =========================================
            # CHECK 16 MODEL FEATURES
            # =========================================

            model_feature_columns = [
                col
                for col in df.columns
                if (
                    col.endswith("_UpScore")
                    or
                    col.endswith("_DownScore")
                )
            ]

            if (
                len(model_feature_columns)
                !=
                EXPECTED_MODEL_FEATURES
            ):

                print(
                    f"WARNING: Expected "
                    f"{EXPECTED_MODEL_FEATURES} "
                    f"Up/Down features, but found "
                    f"{len(model_feature_columns)}"
                )

            # =========================================
            # NORMALIZE CancerToHealthy TO BOOLEAN
            # =========================================

            if (
                df["CancerToHealthy"].dtype
                != bool
            ):

                df["CancerToHealthy"] = (
                    df["CancerToHealthy"]
                    .astype(str)
                    .str.strip()
                    .str.lower()
                    .map({
                        "true": True,
                        "false": False,
                        "1": True,
                        "0": False
                    })
                )

            # -----------------------------------------
            # Drop invalid prediction rows
            # -----------------------------------------

            invalid_predictions = (
                df["CancerToHealthy"]
                .isna()
                .sum()
            )

            if invalid_predictions > 0:

                print(
                    f"WARNING: "
                    f"{invalid_predictions} rows "
                    f"have invalid CancerToHealthy "
                    f"values and will be removed."
                )

                df = df.dropna(
                    subset=[
                        "CancerToHealthy"
                    ]
                )

            # -----------------------------------------
            # Normalize SampleID
            # -----------------------------------------

            df["SampleID"] = pd.to_numeric(
                df["SampleID"],
                errors="coerce"
            )

            df = df.dropna(
                subset=[
                    "SampleID"
                ]
            )

            df["SampleID"] = (
                df["SampleID"]
                .astype(int)
            )

            # =========================================
            # PROCESS SAMPLES
            # =========================================

            for row in df.itertuples(
                index=False
            ):

                sample_id = int(
                    row.SampleID
                )

                converted = bool(
                    row.CancerToHealthy
                )

                if converted:

                    results[
                        disease
                    ][
                        drug_id
                    ][
                        "healthy"
                    ].add(
                        sample_id
                    )

                else:

                    results[
                        disease
                    ][
                        drug_id
                    ][
                        "cancer"
                    ].add(
                        sample_id
                    )

            results[
                disease
            ][
                drug_id
            ][
                "folds"
            ].add(
                fold
            )

            files_processed += 1
            total_rows += len(df)

            print(
                f"Processed: "
                f"Disease={disease} | "
                f"Drug={drug_id} | "
                f"Fold={fold} | "
                f"N={len(df)}"
            )

    # =================================================
    # CREATE SUMMARY DATAFRAME
    # =================================================

    rows = []

    for disease in sorted(
        results.keys()
    ):

        for drug_id in sorted(
            results[disease].keys()
        ):

            healthy_ids = sorted(
                results[
                    disease
                ][
                    drug_id
                ][
                    "healthy"
                ]
            )

            cancer_ids = sorted(
                results[
                    disease
                ][
                    drug_id
                ][
                    "cancer"
                ]
            )

            folds = sorted(
                results[
                    disease
                ][
                    drug_id
                ][
                    "folds"
                ]
            )

            # -----------------------------------------
            # Detect overlapping sample IDs
            # -----------------------------------------

            overlapping_ids = sorted(
                set(healthy_ids)
                &
                set(cancer_ids)
            )

            if overlapping_ids:

                print(
                    "\nWARNING: Same SampleID found "
                    "in both CancerToHealthy and "
                    "CancerToCancer groups:"
                )

                print(
                    f"Disease={disease} | "
                    f"Drug={drug_id}"
                )

                print(
                    "Overlapping IDs:",
                    overlapping_ids
                )

            n_healthy = len(
                healthy_ids
            )

            n_cancer = len(
                cancer_ids
            )

            total = (
                n_healthy
                +
                n_cancer
            )

            conversion_rate = (
                n_healthy / total
                if total > 0
                else 0
            )

            rows.append({

                "disease":
                    disease,

                "drug":
                    drug_id,

                "cancer_to_healthy":
                    healthy_ids,

                "cancer_to_cancer":
                    cancer_ids,

                "n_cancer_to_healthy":
                    n_healthy,

                "n_cancer_to_cancer":
                    n_cancer,

                "conversion_rate":
                    conversion_rate,

                "n_folds_processed":
                    len(folds),

                "folds_processed":
                    folds,

                "overlapping_sample_ids":
                    overlapping_ids,

                "n_overlapping_samples":
                    len(overlapping_ids)

            })

    summary_df = pd.DataFrame(
        rows
    )

    # =================================================
    # SAVE SUMMARY
    # =================================================

    summary_df.to_csv(
        output_file,
        index=False
    )

    # =================================================
    # FINAL REPORT
    # =================================================

    print("\n" + "=" * 100)
    print("SUMMARY")
    print("=" * 100)

    print(
        "Prediction files found:",
        files_found
    )

    print(
        "Prediction files processed:",
        files_processed
    )

    print(
        "Total prediction rows processed:",
        total_rows
    )

    print(
        "Disease-drug combinations:",
        len(summary_df)
    )

    print(
        "Saved:",
        output_file
    )

    return summary_df


# =====================================================
# RUN
# =====================================================

summary_df = summarize_drug_results_16features(
    root_dir=ROOT_DIR,
    output_file=OUTPUT_FILE
)


# =====================================================
# DISPLAY RESULT
# =====================================================

print("\nFirst rows:")

print(
    summary_df.head()
)