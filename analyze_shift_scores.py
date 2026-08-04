import os
import re
import json
import numpy as np
import pandas as pd


# =====================================================
# CONFIG
# =====================================================

PATHWAY_GROUPS_FILE = (
    "/arf/home/acakmak/metabOmics-main/pathway_groups.json"
)

ROOT_DIR = (
    "/arf/scratch/acakmak/results_18_04_2026"
)

OUTPUT_FILE = (
    "/arf/scratch/acakmak/"
    "all_drug_pathway_shift_scores.csv"
)


# =====================================================
# DISEASES
# =====================================================

DISEASES = [
    "breast",
    "ovarian_cancer",
    "coad",
    "lung_cancer",
    "esophagogastric_cancer",
    "small_cell_lung_cancer",
    "pdac"
]


# =====================================================
# DRUGS
# =====================================================

DRUGS = [
    "DB00544",
    "DB00563",
    "DB00675",
    "DB00783",
    "DB00990",
    "DB12015",
    "DB00848",
    "DB09343"
]


# =====================================================
# NUMBER OF FOLDS
# =====================================================

N_FOLDS = 10


# =====================================================
# LOAD PATHWAY GROUPS
# =====================================================

with open(
    PATHWAY_GROUPS_FILE,
    "r",
    encoding="utf-8"
) as f:

    pathway_groups = json.load(f)


print("=" * 100)
print("PATHWAY GROUPS")
print("=" * 100)

for group_name, pathways in pathway_groups.items():

    print(
        f"{group_name}: "
        f"{len(pathways)} pathways"
    )

print(
    f"\nTotal pathway groups: "
    f"{len(pathway_groups)}"
)

if len(pathway_groups) != 8:

    raise ValueError(
        f"Expected exactly 8 pathway groups, "
        f"but found {len(pathway_groups)}."
    )


# =====================================================
# SAFE COLUMN NAME
# =====================================================

def safe_name(name):

    name = name.replace(
        " ",
        "_"
    )

    # Remove special characters such as &, comma, etc.
    name = re.sub(
        r"[^A-Za-z0-9_]",
        "",
        name
    )

    # Replace multiple underscores with one underscore
    name = re.sub(
        r"_+",
        "_",
        name
    )

    return name.strip("_")


# =====================================================
# CLEAN PATHWAY COLUMN NAMES
# =====================================================

def clean_pathway_columns(df):

    df = df.copy()

    new_columns = []

    for column in df.columns:

        match = re.search(
            r"\['(.*?)'\]",
            str(column)
        )

        if match:

            new_columns.append(
                match.group(1)
            )

        else:

            new_columns.append(
                column
            )

    df.columns = new_columns

    return df


# =====================================================
# CALCULATE 8 SHIFT SCORES
#
# Shift Score = Root Mean Square (RMS)
#
# sqrt(mean(x_i^2))
#
# One Shift Score per pathway group
# =====================================================

def calculate_shift_scores(
    pathway_df,
    pathway_groups
):

    pathway_df = clean_pathway_columns(
        pathway_df
    )

    # -------------------------------------------------
    # SampleID is required
    # -------------------------------------------------

    if "SampleID" not in pathway_df.columns:

        raise ValueError(
            "SampleID column was not found."
        )

    # -------------------------------------------------
    # Start output with SampleID
    # -------------------------------------------------

    result_df = pathway_df[
        ["SampleID"]
    ].copy()

    # -------------------------------------------------
    # Calculate one Shift Score per pathway group
    # -------------------------------------------------

    for group_name, pathways in pathway_groups.items():

        valid_pathways = [
            pathway
            for pathway in pathways
            if pathway in pathway_df.columns
        ]

        print(
            f"    {group_name}: "
            f"{len(valid_pathways)}/"
            f"{len(pathways)} pathways found"
        )

        # No pathway found for this category
        if len(valid_pathways) == 0:

            raise ValueError(
                f"No matching pathways found for "
                f"pathway group: {group_name}"
            )

        # ---------------------------------------------
        # Get pathway diff scores
        # ---------------------------------------------

        values = (
            pathway_df[
                valid_pathways
            ]
            .apply(
                pd.to_numeric,
                errors="coerce"
            )
        )

        # ---------------------------------------------
        # Safe output column name
        # ---------------------------------------------

        group_safe = safe_name(
            group_name
        )

        # ---------------------------------------------
        # SHIFT SCORE
        #
        # sqrt(mean(x_i²))
        # ---------------------------------------------

        result_df[
            f"{group_safe}_ShiftScore"
        ] = np.sqrt(
            values
            .pow(2)
            .mean(axis=1)
        )

    # -------------------------------------------------
    # Validate number of Shift Scores
    # -------------------------------------------------

    shift_cols = [
        col
        for col in result_df.columns
        if col.endswith("_ShiftScore")
    ]

    if len(shift_cols) != 8:

        raise ValueError(
            f"Expected exactly 8 Shift Score columns, "
            f"but found {len(shift_cols)}:\n"
            f"{shift_cols}"
        )

    return result_df


# =====================================================
# FIND DRUG PATHWAY FILE
# =====================================================

def find_drug_pathway_file(
    root_dir,
    disease,
    drug,
    fold
):

    drug_root = os.path.join(
        root_dir,
        (
            f"results_with_18_04_2026_"
            f"xgboost_{disease}_{drug}_new"
        ),
        f"{drug}_pathways"
    )

    # -------------------------------------------------
    # First option
    # -------------------------------------------------

    pathway_score_file = os.path.join(
        drug_root,
        (
            f"{drug}_fold_{fold}_"
            f"test_pathway_scores.csv"
        )
    )

    if os.path.exists(
        pathway_score_file
    ):

        return pathway_score_file

    # -------------------------------------------------
    # Second option
    # -------------------------------------------------

    diff_score_file = os.path.join(
        drug_root,
        (
            f"{drug}_fold_{fold}_"
            f"test_diff_scores.csv"
        )
    )

    if os.path.exists(
        diff_score_file
    ):

        return diff_score_file

    return None


# =====================================================
# MAIN
# =====================================================

all_results = []


for disease in DISEASES:

    print("\n" + "=" * 100)
    print("DISEASE:", disease)
    print("=" * 100)

    for drug in DRUGS:

        print("\n" + "-" * 100)

        print(
            f"DISEASE: {disease} | "
            f"DRUG: {drug}"
        )

        print("-" * 100)

        for fold in range(
            1,
            N_FOLDS + 1
        ):

            # ==========================================
            # FIND INPUT FILE
            # ==========================================

            pathway_file = find_drug_pathway_file(
                root_dir=ROOT_DIR,
                disease=disease,
                drug=drug,
                fold=fold
            )

            if pathway_file is None:

                print(
                    f"Missing | "
                    f"Fold {fold}"
                )

                continue

            print(
                f"\nFold {fold}"
            )

            print(
                "Reading:",
                pathway_file
            )

            # ==========================================
            # READ PATHWAY DIFF SCORES
            # ==========================================

            try:

                pathway_df = pd.read_csv(
                    pathway_file
                )

            except Exception as e:

                print(
                    "Failed to read:",
                    pathway_file
                )

                print(
                    "Error:",
                    e
                )

                continue

            if pathway_df.empty:

                print(
                    "Empty file. Skipped."
                )

                continue

            # ==========================================
            # CALCULATE 8 SHIFT SCORES
            # ==========================================

            try:

                shift_df = calculate_shift_scores(
                    pathway_df=pathway_df,
                    pathway_groups=pathway_groups
                )

            except Exception as e:

                print(
                    "Shift Score calculation failed."
                )

                print(
                    "Error:",
                    e
                )

                continue

            # ==========================================
            # ADD METADATA
            # ==========================================

            shift_df.insert(
                0,
                "Disease",
                disease
            )

            shift_df.insert(
                1,
                "Drug",
                drug
            )

            shift_df.insert(
                2,
                "Fold",
                fold
            )

            # ==========================================
            # ADD TO RESULTS
            # ==========================================

            all_results.append(
                shift_df
            )


# =====================================================
# COMBINE ALL RESULTS
# =====================================================

if len(all_results) == 0:

    raise ValueError(
        "No Shift Score results were generated. "
        "Check your input paths and filenames."
    )


all_shift_scores_df = pd.concat(
    all_results,
    ignore_index=True
)


# =====================================================
# NORMALIZE SAMPLE ID
# =====================================================

all_shift_scores_df[
    "SampleID"
] = pd.to_numeric(
    all_shift_scores_df[
        "SampleID"
    ],
    errors="coerce"
)

all_shift_scores_df = (
    all_shift_scores_df
    .dropna(
        subset=[
            "SampleID"
        ]
    )
    .copy()
)

all_shift_scores_df[
    "SampleID"
] = (
    all_shift_scores_df[
        "SampleID"
    ]
    .astype(int)
)


# =====================================================
# FINAL VALIDATION
# =====================================================

shift_cols = [
    col
    for col in all_shift_scores_df.columns
    if col.endswith("_ShiftScore")
]


print("\n" + "=" * 100)
print("FINAL SUMMARY")
print("=" * 100)

print(
    "Total rows:",
    len(all_shift_scores_df)
)

print(
    "Unique diseases:",
    all_shift_scores_df[
        "Disease"
    ].nunique()
)

print(
    "Unique drugs:",
    all_shift_scores_df[
        "Drug"
    ].nunique()
)

print(
    "Number of Shift Score columns:",
    len(shift_cols)
)

print(
    "\nShift Score columns:"
)

for col in shift_cols:

    print(
        " -",
        col
    )


# =====================================================
# SAVE
# =====================================================

all_shift_scores_df.to_csv(
    OUTPUT_FILE,
    index=False
)


print("\n" + "=" * 100)

print(
    "SAVED:"
)

print(
    OUTPUT_FILE
)

print("=" * 100)