"""
Breast subtype-specific significant reaction analysis

Pipeline
--------
1. Read breast subtype/prediction file:
   omicNetwork/CCLE/breast_results_with_subtypes.csv

2. For each drug and each fold:
   - Read reaction diff scores
   - Merge with subtype/prediction information

3. For each subtype:
   - Prediction=True  -> Healthy-like
   - Prediction=False -> Non-responsive
   - Mann-Whitney U test for every reaction
   - Benjamini-Hochberg FDR correction
   - Rank-biserial correlation

4. Save results to:
   results_18_04_2026/reaction_statistics/breast/<Drug>/
"""

import os
import re
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
from scipy.stats import spearmanr


combination_df = pd.read_csv(
    "/arf/scratch/acakmak/all_drug_combination_summary_dr_25072026_pathways.csv"
)

COMBINATIONS = (
    combination_df[
        ["drug1","drug2","combination"]
    ]
    .drop_duplicates()
)

N_FOLDS = 10
DISEASE = "breast"
pathway_path = "_pathways"

SUBTYPE_FILE = "/arf/home/acakmak/metabOmics-main/omicNetwork/Databases/CCLE/breast_results_with_subtypes.csv"

OUTPUT_ROOT = os.path.join(
    "results_18_04_2026",
    "reaction_statistics_pathway_breast_subtypes_combinations",
    DISEASE
)

AUC_FILE = "/arf/home/acakmak/metabOmics-main/omicNetwork/Databases/CCLE/drug_response_sample_auc_table.csv"

auc_df = pd.read_csv(AUC_FILE)

auc_df = auc_df[
    ["Disease", "Drug_ID", "SampleID", "AUC"]
]

auc_df["SampleID"] -= 53

auc_df = auc_df[auc_df["Disease"] == "breast"]


def load_diff_file(path):
    df = pd.read_csv(path)

    sample_ids = df["SampleID"].values

    drop_cols = [
        c for c in
        ["SampleID","Label","SampleIndex","Factor"]
        if c in df.columns
    ]

    X = df.drop(columns=drop_cols)

    transport_suffixes = (
        "tm","tl","te","tn",
        "tr","tx","tp","tv"
    )

    remove_cols = []

    for col in X.columns:

        if col.startswith(("EX_","DM_","SK_")):
            remove_cols.append(col)
            continue

        if col.endswith(transport_suffixes):
            remove_cols.append(col)
            continue

        if re.search(r"[A-Za-z0-9]t$", col):
            remove_cols.append(col)

    X = X.drop(columns=list(set(remove_cols)), errors="ignore")
    X = X.fillna(0)

    X.insert(0, "SampleID", sample_ids)

    return X


def rank_biserial(U, n1, n2):
    return 1 - (2 * U) / (n1 * n2)


print("Loading subtype file...")
clinical = pd.read_csv(SUBTYPE_FILE)

clinical = clinical.rename(columns={
    "Sample_ID": "SampleID",
    "Cancer Subtype": "Cancer_subtype"
})

clinical["SampleID"] -= 53

clinical = clinical[
    ["SampleID","Cancer_subtype","Prediction"]
].drop_duplicates()

os.makedirs(OUTPUT_ROOT, exist_ok=True)

for row in COMBINATIONS.itertuples():

    drug1 = row.drug1
    drug2 = row.drug2
    combination = row.combination

    print("="*80)
    print(combination)

    drug_frames = []
        
    drug1_auc = auc_df[
        auc_df["Drug_ID"] == drug1
    ].copy()
    
    drug2_auc = auc_df[
        auc_df["Drug_ID"] == drug2
    ].copy()


    comb_root = (
        f"results_18_04_2026/"
        f"results_with_18_04_2026_xgboost_"
        f"{DISEASE}_{combination}_combination_25072026/"
        f"{combination}{pathway_path}"
    )

    for fold in range(1, N_FOLDS+1):

        diff_file = os.path.join(
            comb_root,
            f"{combination}_fold_{fold}_test_pathway_scores.csv"
        )

        if not os.path.exists(diff_file):
            continue

        diff_df = load_diff_file(diff_file)

        merged = diff_df.merge(
            clinical,
            on="SampleID",
            how="inner"
        )
        print(f"Fold {fold}")
        print("Diff samples :", len(diff_df))
        print("Clinical     :", len(clinical))
        print("Merged       :", len(merged))
        print(merged["Cancer_subtype"].value_counts(dropna=False))

        merged["Fold"] = fold
        drug_frames.append(merged)

    if len(drug_frames) == 0:
        print("No data.")
        continue

    all_df = pd.concat(drug_frames, ignore_index=True)

    # remove duplicated samples if any
    all_df = all_df.drop_duplicates(subset="SampleID")
    
    print(f"{combination} - Before AUC merge: {len(all_df)}")
    print(f"{combination} - Drug1 AUC rows: {len(drug1_auc)}")
    print(f"{combination} - Drug2 AUC rows: {len(drug2_auc)}")
    
    all_df1 = all_df.merge(
        drug1_auc,
        on="SampleID",
        how="inner"
    )
    
    all_df2 = all_df.merge(
        drug2_auc,
        on="SampleID",
        how="inner"
    )

 
    print(f"{combination} - After AUC merge: {len(all_df1)}")
    print(f"{combination} - After AUC merge: {len(all_df2)}")

    
    reaction_cols = [
        c for c in all_df1.columns
        if c not in [
            "SampleID",
            "Cancer_subtype",
            "Prediction",
            "Fold",
            "Disease",
            "Drug_ID",
            "AUC"
        ]
    ]

    save_dir = os.path.join(
        OUTPUT_ROOT,
        combination
    )
    os.makedirs(save_dir, exist_ok=True)
    
    for subtype in sorted(all_df["Cancer_subtype"].dropna().unique()):

        sub1 = all_df1[
            all_df1["Cancer_subtype"] == subtype
        ].copy()
    
        sub2 = all_df2[
            all_df2["Cancer_subtype"] == subtype
        ].copy()
    
        if len(sub1) < 5 or len(sub2) < 5:
            continue
    
        results = []
    
        for rxn in reaction_cols:
            
            rho1, p1 = np.nan, np.nan
            rho2, p2 = np.nan, np.nan
            
            tmp1 = sub1[[rxn, "AUC"]].dropna()
            if len(tmp1) >= 5:
                rho1, p1 = spearmanr(tmp1[rxn], tmp1["AUC"])
            
            tmp2 = sub2[[rxn, "AUC"]].dropna()
            if len(tmp2) >= 5:
                rho2, p2 = spearmanr(tmp2[rxn], tmp2["AUC"])
            
            if (
                np.isnan(rho1)
                and
                np.isnan(rho2)
            ):
                continue
    
            results.append({

                "Pathway": rxn,
            
                "Drug1": drug1,
                "Drug2": drug2,
            
                "Drug1_rho": rho1,
                "Drug1_P": p1,
            
                "Drug2_rho": rho2,
                "Drug2_P": p2
            
            })


        if len(results) == 0:
            continue


        res = pd.DataFrame(results)

        valid = res["Drug1_P"].notna()
        
        res.loc[valid,"Drug1_FDR"] = multipletests(
            res.loc[valid,"Drug1_P"],
            method="fdr_bh"
        )[1]
        
        valid = res["Drug2_P"].notna()
        
        res.loc[valid,"Drug2_FDR"] = multipletests(
            res.loc[valid,"Drug2_P"],
            method="fdr_bh"
        )[1]
        
        
        res["Abs_rho"] = np.maximum(
            res["Drug1_rho"].abs(),
            res["Drug2_rho"].abs()
        )
        
        res["Best_FDR"] = np.minimum(
            res["Drug1_FDR"],
            res["Drug2_FDR"]
        )
        
        res = res.sort_values(
            ["Best_FDR","Abs_rho"],
            ascending=[True,False]
        )

        
        ####################################################
        # 1) TÜM REAKSİYONLAR
        ####################################################
        
        all_outfile = os.path.join(
            save_dir,
            f"{subtype}_all_pathways.csv"
        )
        
        res.to_csv(all_outfile, index=False)
        
        ####################################################
        # 2) GERÇEKTEN ANLAMLI OLANLAR
        ####################################################
        
        sig = res[
            (res["Drug1_FDR"] < 0.05) |
            (res["Drug2_FDR"] < 0.05)
        ]
        
        sig_outfile = os.path.join(
            save_dir,
            f"{subtype}_significant_pathways.csv"
        )
        
        sig.to_csv(sig_outfile, index=False)
        
        ####################################################
        # 3) HER DURUMDA EN İYİ 20 REAKSİYON
        ####################################################
        
        top20 = res.head(20)
        
        top20_outfile = os.path.join(
            save_dir,
            f"{subtype}_top20_pathways.csv"
        )
        
        top20.to_csv(top20_outfile, index=False)
        
        print(
            f"{combination} | {subtype} | "
            f"Samples={len(sub1)} "
            f"Significant={len(sig)} "
            f"Top20={len(top20)}"
        )

print("\nFinished.")
