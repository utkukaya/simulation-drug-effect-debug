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

DRUGS = [
    "DB00544","DB00563","DB00675","DB00783",
    "DB00990","DB12015","DB00848","DB09343"
]

N_FOLDS = 10
DISEASE = "breast"
pathway_path = "_pathways"

SUBTYPE_FILE = "/arf/home/acakmak/metabOmics-main/omicNetwork/Databases/CCLE/breast_results_with_subtypes.csv"

OUTPUT_ROOT = os.path.join(
    "results_18_04_2026",
    "reaction_statistics_pathway_breast_subtypes",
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

for drug in DRUGS:

    print("="*80)
    print(drug)

    drug_frames = []
    
    drug_auc = auc_df[
        auc_df["Drug_ID"] == drug
    ].copy()

    drug_root = (
        f"results_18_04_2026/"
        f"results_with_18_04_2026_xgboost_"
        f"{DISEASE}_{drug}_new/"
        f"{drug}{pathway_path}"
    )

    for fold in range(1, N_FOLDS+1):

        diff_file = os.path.join(
            drug_root,
            f"{drug}_fold_{fold}_test_pathway_scores.csv"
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
    
    print(f"{drug} - Before AUC merge: {len(all_df)}")
    print(f"{drug} - AUC rows: {len(drug_auc)}")
    
    all_df = all_df.merge(
        drug_auc,
        on="SampleID",
        how="inner"
    )
    
    print(f"{drug} - After AUC merge: {len(all_df)}")

    
    reaction_cols = [
        c for c in all_df.columns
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

    save_dir = os.path.join(OUTPUT_ROOT, drug)
    os.makedirs(save_dir, exist_ok=True)
    
    for subtype in sorted(all_df["Cancer_subtype"].dropna().unique()):

        sub = all_df[
            all_df["Cancer_subtype"] == subtype
        ].copy()
    
        if len(sub) < 5:
            continue
    
        results = []
    
        for rxn in reaction_cols:
    
            tmp = sub[[rxn, "AUC"]].dropna()
    
            if len(tmp) < 5:
                continue
    
            rho, p = spearmanr(
                tmp[rxn],
                tmp["AUC"]
            )
            
            if np.isnan(rho) or np.isnan(p):
                continue
    
            results.append({
                "Pathway": rxn,
                "Spearman_rho": rho,
                "P-value": p
            })


        if len(results) == 0:
            continue


        res = pd.DataFrame(results)

        res["FDR"] = multipletests(
            res["P-value"],
            method="fdr_bh"
        )[1]
        
        res["Abs_rho"] = res["Spearman_rho"].abs()
        
        res = res.sort_values(
            by=["FDR","Abs_rho"],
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
        
        sig = res[res["FDR"] < 0.05].copy()
        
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
            f"{drug} | {subtype} | "
            f"Samples={len(sub)} "
            f"Significant={len(sig)} "
            f"Top20={len(top20)}"
        )

print("\nFinished.")
