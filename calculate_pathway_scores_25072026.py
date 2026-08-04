import os
import pandas as pd
from collections import defaultdict
from cobra.io import load_matlab_model
from itertools import combinations

# ==========================================
# CONFIG
# ==========================================

RECON3D_PATH = "/arf/home/acakmak/metabOmics-main/datasets/network_models/Recon3DModel_301.mat"

DISEASES = [
    "breast",
    "ovarian_cancer",
    "coad",
    "lung_cancer",
    "esophagogastric_cancer",
    "small_cell_lung_cancer",
    "pdac"
]


for DISEASE in DISEASES:
    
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
    drug_pairs = list(combinations(DRUGS, 2))
    
    N_FOLDS = 10
    
    
    # ==========================================
    # REACTION -> PATHWAY
    # ==========================================
    
    def build_pathway_mapping():
    
        model = load_matlab_model(
            RECON3D_PATH
        )
    
        pathway_map = defaultdict(list)
    
        for rxn in model.reactions:
    
            if rxn.subsystem is None:
                continue
    
            pathway_map[
                rxn.subsystem
            ].append(
                rxn.id
            )
    
        return pathway_map
    
    
    # ==========================================
    # REACTION -> PATHWAY SCORES
    # ==========================================
    
    def calculate_pathway_scores(
        reaction_df,
        pathway_map
    ):
    
        meta_cols = []
    
        for c in [
            "Label",
            "SampleID",
            "Sample_ID",
            "SampleIndex",
            "Factor"
        ]:
    
            if c in reaction_df.columns:
                meta_cols.append(c)
    
        pathway_df = pd.DataFrame(
            index=reaction_df.index
        )
    
        for pathway, reactions in pathway_map.items():
    
            reactions = [
                r
                for r in reactions
                if r in reaction_df.columns
            ]
    
            if len(reactions) == 0:
                continue
    
            pathway_df[pathway] = (
                reaction_df[
                    reactions
                ]
                .abs()
                .mean(axis=1)
            )
    
        for c in meta_cols:
    
            pathway_df[c] = reaction_df[c]
    
        return pathway_df
    
    
    # ==========================================
    # MAIN
    # ==========================================
    
    pathway_map = build_pathway_mapping()
    
    for drug1, drug2 in drug_pairs:

        pair_name = f"{drug1}__{drug2}"
    
        print("\n")
        print("=" * 80)
        print(pair_name)
        print("=" * 80)
    
    
        drug_root = (
            f"results_18_04_2026/"
            f"results_with_18_04_2026_xgboost_"
            f"{DISEASE}_{pair_name}_combination_25072026/"
            f"{pair_name}"
        )

        pathway_root = drug_root + "_pathways"
        
        os.makedirs(
            pathway_root,
            exist_ok=True
        )
    
        if not os.path.exists(drug_root):
            continue
    
        for fold in range(1, N_FOLDS + 1):
    
            diff_file = os.path.join(
                drug_root,
                f"{pair_name}_fold_{fold}_test_diff_scores.csv"
            )
    
            if not os.path.exists(diff_file):
                continue
    
            print(
                f"Processing fold {fold}"
            )
    
            reaction_df = pd.read_csv(
                diff_file
            )
    
            pathway_df = (
                calculate_pathway_scores(
                    reaction_df,
                    pathway_map
                )
            )
    
            output_file = os.path.join(
                pathway_root,
                f"{pair_name}_fold_{fold}_test_pathway_scores.csv"
            )
            
            pathway_df.to_csv(
                output_file,
                index=False
            )
    
            print(
                "Saved:",
                output_file
            )
            
            # ==========================================
            # BASELINE (NO DRUG)
            # ==========================================
            
            print("\n")
            print("=" * 80)
            print("BASELINE")
            print("=" * 80)
            
            baseline_root = (
                f"results_18_04_2026/"
                f"results_with_18_04_2026_xgboost_{DISEASE}_new_25072026"
            )
            
            baseline_pathway_root = (
                baseline_root + "_pathways"
            )
            
            os.makedirs(
                baseline_pathway_root,
                exist_ok=True
            )
            
            for fold in range(1, N_FOLDS + 1):
            
                for split in ["train", "test"]:
            
                    diff_file = os.path.join(
                        baseline_root,
                        f"react_diff_scores_{split}_fold_{fold}.csv"
                    )
            
                    if not os.path.exists(diff_file):
                        continue
            
                    print(
                        f"Processing baseline "
                        f"{split} fold {fold}"
                    )
            
                    reaction_df = pd.read_csv(
                        diff_file
                    )
            
                    pathway_df = (
                        calculate_pathway_scores(
                            reaction_df,
                            pathway_map
                        )
                    )
            
                    output_file = os.path.join(
                        baseline_pathway_root,
                        f"pathway_scores_{split}_fold_{fold}.csv"
                    )
            
                    pathway_df.to_csv(
                        output_file,
                        index=False
                    )
            
                    print(
                        "Saved:",
                        output_file
                    )
    
    print("\nDONE")