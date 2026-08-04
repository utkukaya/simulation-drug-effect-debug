import os
import re
import joblib
import numpy as np
import pandas as pd
from sklearn.metrics import pairwise_distances

pathway_path = ""


DISEASES = [
    "breast",
    "ovarian_cancer",
    "coad",
    "lung_cancer",
    "esophagogastric_cancer",
    "small_cell_lung_cancer",
    "pdac"
]

all_distance_results = []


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
    
    N_FOLDS = 10
    
    
    # =====================================================
    # PATHS
    # =====================================================
    
    MODEL_DIR = (
        f"results_18_04_2026/"
        f"hyperparameter_fold_models_fast{pathway_path}/"
        f"{DISEASE}"
    )
    
    
    # =====================================================
    # HELPERS
    # =====================================================
    
    def load_diff_file(path, sample_col="SampleID"):
    
        df = pd.read_csv(path)
    
        sample_ids = df[sample_col].values
        y_true = df["Label"].values
    
        drop_cols = []
    
        for c in [
            sample_col,
            "Label",
            "SampleIndex",
            "Factor"
        ]:
            if c in df.columns:
                drop_cols.append(c)
    
        X = df.drop(columns=drop_cols)
    
        transport_suffixes = (
            "tm",
            "tl",
            "te",
            "tn",
            "tr",
            "tx",
            "tp",
            "tv"
        )
    
        remove_cols = []
    
        for col in X.columns:
    
            # Exchange reactions
            if col.startswith("EX_"):
                remove_cols.append(col)
                continue
    
            # Demand reactions
            if col.startswith("DM_"):
                remove_cols.append(col)
                continue
    
            # Sink reactions
            if col.startswith("SK_"):
                remove_cols.append(col)
                continue
    
            # Transport reactions
            if col.endswith(transport_suffixes):
                remove_cols.append(col)
                continue
    
            # Tek harf "t" ile biten transport reactionlar
            # (örn: 25HVITD3t)
            if re.search(r"[A-Za-z0-9]t$", col):
                remove_cols.append(col)
    
        remove_cols = list(set(remove_cols))
    
        print(f"Removed {len(remove_cols)} transport/exchange reactions")
    
    
        X = X.drop(
            columns=remove_cols,
            errors="ignore"
        )
    
        X = X.fillna(0)
    
        return df, X, y_true, sample_ids
    
    
    
    # =====================================================
    # MAIN
    # =====================================================
    
    for drug_id in DRUGS:
    
        print("\n" + "=" * 100)
        print("PROCESSING:", drug_id)
        print("=" * 100)
    
        drug_root = (
            f"results_18_04_2026/"
            f"results_with_18_04_2026_xgboost_"
            f"{DISEASE}_{drug_id}_new/"
            f"{drug_id}{pathway_path}"
        )
    
        if not os.path.exists(drug_root):
    
            print("Missing folder:", drug_root)
            continue
    
        
    
        for fold in range(1, N_FOLDS + 1):
    
            print(f"\nFold {fold}")
    
            model_path = os.path.join(
                MODEL_DIR,
                f"best_model_fold_{fold}.pkl"
            )
    
            classified_file = os.path.join(
                MODEL_DIR,
                f"classified_indices_fold_{fold}.txt"
            )
    
            baseline_root = (
                f"results_18_04_2026/"
                f"results_with_18_04_2026_xgboost_{DISEASE}_new{pathway_path}"
            )

            train_diff_file = os.path.join(
                baseline_root,
                f"react_diff_scores_train_fold_{fold}.csv"
            )

            if not os.path.exists(train_diff_file):
                print("Missing train diff:", train_diff_file)
                continue

            diff_score_file = os.path.join(
                drug_root,
                f"{drug_id}_fold_{fold}_test_diff_scores.csv"
            )
    
            if not os.path.exists(model_path):
                print("Missing model:", model_path)
                continue
    
            if not os.path.exists(diff_score_file):
                print("Missing diff score:", diff_score_file)
                continue
    

            train_df, X_train, y_train, train_ids = load_diff_file(
                train_diff_file, 
                sample_col="SampleIndex"
            )

            healthy_group = X_train[
                y_train == 1
            ].values

            cancer_group = X_train[
                y_train == 0
            ].values

            print("Healthy:", healthy_group.shape)
            print("Cancer :", cancer_group.shape)
            


    
            # ============================================
            # LOAD DRUG DIFF SCORES
            # ============================================
            drug_df, X, y_true, sample_ids = load_diff_file(
                diff_score_file
            )
          

            from sklearn.metrics import pairwise_distances

            # ==========================================================
            # Pairwise distances
            # ==========================================================

            healthy_cos = pairwise_distances(
                X.values,
                healthy_group,
                metric="cosine"
            )

            cancer_cos = pairwise_distances(
                X.values,
                cancer_group,
                metric="cosine"
            )

            healthy_euc = pairwise_distances(
                X.values,
                healthy_group,
                metric="euclidean"
            )

            cancer_euc = pairwise_distances(
                X.values,
                cancer_group,
                metric="euclidean")
            

            distance_df = pd.DataFrame({

                "SampleID": sample_ids,

                # Healthy Cosine
                "HealthyCosMean":
                    healthy_cos.mean(axis=1),

                "HealthyCosMedian":
                    np.median(
                        healthy_cos,
                        axis=1
                    ),

                "HealthyCosStd":
                    healthy_cos.std(axis=1),

                # Cancer Cosine
                "CancerCosMean":
                    cancer_cos.mean(axis=1),

                "CancerCosMedian":
                    np.median(
                        cancer_cos,
                        axis=1
                    ),

                "CancerCosStd":
                    cancer_cos.std(axis=1),

                # Healthy Euclidean
                "HealthyEucMean":
                    healthy_euc.mean(axis=1),

                "HealthyEucMedian":
                    np.median(
                        healthy_euc,
                        axis=1
                    ),

                "HealthyEucStd":
                    healthy_euc.std(axis=1),

                # Cancer Euclidean
                "CancerEucMean":
                    cancer_euc.mean(axis=1),

                "CancerEucMedian":
                    np.median(
                        cancer_euc,
                        axis=1
                    ),

                "CancerEucStd":
                    cancer_euc.std(axis=1)

            })



            distance_df["DeltaCosMean"] = (
                distance_df["CancerCosMean"]
                -
                distance_df["HealthyCosMean"]
            )

            distance_df["DeltaCosMedian"] = (
                distance_df["CancerCosMedian"]
                -
                distance_df["HealthyCosMedian"]
            )

            distance_df["DeltaEucMean"] = (
                distance_df["CancerEucMean"]
                -
                distance_df["HealthyEucMean"]
            )

            distance_df["DeltaEucMedian"] = (
                distance_df["CancerEucMedian"]
                -
                distance_df["HealthyEucMedian"]
            )

            prediction_file = os.path.join(
                drug_root,
                f"{drug_id}_fold_{fold}_predictions.csv"
            )

            prediction_df = pd.read_csv(prediction_file)

            distance_df = distance_df.merge(
                prediction_df[
                    [
                        "SampleID",
                        "TrueLabel",
                        "PredictedLabel",
                        "CancerToHealthy"
                    ]
                ],
                on="SampleID",
                how="inner"
            )

            distance_df["Disease"] = DISEASE
            distance_df["Drug"] = drug_id
            distance_df["Fold"] = fold

            # İstersen kolon sırasını düzenle
            distance_df = distance_df[
                [
                    "Disease",
                    "Drug",
                    "Fold",
                    "SampleID",
                    "TrueLabel",
                    "PredictedLabel",
                    "CancerToHealthy",

                    "HealthyCosMean",
                    "HealthyCosMedian",
                    "HealthyCosStd",

                    "CancerCosMean",
                    "CancerCosMedian",
                    "CancerCosStd",

                    "HealthyEucMean",
                    "HealthyEucMedian",
                    "HealthyEucStd",

                    "CancerEucMean",
                    "CancerEucMedian",
                    "CancerEucStd",

                    "DeltaCosMean",
                    "DeltaCosMedian",

                    "DeltaEucMean",
                    "DeltaEucMedian"
                ]
            ]

            all_distance_results.append(distance_df)
                                                


# ====================================================
# SAVE ALL DISTANCES
# ====================================================

if len(all_distance_results) > 0:

    final_distance_df = pd.concat(
        all_distance_results,
        ignore_index=True
    )

    distance_file = os.path.join(
        f"all_distance.csv"
    )

    final_distance_df.to_csv(
        distance_file,
        index=False
    )

    print(
        f"Saved distance file: {distance_file}"
    )