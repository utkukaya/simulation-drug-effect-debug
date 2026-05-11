import os
import numpy as np
import pandas as pd
import joblib
from preprocessing import *
from preprocessing.metabolitics_pipeline import MetaboliticsPipeline
import json
from sklearn_utils.preprocessing import *
from utils import load_metabolite_mapping
from sklearn_utils.utils import SkUtilsIO
from sklearn_utils.preprocessing import FeatureRenaming
from sklearn.pipeline import Pipeline
from sklearn.decomposition import PCA
from sklearn.feature_extraction import DictVectorizer
from sklearn.preprocessing import StandardScaler, LabelEncoder
from sklearn.metrics import f1_score
from sklearn.model_selection import StratifiedKFold
from xgboost import XGBClassifier
from sklearn.linear_model import LogisticRegression
import time, psutil, os


def record_classification_indices(y_true, y_pred, indices, file_obj, set_name, label_encoder=None):
    if label_encoder is not None:
        y_true = label_encoder.inverse_transform(y_true)
        y_pred = label_encoder.inverse_transform(y_pred)

    misclassified = [indices[i] for i, (t, p) in enumerate(zip(y_true, y_pred)) if t != p]
    correctly_classified = [indices[i] for i, (t, p) in enumerate(zip(y_true, y_pred)) if t == p]
    correctly_predicted_healthy = [indices[i] for i, (t, p) in enumerate(zip(y_true, y_pred)) if t == p and t == "healthy"]
    correctly_predicted_cancer = [indices[i] for i, (t, p) in enumerate(zip(y_true, y_pred)) if t == p and t == "c"]

    file_obj.write(f"\n=== {set_name.upper()} SET ===\n")
    file_obj.write(f"Misclassified {set_name} indices: {misclassified}\n")
    file_obj.write(f"Correctly classified {set_name} indices: {correctly_classified}\n")
    file_obj.write(f"Correctly predicted healthy {set_name} indices: {correctly_predicted_healthy}\n")
    file_obj.write(f"Correctly predicted cancer {set_name} indices: {correctly_predicted_cancer}\n")

# === Diff score'ları DataFrame olarak kaydet ===
def save_diff_scores(diff_scores, indices, y_labels, filename):
    # Eğer diff_scores dict'lerden oluşuyorsa DataFrame'e çevir
    if isinstance(diff_scores, list) and isinstance(diff_scores[0], dict):
        df = pd.DataFrame(diff_scores)
    elif isinstance(diff_scores, np.ndarray):
        df = pd.DataFrame(diff_scores)
    elif isinstance(diff_scores, pd.DataFrame):
        df = diff_scores.copy()
    else:
        # Emin olamazsak stringe çevirme fallback
        with open(filename, "w") as f:
            f.write(str(diff_scores))
        return

    # Index ve label bilgilerini ekle
    df.insert(0, "SampleIndex", indices)
    df.insert(1, "Label", y_labels)
    df.to_csv(filename, index=False)

def diff_to_df(diff_scores, feature_order=None):
    """
    diff_scores: list[dict] veya DataFrame
    feature_order: train sırasında kaydedilen kolon sırası
    """
    if isinstance(diff_scores, pd.DataFrame):
        df = diff_scores.copy()
    else:
        df = pd.DataFrame(diff_scores)

    df = df.fillna(0.0)

    if "Sample_ID" in df.columns:
        df = df.drop(columns=["Sample_ID"])

    # 🔥 Factor varsa onu da güvenlik için drop edebilirsin
    if "Factor" in df.columns:
        df = df.drop(columns=["Factor"])

    if feature_order is not None:
        df = df.reindex(columns=feature_order, fill_value=0.0)

    return df



if __name__ == "__main__":


    # results_dir = "results_with_lr_23_03_2026_xgboost_pdac"
    # drug_id = "DB00675"
    disease = "mature_b_cell"
    drugs = ["DB00675", "DB00544", "DB00563"]
    for drug_id in drugs:
        results_dir = f"results_31_03_2026/results_with_xgboost_04_04_2026_xgboost_{disease}_just_metab_with_drug_{drug_id}_new"
        os.makedirs(results_dir, exist_ok=True)

        # === Veri okuma ===
        X_breast, y_breast = SkUtilsIO(f"/arf/home/acakmak/metabOmics-main/omicNetwork/Databases/CCLE/{disease}_merged_metabData_1.csv").from_csv(label_column='Factors')
        X_tr, y_tr = SkUtilsIO(f"/arf/home/acakmak/metabOmics-main/omicNetwork/Databases/CCLE/{disease}_merged_geneData_1.csv").from_csv(label_column='Factors')

        y_breast_binary = [
            "healthy" if label == "healthy" else "c"
            for label in y_breast
        ]

        drugs_df = pd.read_csv("/arf/home/acakmak/metabOmics-main/omicNetwork/Databases/final_parsed_data_with_just_short_indications.csv")
        drugs = list(drugs_df["DrugBank ID"].unique())
        print("Number of drugs:", len(drugs))

        name_mapping_transformer = FeatureRenaming(load_metabolite_mapping("new-synonym", X_breast, "Pdac_Cancer"))
        X_breast_mapped = name_mapping_transformer.fit_transform(X_breast, y_breast_binary)
        print("Number of matched metabolite:", len(X_breast_mapped[0]))

        metabolitics_transformer = MetaboliticsTransformer(drug=[drug_id])
        diff_score_pipe = MetaboliticsPipeline(['reaction-diff'])

        train_scores_res, test_scores_res = [], []

        error_log_path = os.path.join(results_dir, f"{disease}_react_error_v0.txt")
        scores_path = os.path.join(results_dir, f"scores_react_{disease}_v0_normal.txt")

        
        count = 1
        with open(error_log_path, 'w') as error_file:

            print("geldi 2")
            # === Fold Change Scaling ===
            fold_change_scaler_metab = FoldChangeScaler('healthy')
            fold_change_scaler_gene = FoldChangeScaler('healthy')
            print("geldi 3")
            # X_breast_train_scaled = fold_change_scaler_metab.fit_transform([X_breast_mapped[i] for i in train_index], y_train)
            X_breast_train_scaled = fold_change_scaler_metab.fit_transform(X=X_breast_mapped, y=y_breast_binary)
            # X_tr_scaled = fold_change_scaler_gene.fit_transform([X_tr[i] for i in train_index], y_train)
            X_tr_scaled = fold_change_scaler_gene.fit_transform(X=X_tr, y=y_breast_binary)
            print("geldi 4")
            # === Metabolitics işlemleri ===
            X_train_transformed = metabolitics_transformer.transform(X=X_breast_train_scaled, X_tr=X_tr_scaled, y=y_breast_binary)
            print("metabolitics_transformer completed")
            X_train_diff = diff_score_pipe.fit_transform(X=X_train_transformed, y=y_breast_binary)

            save_diff_scores(
                X_train_diff, np.arange(len(X_breast)), y_breast_binary, 
                os.path.join(results_dir, f"react_diff_scores_train_fold_{count}.csv")
            )