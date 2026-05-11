import os
import re
import numpy as np
import pandas as pd
import joblib
from preprocessing import *
from preprocessing.metabolitics_pipeline import MetaboliticsPipeline
from sklearn_utils.utils import SkUtilsIO
from sklearn_utils.preprocessing import FeatureRenaming, FoldChangeScaler
from utils import load_metabolite_mapping
from sklearn.preprocessing import LabelEncoder


def extract_correctly_predicted_cancer_indices(file_path):
    with open(file_path, "r") as f:
        content = f.read()
    match = re.search(r"Correctly predicted cancer test indices: \[([^\]]*)\]", content)
    if not match:
        raise ValueError(f"'{file_path}' içinde 'Correctly predicted cancer test indices' kısmı bulunamadı.")
    indices = [int(x.strip()) for x in match.group(1).split(",") if x.strip().isdigit()]
    return indices


if __name__ == "__main__":
    drugs_df = pd.read_csv(
        "/ari/users/scelik/metabOmics-main-local/omicNetwork/Databases/final_parsed_data_with_just_short_indications.csv"
    )
    breast_drugs_df = drugs_df[drugs_df["Short Indications"].str.contains("colorectal", case=False, na=False)]

    # === 1. Veriyi yükle ===
    X_breast, y_breast = SkUtilsIO(
        "/ari/users/scelik/metabOmics-main-local/omicNetwork/Databases/metabData_coad.csv"
    ).from_csv(label_column="Factors")
    X_tr, y_tr = SkUtilsIO(
        "/ari/users/scelik/metabOmics-main-local/omicNetwork/Databases/geneData_coad.csv"
    ).from_csv(label_column="Factors")

    label_encoder = LabelEncoder()
    label_encoder.fit(y_breast)

    # === 2. Her ilaç için döngü ===
    for drug_id in breast_drugs_df["DrugBank ID"].unique():
        print(f"\n=== Processing {drug_id} ===")

        # 🔹 Her drug_id için klasör oluştur
        drug_folder = os.path.join("retest_results", drug_id)
        os.makedirs(drug_folder, exist_ok=True)

        # Pipeline ve transformer’ları oluştur
        metabolitics_transformer = MetaboliticsTransformer(drug=[drug_id])
        diff_score_pipe = MetaboliticsPipeline(["reaction-diff"])

        # === 4. FoldChange normalize et ===
        fold_change_scaler_metab = FoldChangeScaler("healthy")
        fold_change_scaler_gene = FoldChangeScaler("healthy")
        X_breast_scaled = fold_change_scaler_metab.fit_transform(X_breast, y_breast)
        X_tr_scaled = fold_change_scaler_gene.fit_transform(X_tr, y_breast)

        # === 5. Diff score hesapla ===
        X_all_transformed = metabolitics_transformer.transform(X=X_breast_scaled, X_tr=X_tr_scaled, y=y_breast)
        X_all_diff = diff_score_pipe.fit_transform(X=X_all_transformed, y=y_breast)
        # === 3. Her fold için döngü ===
        for fold_num in range(1, 11):  # Fold 1'den 10'a
            print(f"\n-- Fold {fold_num} --")

            model_path = f"model_results/coad_model_fold_{fold_num}.pkl"
            classified_file = f"model_results/classified_indices_{fold_num}_results.txt"

            if not os.path.exists(model_path):
                print(f"⚠️ Model bulunamadı: {model_path}")
                continue
            if not os.path.exists(classified_file):
                print(f"⚠️ Classified file bulunamadı: {classified_file}")
                continue

            ml_pipeline = joblib.load(model_path)
            test_indices = extract_correctly_predicted_cancer_indices(classified_file)
            print(f"Loaded correctly predicted test indices: {test_indices}")

            # Test örneklerini al
            X_test_diff = [X_all_diff[i] for i in test_indices]
            y_test = [y_breast[i] for i in test_indices]

            # === 6. Model tahmini ===
            y_pred = ml_pipeline.predict(X_test_diff)

            # === 7. Sonuçları drug klasörüne kaydet ===
            output_file = os.path.join(drug_folder, f"retest_results_fold_{fold_num}.txt")
            with open(output_file, "w") as f:
                for i, idx in enumerate(test_indices):
                    f.write(f"Index {idx}: True Label = {y_test[i]}, Predicted = {y_pred[i]}\n")
                same_preds = sum([1 for i, v in enumerate(y_pred) if v == y_test[i]])
                f.write(f"\nSame predictions as before: {same_preds}/{len(test_indices)}\n")

            print(f"✅ Saved: {output_file}")
