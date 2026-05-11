import os
import re
import numpy as np
import pandas as pd
import joblib
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import LabelEncoder
from preprocessing import *
from preprocessing.metabolitics_pipeline import MetaboliticsPipeline
from sklearn_utils.utils import SkUtilsIO
from sklearn_utils.preprocessing import FeatureRenaming, FoldChangeScaler
from utils import load_metabolite_mapping


def save_diff_scores_with_ids(X_diff, y, sample_indices, output_folder, drug_id, fold_num, set_name):
    """Diff scoreları sample ID, class label ve feature’larla birlikte kaydeder."""
    df = pd.DataFrame(X_diff)
    df["SampleID"] = sample_indices
    df["Label"] = y
    cols = ["SampleID", "Label"] + [c for c in df.columns if c not in ["SampleID", "Label"]]
    df = df[cols]

    # Dosya yolları
    txt_path = os.path.join(output_folder, f"{drug_id}_fold_{fold_num}_{set_name}_diff_scores.txt")
    csv_path = os.path.join(output_folder, f"{drug_id}_fold_{fold_num}_{set_name}_diff_scores.csv")

    # TXT olarak
    with open(txt_path, "w") as f:
        f.write(df.to_string(index=False))

    # CSV olarak
    df.to_csv(csv_path, index=False)
    print(f"✅ Saved {set_name} diff scores for fold {fold_num}: {csv_path}")


def evaluate_and_save_predictions(model_path, X_test_diff, y_test, drug_folder, test_indices):
    """Verilen model ile tahmin yapar ve sonuçları txt olarak kaydeder."""
    if not os.path.exists(model_path):
        print(f"⚠️ Model bulunamadı: {model_path}")
        return

    # Modeli yükle
    model = joblib.load(model_path)

    # Tahmin yap
    y_pred = model.predict(X_test_diff)

    # Sonuçları yaz
    # with open(output_file, "w") as f:
    #     for i, (true, pred) in enumerate(zip(y_test, y_pred)):
    #         f.write(f"Sample {i}: True = {true}, Pred = {pred}\n")
    #     same_preds = sum(np.array(y_pred) == np.array(y_test))
    #     f.write(f"\n✅ Same predictions as before: {same_preds}/{len(y_test)}\n")

    # print(f"📄 Predictions saved: {output_file}")
    
    output_file = os.path.join(drug_folder, f"retest_results_fold_{fold_num}.txt")
    with open(output_file, "w") as f:
        for i, idx in enumerate(test_indices):
            f.write(f"Index {idx}: True Label = {y_test[idx]}, Predicted = {y_pred[i]}\n")
        same_preds = sum([1 for i, v in enumerate(y_pred) if v == y_test[idx]])
        f.write(f"\nSame predictions as before: {same_preds}/{len(test_indices)}\n")

    print(f"✅ Saved: {output_file}")

def extract_correctly_predicted_cancer_indices(file_path):
    with open(file_path, "r") as f:
        content = f.read()
    match = re.search(r"Correctly predicted cancer test indices: \[([^\]]*)\]", content)
    if not match:
        raise ValueError(f"'{file_path}' içinde 'Correctly predicted cancer test indices' kısmı bulunamadı.")
    indices = [int(x.strip()) for x in match.group(1).split(",") if x.strip().isdigit()]
    return indices

if __name__ == "__main__":
    # === 1. İlaç verisini yükle ===
    drugs_df = pd.read_csv(
        "/arf/home/acakmak/metabOmics-main/omicNetwork/Databases/final_parsed_data_with_just_short_indications.csv"
    )
    coad_drugs_df = drugs_df[drugs_df["Short Indications"].str.contains("colorectal", case=False, na=False)]

    # === 2. Omik verilerini yükle ===
    X_breast, y_breast = SkUtilsIO(
        "/arf/home/acakmak/metabOmics-main/omicNetwork/Databases/metabData_coad.csv"
    ).from_csv(label_column="Factors")
    X_tr, y_tr = SkUtilsIO(
        "/arf/home/acakmak/metabOmics-main/omicNetwork/Databases/geneData_coad.csv"
    ).from_csv(label_column="Factors")

    # label_encoder = LabelEncoder()
    # label_encoder.fit(y_breast)

    # === 3. Metabolit eşleştirme ===
    print("🔹 Mapping metabolites...")
    name_mapping_transformer = FeatureRenaming(load_metabolite_mapping("new-synonym", X_breast, "Coad_Cancer"))
    X_breast_mapped = name_mapping_transformer.fit_transform(X_breast, y_breast)

    # === 4. FoldChange normalize et ===
    
    # === 5. Ana sonuç klasörünü oluştur ===
    base_results_dir = "results_with_drug_folded_model_test_09_01_2026_no_drug"
    # base_results_dir = "results_with_drug_folded_model_test_05_01_2026_th_01_DB00002"
    os.makedirs(base_results_dir, exist_ok=True)

    # === 6. Stratified K-Fold başlat ===
    n_splits = 10
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=43)

    # === 7. Her ilaç için döngü ===
    drug_id = "DB00002"
    # for drug_id in coad_drugs_df["DrugBank ID"].unique():
    print(f"\n==============================")
    print(f"💊 Processing drug: {drug_id}")
    print(f"==============================")

    # 🔹 Her ilaç için klasör oluştur
    drug_folder = os.path.join(base_results_dir, drug_id)
    os.makedirs(drug_folder, exist_ok=True)

    # Transformerlar
    # metabolitics_transformer = MetaboliticsTransformer(drug=[drug_id])
    metabolitics_transformer = MetaboliticsTransformer()
    diff_score_pipe = MetaboliticsPipeline(["reaction-diff"])

    # === K-Fold döngüsü ===
    # for fold_num, (train_index, test_index) in enumerate(skf.split(X_breast_scaled, y_breast), start=1):
    for fold_num, (train_index, test_index) in enumerate(skf.split(X_breast, y_breast), start=1):
        y_train = [y_breast[i] for i in train_index]
        y_test = [y_breast[i] for i in test_index]

        fold_change_scaler_metab = FoldChangeScaler("healthy")
        fold_change_scaler_gene = FoldChangeScaler("healthy")

        X_breast_train_scaled = fold_change_scaler_metab.fit_transform(X=[X_breast_mapped[i] for i in train_index], y=y_train)
        X_tr_train_scaled = fold_change_scaler_gene.fit_transform(X=[X_tr[i] for i in train_index], y=y_train)
        
        X_breast_test_scaled = fold_change_scaler_metab.transform([X_breast_mapped[i] for i in test_index])
        X_tr_test_scaled = fold_change_scaler_gene.transform([X_tr[i] for i in test_index])
                
        # X_breast_scaled = fold_change_scaler_metab.fit_transform(X_breast_mapped, y_breast)
        # X_tr_scaled = fold_change_scaler_gene.fit_transform(X_tr, y_breast)


        print(f"\n-- Fold {fold_num}/{n_splits} --")

        # Train/test böl
        # X_breast_train = [X_breast_train_scaled[i] for i in train_index]
        # X_tr_train = [X_tr_scaled[i] for i in train_index]
        # y_train = [y_breast[i] for i in train_index]

        # X_breast_test = [X_breast_test_scaled[i] for i in test_index]
        # X_tr_test = [X_tr_scaled[i] for i in test_index]
        # y_test = [y_breast[i] for i in test_index]

        # --- Train diff score ---
        X_train_transformed = metabolitics_transformer.transform(X=X_breast_train_scaled, X_tr=X_tr_train_scaled, y=y_train)
        X_train_diff = diff_score_pipe.fit_transform(X=X_train_transformed, y=y_train)

        # --- Test diff score ---
        X_test_transformed = metabolitics_transformer.transform(X=X_breast_test_scaled, X_tr=X_tr_test_scaled, y=y_test)
        X_test_diff = diff_score_pipe.transform(X=X_test_transformed)

        # --- Diff scoreları kaydet ---
        save_diff_scores_with_ids(X_train_diff, y_train, train_index, drug_folder, drug_id, fold_num, "train")
        save_diff_scores_with_ids(X_test_diff, y_test, test_index, drug_folder, drug_id, fold_num, "test")

        # --- Modeli yükle ve test et ---
        model_path = f"/arf/scratch/acakmak/results_with_lr_23-12-2025_c_8/model_fold_{fold_num}.pkl"
        output_file = os.path.join(drug_folder, f"{drug_id}_fold_{fold_num}_predictions.txt")

        classified_file = f"/arf/scratch/acakmak/results_with_lr_23-12-2025_c_8/classified_indices_fold_{fold_num}.txt"
        test_indices = extract_correctly_predicted_cancer_indices(classified_file)
        evaluate_and_save_predictions(model_path, X_test_diff, y_breast, drug_folder, test_indices)
