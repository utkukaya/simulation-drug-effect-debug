# # import os
# # import re
# # import numpy as np
# # import pandas as pd
# # import joblib
# # from preprocessing import *
# # from preprocessing.metabolitics_pipeline import MetaboliticsPipeline
# # from sklearn_utils.utils import SkUtilsIO
# # from sklearn_utils.preprocessing import FeatureRenaming, FoldChangeScaler
# # from utils import load_metabolite_mapping
# # from sklearn.preprocessing import LabelEncoder


# # def extract_correctly_predicted_cancer_indices(file_path):
# #     """Dosyadan 'Correctly predicted cancer test indices' kısmını okur."""
# #     with open(file_path, "r") as f:
# #         content = f.read()
# #     match = re.search(r"Correctly predicted cancer test indices: \[([^\]]*)\]", content)
# #     if not match:
# #         raise ValueError(f"'{file_path}' içinde 'Correctly predicted cancer test indices' kısmı bulunamadı.")
# #     indices = [int(x.strip()) for x in match.group(1).split(",") if x.strip().isdigit()]
# #     return indices


# # def save_diff_scores(diff_data, output_folder, drug_id):
# #     """Diff score çıktısını hem txt hem csv olarak kaydeder."""
# #     txt_path = os.path.join(output_folder, f"{drug_id}_reaction_diff_scores.txt")
# #     csv_path = os.path.join(output_folder, f"{drug_id}_reaction_diff_scores.csv")

# #     try:
# #         # TXT olarak kaydet
# #         with open(txt_path, "w") as f:
# #             f.write(str(diff_data))

# #         # CSV olarak kaydet
# #         if isinstance(diff_data, list):
# #             if len(diff_data) > 0 and isinstance(diff_data[0], dict):
# #                 df = pd.DataFrame(diff_data)
# #             else:
# #                 df = pd.DataFrame(diff_data)
# #         elif isinstance(diff_data, dict):
# #             df = pd.DataFrame([diff_data])
# #         elif isinstance(diff_data, pd.DataFrame):
# #             df = diff_data
# #         else:
# #             df = pd.DataFrame({"diff_scores": [str(diff_data)]})

# #         df.to_csv(csv_path, index=False)
# #         print(f"✅ Diff scores saved as CSV: {csv_path}")

# #     except Exception as e:
# #         print(f"⚠️ Diff score kaydedilemedi ({drug_id}): {e}")


# # if __name__ == "__main__":
# #     # === 1. İlaç verisini yükle ===
# #     drugs_df = pd.read_csv(
# #         "/ari/users/scelik/metabOmics-main-local/omicNetwork/Databases/final_parsed_data_with_just_short_indications.csv"
# #     )
# #     coad_drugs_df = drugs_df[drugs_df["Short Indications"].str.contains("colorectal", case=False, na=False)]

# #     # === 2. Omik verilerini yükle ===
# #     X_breast, y_breast = SkUtilsIO(
# #         "/ari/users/scelik/metabOmics-main-local/omicNetwork/Databases/metabData_coad.csv"
# #     ).from_csv(label_column="Factors")
# #     X_tr, y_tr = SkUtilsIO(
# #         "/ari/users/scelik/metabOmics-main-local/omicNetwork/Databases/geneData_coad.csv"
# #     ).from_csv(label_column="Factors")

# #     label_encoder = LabelEncoder()
# #     label_encoder.fit(y_breast)

# #     # === 3. Metabolit eşleştirme ===
# #     print("🔹 Mapping metabolites...")
# #     name_mapping_transformer = FeatureRenaming(load_metabolite_mapping("new-synonym", X_breast, "Coad_Cancer"))
# #     X_breast_mapped = name_mapping_transformer.fit_transform(X_breast, y_breast)

# #     # === 4. FoldChange normalize et ===
# #     fold_change_scaler_metab = FoldChangeScaler("healthy")
# #     fold_change_scaler_gene = FoldChangeScaler("healthy")
# #     X_breast_scaled = fold_change_scaler_metab.fit_transform(X_breast_mapped, y_breast)
# #     X_tr_scaled = fold_change_scaler_gene.fit_transform(X_tr, y_breast)

# #     # === 5. Ana sonuç klasörünü oluştur ===
# #     base_results_dir = "results_with_drug"
# #     os.makedirs(base_results_dir, exist_ok=True)

# #     # === 6. Her ilaç için test et ===
# #     for drug_id in coad_drugs_df["DrugBank ID"].unique():
# #         print(f"\n=== Processing {drug_id} ===")

# #         # 🔹 Her drug_id için alt klasör oluştur
# #         drug_folder = os.path.join(base_results_dir, drug_id)
# #         os.makedirs(drug_folder, exist_ok=True)

# #         # === 7. Pipeline oluştur ===
# #         metabolitics_transformer = MetaboliticsTransformer(drug=[drug_id])
# #         diff_score_pipe = MetaboliticsPipeline(["reaction-diff"])

# #         # === 8. Diff skorlarını hesapla ===
# #         print("🔹 Computing diff scores...")
# #         X_all_transformed = metabolitics_transformer.transform(X=X_breast_scaled, X_tr=X_tr_scaled, y=y_breast)
# #         X_all_diff = diff_score_pipe.fit_transform(X=X_all_transformed, y=y_breast)

# #         # Diff skorlarını kaydet
# #         save_diff_scores(X_all_diff, drug_folder, drug_id)

# #         # === 9. Her fold için modeli yükle ve test et ===
# #         for fold_num in range(1, 11):  # Fold 1–10
# #             print(f"\n-- Fold {fold_num} --")

# #             model_path = f"results/model_fold_{fold_num}.pkl"
# #             classified_file = f"results/classified_indices_fold_{fold_num}.txt"

# #             if not os.path.exists(model_path):
# #                 print(f"⚠️ Model bulunamadı: {model_path}")
# #                 continue
# #             if not os.path.exists(classified_file):
# #                 print(f"⚠️ Classified file bulunamadı: {classified_file}")
# #                 continue

# #             # Modeli yükle
# #             ml_pipeline = joblib.load(model_path)

# #             # Fold’daki doğru tahmin edilen kanser indekslerini al
# #             test_indices = extract_correctly_predicted_cancer_indices(classified_file)
# #             print(f"Loaded correctly predicted test indices: {test_indices}")

# #             if not test_indices:
# #                 print("⚠️ Bu foldda correctly predicted cancer örneği yok, geçiliyor.")
# #                 continue

# #             # Test örneklerini seç
# #             X_test_diff = [X_all_diff[i] for i in test_indices]
# #             y_test = [y_breast[i] for i in test_indices]

# #             # === 10. Model tahmini ===
# #             y_pred = ml_pipeline.predict(X_test_diff)

# #             # === 11. Sonuçları kaydet ===
# #             output_file = os.path.join(drug_folder, f"retest_results_fold_{fold_num}.txt")
# #             with open(output_file, "w") as f:
# #                 for i, idx in enumerate(test_indices):
# #                     f.write(f"Index {idx}: True Label = {y_test[i]}, Predicted = {y_pred[i]}\n")

# #                 same_preds = sum([1 for i, v in enumerate(y_pred) if v == y_test[i]])
# #                 f.write(f"\nSame predictions as before: {same_preds}/{len(test_indices)}\n")

# #             print(f"✅ Saved: {output_file}")


# import os
# import re
# import numpy as np
# import pandas as pd
# import joblib
# from sklearn.model_selection import StratifiedKFold
# from sklearn.preprocessing import LabelEncoder
# from preprocessing import *
# from preprocessing.metabolitics_pipeline import MetaboliticsPipeline
# from sklearn_utils.utils import SkUtilsIO
# from sklearn_utils.preprocessing import FeatureRenaming, FoldChangeScaler
# from utils import load_metabolite_mapping


# def save_diff_scores_with_ids(X_diff, y, sample_indices, output_folder, drug_id, fold_num, set_name):
#     """Diff scoreları sample ID, class label ve feature’larla birlikte kaydeder."""
#     df = pd.DataFrame(X_diff)
#     df["SampleID"] = sample_indices
#     df["Label"] = y
#     cols = ["SampleID", "Label"] + [c for c in df.columns if c not in ["SampleID", "Label"]]
#     df = df[cols]

#     # Dosya yolları
#     txt_path = os.path.join(output_folder, f"{drug_id}_fold_{fold_num}_{set_name}_diff_scores.txt")
#     csv_path = os.path.join(output_folder, f"{drug_id}_fold_{fold_num}_{set_name}_diff_scores.csv")

#     # TXT olarak
#     with open(txt_path, "w") as f:
#         f.write(df.to_string(index=False))

#     # CSV olarak
#     df.to_csv(csv_path, index=False)
#     print(f"✅ Saved {set_name} diff scores for fold {fold_num}: {csv_path}")


# if __name__ == "__main__":
#     # === 1. İlaç verisini yükle ===
#     drugs_df = pd.read_csv(
#         "/ari/users/scelik/metabOmics-main-local/omicNetwork/Databases/final_parsed_data_with_just_short_indications.csv"
#     )
#     coad_drugs_df = drugs_df[drugs_df["Short Indications"].str.contains("colorectal", case=False, na=False)]

#     # === 2. Omik verilerini yükle ===
#     X_breast, y_breast = SkUtilsIO(
#         "/ari/users/scelik/metabOmics-main-local/omicNetwork/Databases/metabData_coad.csv"
#     ).from_csv(label_column="Factors")
#     X_tr, y_tr = SkUtilsIO(
#         "/ari/users/scelik/metabOmics-main-local/omicNetwork/Databases/geneData_coad.csv"
#     ).from_csv(label_column="Factors")

#     label_encoder = LabelEncoder()
#     label_encoder.fit(y_breast)

#     # === 3. Metabolit eşleştirme ===
#     print("🔹 Mapping metabolites...")
#     name_mapping_transformer = FeatureRenaming(load_metabolite_mapping("new-synonym", X_breast, "Coad_Cancer"))
#     X_breast_mapped = name_mapping_transformer.fit_transform(X_breast, y_breast)

#     # === 4. FoldChange normalize et ===
#     fold_change_scaler_metab = FoldChangeScaler("healthy")
#     fold_change_scaler_gene = FoldChangeScaler("healthy")
#     X_breast_scaled = fold_change_scaler_metab.fit_transform(X_breast_mapped, y_breast)
#     X_tr_scaled = fold_change_scaler_gene.fit_transform(X_tr, y_breast)

#     # === 5. Ana sonuç klasörünü oluştur ===
#     base_results_dir = "results_with_drug_folded"
#     os.makedirs(base_results_dir, exist_ok=True)

#     # === 6. Stratified K-Fold başlat ===
#     n_splits = 10
#     skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=43)

#     # === 7. Her ilaç için döngü ===
#     for drug_id in coad_drugs_df["DrugBank ID"].unique():
#         print(f"\n==============================")
#         print(f"💊 Processing drug: {drug_id}")
#         print(f"==============================")

#         # 🔹 Her ilaç için klasör oluştur
#         drug_folder = os.path.join(base_results_dir, drug_id)
#         os.makedirs(drug_folder, exist_ok=True)

#         # Transformerlar
#         metabolitics_transformer = MetaboliticsTransformer(drug=[drug_id])
#         diff_score_pipe = MetaboliticsPipeline(["reaction-diff"])

#         # === K-Fold döngüsü ===
#         for fold_num, (train_index, test_index) in enumerate(skf.split(X_breast_scaled, y_breast), start=1):
#             print(f"\n-- Fold {fold_num}/{n_splits} --")

#             # Train/test böl
#             X_breast_train = [X_breast_scaled[i] for i in train_index]
#             X_tr_train = [X_tr_scaled[i] for i in train_index]
#             y_train = [y_breast[i] for i in train_index]

#             X_breast_test = [X_breast_scaled[i] for i in test_index]
#             X_tr_test = [X_tr_scaled[i] for i in test_index]
#             y_test = [y_breast[i] for i in test_index]

#             # --- Train diff score ---
#             X_train_transformed = metabolitics_transformer.transform(X=X_breast_train, X_tr=X_tr_train, y=y_train)
#             X_train_diff = diff_score_pipe.fit_transform(X=X_train_transformed, y=y_train)

#             # --- Test diff score ---
#             X_test_transformed = metabolitics_transformer.transform(X=X_breast_test, X_tr=X_tr_test, y=y_test)
#             X_test_diff = diff_score_pipe.transform(X=X_test_transformed)

#             # --- Diff scoreları kaydet (sample ID’lerle birlikte) ---
#             save_diff_scores_with_ids(
#                 X_train_diff, y_train, train_index, drug_folder, drug_id, fold_num, set_name="train"
#             )
#             save_diff_scores_with_ids(
#                 X_test_diff, y_test, test_index, drug_folder, drug_id, fold_num, set_name="test"
#             )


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
        "/ari/users/scelik/metabOmics-main-local/omicNetwork/Databases/final_parsed_data_with_just_short_indications.csv"
    )
    coad_drugs_df = drugs_df[drugs_df["Short Indications"].str.contains("colorectal", case=False, na=False)]

    # === 2. Omik verilerini yükle ===
    X_breast, y_breast = SkUtilsIO(
        "/ari/users/scelik/metabOmics-main-local/omicNetwork/Databases/metabData_coad.csv"
    ).from_csv(label_column="Factors")
    X_tr, y_tr = SkUtilsIO(
        "/ari/users/scelik/metabOmics-main-local/omicNetwork/Databases/geneData_coad.csv"
    ).from_csv(label_column="Factors")

    label_encoder = LabelEncoder()
    label_encoder.fit(y_breast)

    # === 3. Metabolit eşleştirme ===
    print("🔹 Mapping metabolites...")
    name_mapping_transformer = FeatureRenaming(load_metabolite_mapping("new-synonym", X_breast, "Coad_Cancer"))
    X_breast_mapped = name_mapping_transformer.fit_transform(X_breast, y_breast)

    # === 4. FoldChange normalize et ===
    fold_change_scaler_metab = FoldChangeScaler("healthy")
    fold_change_scaler_gene = FoldChangeScaler("healthy")
    X_breast_scaled = fold_change_scaler_metab.fit_transform(X_breast_mapped, y_breast)
    X_tr_scaled = fold_change_scaler_gene.fit_transform(X_tr, y_breast)

    # === 5. Ana sonuç klasörünü oluştur ===
    base_results_dir = "results_with_drug_folded_model_test"
    os.makedirs(base_results_dir, exist_ok=True)

    # === 6. Stratified K-Fold başlat ===
    n_splits = 10
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=43)

    # === 7. Her ilaç için döngü ===
    for drug_id in coad_drugs_df["DrugBank ID"].unique():
        print(f"\n==============================")
        print(f"💊 Processing drug: {drug_id}")
        print(f"==============================")

        # 🔹 Her ilaç için klasör oluştur
        drug_folder = os.path.join(base_results_dir, drug_id)
        os.makedirs(drug_folder, exist_ok=True)

        # Transformerlar
        metabolitics_transformer = MetaboliticsTransformer(drug=[drug_id])
        diff_score_pipe = MetaboliticsPipeline(["reaction-diff"])

        # === K-Fold döngüsü ===
        for fold_num, (train_index, test_index) in enumerate(skf.split(X_breast_scaled, y_breast), start=1):
            print(f"\n-- Fold {fold_num}/{n_splits} --")

            # Train/test böl
            X_breast_train = [X_breast_scaled[i] for i in train_index]
            X_tr_train = [X_tr_scaled[i] for i in train_index]
            y_train = [y_breast[i] for i in train_index]

            X_breast_test = [X_breast_scaled[i] for i in test_index]
            X_tr_test = [X_tr_scaled[i] for i in test_index]
            y_test = [y_breast[i] for i in test_index]

            # --- Train diff score ---
            X_train_transformed = metabolitics_transformer.transform(X=X_breast_train, X_tr=X_tr_train, y=y_train)
            X_train_diff = diff_score_pipe.fit_transform(X=X_train_transformed, y=y_train)

            # --- Test diff score ---
            X_test_transformed = metabolitics_transformer.transform(X=X_breast_test, X_tr=X_tr_test, y=y_test)
            X_test_diff = diff_score_pipe.transform(X=X_test_transformed)

            # --- Diff scoreları kaydet ---
            save_diff_scores_with_ids(X_train_diff, y_train, train_index, drug_folder, drug_id, fold_num, "train")
            save_diff_scores_with_ids(X_test_diff, y_test, test_index, drug_folder, drug_id, fold_num, "test")

            # --- Modeli yükle ve test et ---
            model_path = f"/ari/users/scelik/metabOmics-main-local/scripts/results/model_fold_{fold_num}.pkl"
            output_file = os.path.join(drug_folder, f"{drug_id}_fold_{fold_num}_predictions.txt")

            classified_file = f"/ari/users/scelik/metabOmics-main-local/scripts/results/classified_indices_fold_{fold_num}.txt"
            test_indices = extract_correctly_predicted_cancer_indices(classified_file)
            evaluate_and_save_predictions(model_path, X_test_diff, y_breast, drug_folder, test_indices)
