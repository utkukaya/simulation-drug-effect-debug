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


# def evaluate_and_save_predictions(model_path, X_test_diff, y_test, drug_folder, test_indices):
#     """Verilen model ile tahmin yapar ve sonuçları txt olarak kaydeder."""
#     if not os.path.exists(model_path):
#         print(f"⚠️ Model bulunamadı: {model_path}")
#         return

#     # Modeli yükle
#     model = joblib.load(model_path)

#     # Tahmin yap
#     y_pred = model.predict(X_test_diff)

#     # Sonuçları yaz
#     # with open(output_file, "w") as f:
#     #     for i, (true, pred) in enumerate(zip(y_test, y_pred)):
#     #         f.write(f"Sample {i}: True = {true}, Pred = {pred}\n")
#     #     same_preds = sum(np.array(y_pred) == np.array(y_test))
#     #     f.write(f"\n✅ Same predictions as before: {same_preds}/{len(y_test)}\n")

#     # print(f"📄 Predictions saved: {output_file}")
    
#     output_file = os.path.join(drug_folder, f"retest_results_fold_{fold_num}.txt")
#     with open(output_file, "w") as f:
#         for i, idx in enumerate(test_indices):
#             f.write(f"Index {idx}: True Label = {y_test[idx]}, Predicted = {y_pred[i]}\n")
#         same_preds = sum([1 for i, v in enumerate(y_pred) if v == y_test[idx]])
#         f.write(f"\nSame predictions as before: {same_preds}/{len(test_indices)}\n")

#     print(f"✅ Saved: {output_file}")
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

# def evaluate_and_save_predictions(
#     model_path,
#     X_test_diff,
#     y_test,
#     test_indices,
#     drug_folder,
#     fold_num
# ):
#     ckpt = joblib.load(model_path)
#     pipeline = ckpt["pipeline"]
#     feature_order = ckpt["features"]

#     X_test_df = diff_to_df(X_test_diff, feature_order)
#     y_pred = pipeline.predict(X_test_df)

#     output_file = os.path.join(
#         drug_folder, f"retest_results_fold_{fold_num}.txt"
#     )

#     same_preds = 0

#     with open(output_file, "w") as f:
#         for i, sample_idx in enumerate(test_indices):
#             true_label = y_test[i]
#             pred_label = y_pred[i]

#             if sample_idx in test_indices and true_label == pred_label:
#                 same_preds += 1

#             f.write(
#                 f"Index {sample_idx}: "
#                 f"True Label = {true_label}, "
#                 f"Predicted = {pred_label}\n"
#             )

#         f.write(f"\nSame predictions: {same_preds}/{len(test_indices)}\n")


def evaluate_and_save_predictions(
    model_path,
    X_test_diff,
    df_test,          # SampleIndex + Label içeren DF
    drug_folder,
    test_indices,
    fold_num,
    sample_column="SampleIndex",
    label_encoder=None
):
    if not os.path.exists(model_path):
        print(f"⚠️ Model bulunamadı: {model_path}")
        return

    model = joblib.load(model_path)
    pipeline = model["pipeline"]
    feature_order = model["features"]

    X_test_df = diff_to_df(X_test_diff, feature_order=feature_order)
    # y_pred = pipeline.predict(X_test_df)
    if label_encoder is not None:
        y_pred_enc = pipeline.predict(X_test_df)

        # String'e geri çevir
        y_pred = label_encoder.inverse_transform(y_pred_enc)
    else:
        y_pred = pipeline.predict(X_test_df)
        
    # y_pred = model.predict(X_test_diff)
    output_file = os.path.join(
        drug_folder, f"retest_results_fold_{fold_num}.txt"
    )

    same_preds = 0

    with open(output_file, "w") as f:
        for i in range(len(X_test_diff)):
            sample_idx = df_test.iloc[i][sample_column]
            true_label = df_test.iloc[i]["Label"]
            pred_label = y_pred[i]
            if(sample_idx in test_indices):
                if true_label == pred_label:
                    same_preds += 1
                
                f.write(
                    f"Index {sample_idx}: "
                    f"True Label = {true_label}, "
                    f"Predicted = {pred_label}\n"
                )

        f.write(
            f"\nSame predictions as before: "
            f"{same_preds}/{len(test_indices)}\n"
        )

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
    # coad_drugs_df = drugs_df[drugs_df["Short Indications"].str.contains("breast", case=False, na=False)]

    # === 2. Omik verilerini yükle ===
    X_breast, y_breast = SkUtilsIO(
        "/arf/home/acakmak/metabOmics-main/omicNetwork/Databases/CCLE/ccRCC3_merged_metabData_1.csv"
    ).from_csv(label_column="Factors")
    X_tr, y_tr = SkUtilsIO(
        "/arf/home/acakmak/metabOmics-main/omicNetwork/Databases/CCLE/ccRCC3_merged_geneData_1.csv"
    ).from_csv(label_column="Factors")

    y_breast_binary = [
        "healthy" if label == "healthy" else "c"
        for label in y_breast
    ]
    label_encoder = LabelEncoder()
    label_encoder.fit(y_breast_binary)

    # === 3. Metabolit eşleştirme ===
    print("🔹 Mapping metabolites...")
    name_mapping_transformer = FeatureRenaming(load_metabolite_mapping("new-synonym", X_breast, "Coad_Cancer"))
    X_breast_mapped = name_mapping_transformer.fit_transform(X_breast, y_breast_binary)

    # === 4. FoldChange normalize et ===
    
    

    # === 6. Stratified K-Fold başlat ===
    n_splits = 10
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=43)

    # === 7. Her ilaç için döngü ===
    # drugs = ["DB00002", "DB00432", "DB00848", "DB09343"]
    # drugs = ["DB00432", "DB00848", "DB09343"]
    # drugs = ["DB00675", "DB00563", "DB01101", "DB01006"]
    # drugs = ["DB00675", "DB00563", "DB01101", "DB01006", "DB12015", "DB00544", "DB00783", "DB00990"]
    # drugs = ["DB01248", "DB06688", "DB13146"]
    # drugs = ["DB00432", "DB00848", "DB09343"]
    drugs = ["DB01143"]
    # drugs = ["DB00002", "DB00432", "DB00848", "DB09343"]
    # drugs = ["DB12015", "DB00783", "DB00014"]
    # drugs = ["DB00544", "DB00563", "DB00675", "DB00783","DB00990", "DB01006", "DB01101", "DB01217", "DB12015", "DB00072"]
    # drug_id = "DB00675"

    for drug_id in drugs:
        
        
        # for drug_id in coad_drugs_df["DrugBank ID"].unique():
        print(f"\n==============================")
        print(f"💊 Processing drug: {drug_id}")
        print(f"==============================")

        # === 5. Ana sonuç klasörünü oluştur ===
        base_results_dir = f"results_23_03_2026_ccRCC/results_with_drug_folded_model_test_ccRCC3_23_03_2026_surrpressed_100_and_6_{drug_id}"

        if os.path.exists(base_results_dir):
            print(f"⏩ Skipping drug {drug_id} (already processed)")
            continue

        # base_results_dir = "results_with_drug_folded_model_test_05_01_2026_th_01_DB00002"
        os.makedirs(base_results_dir, exist_ok=True)

        # 🔹 Her ilaç için klasör oluştur
        drug_folder = os.path.join(base_results_dir, drug_id)
        os.makedirs(drug_folder, exist_ok=True)

        # Transformerlar
        metabolitics_transformer = MetaboliticsTransformer(drug=[drug_id])
        # metabolitics_transformer = MetaboliticsTransformer()
        diff_score_pipe = MetaboliticsPipeline(["reaction-diff"])

        # === K-Fold döngüsü ===
        # for fold_num, (train_index, test_index) in enumerate(skf.split(X_breast_scaled, y_breast), start=1):
        for fold_num, (train_index, test_index) in enumerate(skf.split(X_breast, y_breast_binary), start=1):
            y_train = [y_breast_binary[i] for i in train_index]
            y_test = [y_breast_binary[i] for i in test_index]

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

            y_train_enc = label_encoder.transform(y_train)
            y_test_enc  = label_encoder.transform(y_test)
            # --- Diff scoreları kaydet ---
            save_diff_scores_with_ids(X_train_diff, y_train_enc, train_index, drug_folder, drug_id, fold_num, "train")
            save_diff_scores_with_ids(X_test_diff, y_test_enc, test_index, drug_folder, drug_id, fold_num, "test")

            # --- Modeli yükle ve test et ---
            # existing_model_path = "results_with_lr_11_01_2026_c_3_breast"
            # existing_model_path = "results_with_lr_05-02-2026_c_3_coad"
            # existing_model_path = "results_with_lr_21_02_2026_c_1e-3_breast"
            # existing_model_path = "results_with_lr_24_02_2026_xgboost_breast"
            # existing_model_path = "results_with_lr_08_03_2026_xgboost_breast_3"
            # existing_model_path = "results_with_lr_10_03_2026_xgboost_coad"
            # existing_model_path = "results_with_lr_17_03_2026_xgboost_breast"
            # existing_model_path = "results_with_lr_21_03_2026_xgboost_prostat"
            # existing_model_path = "results_with_lr_04_03_2026_xgboost_breast"
            existing_model_path = "results_with_lr_15_03_2026_xgboost_ccRCC3"
            model_path = f"/arf/scratch/acakmak/{existing_model_path}/model_fold_{fold_num}.pkl"
            output_file = os.path.join(drug_folder, f"{drug_id}_fold_{fold_num}_predictions.txt")

            classified_file = f"/arf/scratch/acakmak/{existing_model_path}/classified_indices_fold_{fold_num}.txt"
            test_indices = extract_correctly_predicted_cancer_indices(classified_file)
            # evaluate_and_save_predictions(model_path, X_test_diff, y_breast, drug_folder, test_indices)
            diff_scores_test_drug = pd.read_csv(f"/arf/scratch/acakmak/{drug_folder}/{drug_id}_fold_{fold_num}_test_diff_scores.csv")
            evaluate_and_save_predictions(model_path, X_test_diff, diff_scores_test_drug, drug_folder, test_indices, fold_num, "SampleID", label_encoder)
            # evaluate_and_save_predictions(model_path, X_test_diff, drug_folder, test_indices, fold_num, "SampleID")
