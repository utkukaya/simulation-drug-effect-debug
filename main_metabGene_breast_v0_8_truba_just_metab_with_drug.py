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
    disease = "coad"
    drugs = ["DB00675", "DB00544", "DB00563"]
    for drug_id in drugs:
        results_dir = f"results_31_03_2026/results_with_xgboost_04_04_2026_xgboost_{disease}_just_metabOmics_with_drug_{drug_id}"
        os.makedirs(results_dir, exist_ok=True)

        # === Veri okuma ===
        X_breast, y_breast = SkUtilsIO(f"/arf/home/acakmak/metabOmics-main/omicNetwork/Databases/CCLE/{disease}_merged_metabData_8.csv").from_csv(label_column='Factors')
        X_tr, y_tr = SkUtilsIO(f"/arf/home/acakmak/metabOmics-main/omicNetwork/Databases/CCLE/{disease}_merged_geneData_8.csv").from_csv(label_column='Factors')

        y_breast_binary = [
            "healthy" if label == "healthy" else "c"
            for label in y_breast
        ]
        label_encoder = LabelEncoder()
        label_encoder.fit(y_breast_binary)

        drugs_df = pd.read_csv("/arf/home/acakmak/metabOmics-main/omicNetwork/Databases/final_parsed_data_with_just_short_indications.csv")
        drugs = list(drugs_df["DrugBank ID"].unique())
        print("Number of drugs:", len(drugs))

        name_mapping_transformer = FeatureRenaming(load_metabolite_mapping("new-synonym", X_breast, "Pdac_Cancer"))
        X_breast_mapped = name_mapping_transformer.fit_transform(X_breast, y_breast_binary)
        print("Number of matched metabolite:", len(X_breast_mapped[0]))

        # metabolitics_transformer = MetaboliticsTransformer()
        metabolitics_transformer = MetaboliticsTransformer(drug=[drug_id])
        diff_score_pipe = MetaboliticsPipeline(['reaction-diff'])

        n_splits = 10
        train_scores_res, test_scores_res = [], []

        # Dosya yolları
        error_log_path = os.path.join(results_dir, f"{disease}_react_error_v0.txt")
        scores_path = os.path.join(results_dir, f"scores_react_{disease}_v0_normal.txt")

        count = 1
        with open(error_log_path, 'w') as error_file:
            skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=43)

            for train_index, test_index in skf.split(X_breast, y_breast_binary):
                try:
                    print("geldi 1")
                    y_train = [y_breast_binary[i] for i in train_index]
                    y_test = [y_breast_binary[i] for i in test_index]
                    print("geldi 2")
                    # === Fold Change Scaling ===
                    # healthy_label = label_encoder.transform(['healthy'])[0]
                    fold_change_scaler_metab = FoldChangeScaler('healthy')
                    fold_change_scaler_gene = FoldChangeScaler('healthy')
                    print("geldi 3")
                    # X_breast_train_scaled = fold_change_scaler_metab.fit_transform([X_breast_mapped[i] for i in train_index], y_train)
                    X_breast_train_scaled = fold_change_scaler_metab.fit_transform(X=[X_breast_mapped[i] for i in train_index], y=y_train)
                    # X_tr_scaled = fold_change_scaler_gene.fit_transform([X_tr[i] for i in train_index], y_train)
                    X_tr_scaled = fold_change_scaler_gene.fit_transform(X=[X_tr[i] for i in train_index], y=y_train)
                    print("geldi 4")
                    # === Metabolitics işlemleri ===
                    X_train_transformed = metabolitics_transformer.transform(X=X_breast_train_scaled, X_tr=X_tr_scaled, y=y_train)
                    print("metabolitics_transformer completed")
                    X_train_diff = diff_score_pipe.fit_transform(X=X_train_transformed, y=y_train)
                    print("geldi 5")
                    # y_train_enc = label_encoder.transform(y_train)
                    # y_test_enc  = label_encoder.transform(y_test)
                    y_train_enc = label_encoder.transform(y_train)
                    y_test_enc  = label_encoder.transform(y_test)
                    # ml_pipeline = Pipeline([
                    #     # ('vect', DictVectorizer(sparse=False)),
                    #     # ('std', StandardScaler()), # sıra değişti 
                    #     ('pca', PCA()),
                    #     ('clf', LogisticRegression(C=0.3e-8, random_state=43))
                    # ])
                    ml_pipeline = Pipeline([
                        ("pca", PCA(
                            n_components=0.95,
                            svd_solver="full",
                            random_state=43
                        )),
                        # ("clf", LogisticRegression(
                        #     solver="liblinear",
                        #     C=1e-3,
                        #     random_state=43,
                        #     max_iter=1000
                        # ))
                        ("clf", XGBClassifier(
                            n_estimators=100,
                            max_depth=3,
                            learning_rate=0.03,
                            subsample=0.7,
                            colsample_bytree=0.7,
                            eval_metric="logloss",
                            random_state=43,
                            use_label_encoder=False
                        ))
                    ])

                    start = time.time()
                    # X_train_diff : list[dict]
                    X_train_df = diff_to_df(X_train_diff)

                    # Feature order SABİTLENİR
                    feature_order = X_train_df.columns.tolist()


                    ml_pipeline.fit(X_train_df, y_train_enc)
                    print("Fit finished in", time.time() - start, "seconds")

                    # ml_pipeline.fit(X_train_diff, y_train)

                    # === Model Kaydet ===
                    model_path = os.path.join(results_dir, f"model_fold_{count}.pkl")
                    # joblib.dump(ml_pipeline, model_path)
                    joblib.dump({
                        "pipeline": ml_pipeline,
                        "features": feature_order
                    }, model_path)
                    print(f"Model saved: {model_path}")

                    # === Train/Test skorları ===
                    y_train_pred = ml_pipeline.predict(X_train_df)
                    pos_class = label_encoder.transform(['c'])[0]
                    train_score = f1_score(y_train_enc, y_train_pred, pos_label=pos_class)
                    train_scores_res.append(train_score)

                    X_breast_test_scaled = fold_change_scaler_metab.transform([X_breast_mapped[i] for i in test_index])
                    X_tr_test_scaled = fold_change_scaler_gene.transform([X_tr[i] for i in test_index])
                    X_test_transformed = metabolitics_transformer.transform(X=X_breast_test_scaled, X_tr=X_tr_test_scaled)
                    X_test_diff = diff_score_pipe.transform(X=X_test_transformed)

                    X_test_df = diff_to_df(X_test_diff, feature_order)

                    y_test_pred = ml_pipeline.predict(X_test_df)
                    test_score = f1_score(y_test_enc, y_test_pred, pos_label=pos_class)
                    test_scores_res.append(test_score)

                    # === Sonuç dosyaları ===
                    indices_file = os.path.join(results_dir, f"classified_indices_fold_{count}.txt")
                    with open(indices_file, "w") as f:
                        record_classification_indices(y_test_enc, y_test_pred, test_index, f, "test", label_encoder)
                        record_classification_indices(y_train_enc, y_train_pred, train_index, f, "train", label_encoder)

                    # diff_score_file = os.path.join(results_dir, f"react_diff_scores_fold_{count}.txt")
                    # with open(diff_score_file, 'w') as f:
                    #     f.write(f'\nTrain diff score: {X_train_diff}\n')
                    #     f.write(f'\nTest diff score: {X_test_diff}\n')
                    #     f.write(f'\ny_train: {y_train}\n')
                    #     f.write(f'\ny_test: {y_test}\n')

                    save_diff_scores(
                        X_train_diff, train_index, y_train_enc, 
                        os.path.join(results_dir, f"react_diff_scores_train_fold_{count}.csv")
                    )
                    save_diff_scores(
                        X_test_diff, test_index, y_test_enc, 
                        os.path.join(results_dir, f"react_diff_scores_test_fold_{count}.csv")
                    )
                    count += 1

                except Exception as e:
                    error_file.write(f'Error at fold {count}: {str(e)}\n')
                    break

        # === Genel skorları kaydet ===
        with open(scores_path, 'w') as f:
            try:
                f.write(f'Test F1 Scores: {test_scores_res}\n')
                f.write(f'Train F1 Scores: {train_scores_res}\n')
                f.write(f'Average Test Score: {np.mean(test_scores_res)}\n')
                f.write(f'Standard Deviation (Test): {np.std(test_scores_res)}\n')
                f.write(f'Average Train Score: {np.mean(train_scores_res)}\n')
                f.write(f'Standard Deviation (Train): {np.std(train_scores_res)}\n')
            except Exception as e:
                f.write(f'Error while saving scores: {str(e)}\n')
