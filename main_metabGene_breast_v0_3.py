# import os
# import numpy as np
# import pandas as pd
# import joblib  # en üste ekle
# from preprocessing import *
# from preprocessing.metabolitics_pipeline import MetaboliticsPipeline
# import json
# from sklearn_utils.preprocessing import *
# from utils import load_metabolite_mapping
# # Sklearn libraries
# from sklearn_utils.utils import SkUtilsIO, filter_by_label
# from sklearn_utils.preprocessing import FeatureRenaming
# from sklearn.pipeline import Pipeline
# from sklearn.decomposition import PCA
# from sklearn.feature_extraction import DictVectorizer
# from sklearn.linear_model import LogisticRegression
# from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
# from sklearn.tree import DecisionTreeClassifier
# from sklearn.preprocessing import MinMaxScaler, StandardScaler
# from sklearn.svm import SVC
# from sklearn_utils.visualization import plot_heatmap
# from sklearn_utils.utils import feature_importance_report
# from sklearn.model_selection import cross_val_score, StratifiedKFold, KFold, cross_validate
# from sklearn.base import clone
# from sklearn.utils import shuffle
# from sklearn.metrics import accuracy_score, f1_score
# from xgboost import XGBClassifier
# from sklearn.preprocessing import LabelEncoder


# def record_classification_indices(y_true, y_pred, indices, file_obj, set_name, label_encoder=None):
#      if label_encoder is not None:
#         y_true = label_encoder.inverse_transform(y_true)
#         y_pred = label_encoder.inverse_transform(y_pred)

#         misclassified = [indices[i] for i, (t, p) in enumerate(zip(y_true, y_pred)) if t != p]
#         correctly_classified = [indices[i] for i, (t, p) in enumerate(zip(y_true, y_pred)) if t == p]
#         correctly_predicted_healthy = [indices[i] for i, (t, p) in enumerate(zip(y_true, y_pred)) if t == p and t == "healthy"]
#         correctly_predicted_cancer = [indices[i] for i, (t, p) in enumerate(zip(y_true, y_pred)) if t == p and t == "c"]

#         file_obj.write(f"\n=== {set_name.upper()} SET ===\n")
#         file_obj.write(f"Misclassified {set_name} indices: {misclassified}\n")
#         file_obj.write(f"Correctly classified {set_name} indices: {correctly_classified}\n")
#         file_obj.write(f"Correctly predicted healthy {set_name} indices: {correctly_predicted_healthy}\n")
#         file_obj.write(f"Correctly predicted cancer {set_name} indices: {correctly_predicted_cancer}\n")


# if __name__ == "__main__":
#     # === Yeni ekleme: tüm sonuç dosyaları bu klasöre gidecek ===
#     results_dir = "coad_results"
#     os.makedirs(results_dir, exist_ok=True)

#     # Read data
#     X_breast, y_breast = SkUtilsIO("omicNetwork/Databases/metabData_coad.csv").from_csv(label_column='Factors')
#     X_tr, y_tr = SkUtilsIO("omicNetwork/Databases/geneData_coad.csv").from_csv(label_column='Factors')

#     label_encoder = LabelEncoder()
#     y_breast_encoded = label_encoder.fit_transform(y_breast)  # örn. healthy -> 0, c -> 1

#     drugs_df = pd.read_csv("omicNetwork/Databases/final_parsed_data_with_just_short_indications.csv")
#     drugs = list(drugs_df["DrugBank ID"].unique())
#     print("Number of drugs: ", len(drugs))

#     name_mapping_transformer = FeatureRenaming(load_metabolite_mapping("new-synonym", X_breast, "Coad_Cancer"))
#     X_breast_mapped = name_mapping_transformer.fit_transform(X_breast, y_breast)
#     print("Number of matched metabolite : ", len(X_breast_mapped[0]))

#     metabolitics_transformer = MetaboliticsTransformer()
#     diff_score_pipe = MetaboliticsPipeline(['reaction-diff'])

#     n_splits = 10
#     train_scores_res = []
#     test_scores_res = []

#     dosya_adi = os.path.join(results_dir, "coad_react_error_v0.txt")
#     classified_indices_file_name = os.path.join(results_dir, "classified_indices")
#     count = 1

#     with open(dosya_adi, 'w') as json_file:
#         skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=43)

#         for train_index, test_index in skf.split(X_breast, y_breast_encoded):
#             try:
#                 y_train, y_test = [y_breast_encoded[i] for i in train_index], [y_breast_encoded[i] for i in test_index]

#                 # Fold Change Scaling
#                 healthy_label = label_encoder.transform(['healthy'])[0]
#                 fold_change_scaler_metab = FoldChangeScaler(healthy_label)
#                 # fold_change_scaler_metab = FoldChangeScaler('healthy')
#                 X_breast_train_scaled = fold_change_scaler_metab.fit_transform(X=[X_breast_mapped[i] for i in train_index], y=y_train)
#                 print("fold change scaler metab")
#                 fold_change_scaler_gene = FoldChangeScaler(healthy_label)
#                 # fold_change_scaler_gene = FoldChangeScaler('healthy')
#                 X_tr_scaled = fold_change_scaler_gene.fit_transform(X=[X_tr[i] for i in train_index], y=y_train)
#                 print("fold change scaler gene")

#                 X_train_transformed = metabolitics_transformer.transform(X=X_breast_train_scaled, X_tr=X_tr_scaled, y=y_train)
#                 print("reaction diff score")
#                 X_train_diff = diff_score_pipe.fit_transform(X=X_train_transformed, y=y_train)

#                 ml_pipeline = Pipeline([
#                     ('vect', DictVectorizer(sparse=False)),
#                     ('pca', PCA()),
#                     ('std', StandardScaler()),
#                     # ('clf', LogisticRegression(C=0.3e-11, random_state=43))
#                     ('clf', XGBClassifier(
#                         n_estimators=200,
#                         learning_rate=0.05,
#                         max_depth=4,
#                         subsample=0.8,
#                         colsample_bytree=0.8,
#                         random_state=43,
#                         use_label_encoder=False,
#                         eval_metric='logloss'
#                     ))
#                     # XGBOOST
#                 ])
#                 ml_pipeline.fit(X_train_diff, y_train)

#                 model_path = os.path.join(results_dir, f"coad_model_fold_{count}.pkl")
#                 joblib.dump(ml_pipeline, model_path)
#                 print(f"Model saved to {model_path}")

#                 y_train_pred = ml_pipeline.predict(X_train_diff)
#                 train_score = f1_score(y_train, y_train_pred, pos_label=1)
                
#                 # train_score = f1_score(y_train, y_train_pred, pos_label='healthy')
#                 train_scores_res.append(train_score)

#                 # Test
#                 X_breast_test_scaled = fold_change_scaler_metab.transform(X=[X_breast_mapped[i] for i in test_index])
#                 X_tr_test_scaled = fold_change_scaler_gene.transform(X=[X_tr[i] for i in test_index])
#                 X_test_transformed = metabolitics_transformer.transform(X=X_breast_test_scaled, X_tr=X_tr_test_scaled)
#                 X_test_diff = diff_score_pipe.transform(X=X_test_transformed)

#                 y_test_pred = ml_pipeline.predict(X_test_diff)
#                 test_score = f1_score(y_test, y_test_pred, pos_label=1)
#                 # test_score = f1_score(y_test, y_test_pred, pos_label='healthy')
#                 test_scores_res.append(test_score)

#                 with open(f"{classified_indices_file_name}_{count}_results.txt", "w") as f:
#                     record_classification_indices(y_test, y_test_pred, test_index, f, "test", label_encoder)
#                     record_classification_indices(y_train, y_train_pred, train_index, f, "train", label_encoder)
#                     # record_classification_indices(y_test, y_test_pred, test_index, f, "test")
#                     # record_classification_indices(y_train, y_train_pred, train_index, f, "train")

#                 react_diff_score = os.path.join(results_dir, f"coad_react_v0_diff_score_fold_{count}.txt")
#                 with open(react_diff_score, 'w') as react_diff_file:
#                     react_diff_file.write(f'\nTrain diff score: {X_train_diff}\n')
#                     react_diff_file.write(f'\nTest diff score: {X_test_diff}\n')
#                     react_diff_file.write(f'\ny_train: {y_train}\n')
#                     react_diff_file.write(f'\ny_test: {y_test}\n')

#                 count += 1
#             except Exception as e:
#                 json_file.write(f'Error occured : {str(e)}\n')
#                 break

#     scores_path = os.path.join(results_dir, 'scores_react_coad_v0_normal.txt')
#     with open(scores_path, 'w') as f:
#         try:
#             average_accuracy = np.mean(test_scores_res)
#             std_dev_accuracy = np.std(test_scores_res)
#             average_train_score = np.mean(train_scores_res)
#             std_dev_train_score = np.std(train_scores_res)

#             f.write(f'Test F1 Scores: {test_scores_res}\n')
#             f.write(f'Train F1 Scores: {train_scores_res}\n')
#             f.write(f'Average Test Score: {average_accuracy}\n')
#             f.write(f'Standard Deviation of Test Score: {std_dev_accuracy}\n')
#             f.write(f'Average Train Score: {average_train_score}\n')
#             f.write(f'Standard Deviation of Train Score: {std_dev_train_score}\n')
#         except Exception as e:
#             f.write(f'Error occured : {str(e)}\n')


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
# from xgboost import XGBClassifier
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

if __name__ == "__main__":
    # === TÜM SONUÇLAR BU KLASÖRE GİDECEK ===
    results_dir = "results_with_lr_16-12-2025"
    os.makedirs(results_dir, exist_ok=True)

    # === Veri okuma ===
    X_breast, y_breast = SkUtilsIO("/ari/users/scelik/metabOmics-main-local/omicNetwork/Databases/metabData_coad.csv").from_csv(label_column='Factors')
    X_tr, y_tr = SkUtilsIO("/ari/users/scelik/metabOmics-main-local/omicNetwork/Databases/geneData_coad.csv").from_csv(label_column='Factors')

    label_encoder = LabelEncoder()
    label_encoder.fit(y_breast)

    drugs_df = pd.read_csv("/ari/users/scelik/metabOmics-main-local/omicNetwork/Databases/final_parsed_data_with_just_short_indications.csv")
    drugs = list(drugs_df["DrugBank ID"].unique())
    print("Number of drugs:", len(drugs))

    name_mapping_transformer = FeatureRenaming(load_metabolite_mapping("new-synonym", X_breast, "Coad_Cancer"))
    X_breast_mapped = name_mapping_transformer.fit_transform(X_breast, y_breast)
    print("Number of matched metabolite:", len(X_breast_mapped[0]))

    metabolitics_transformer = MetaboliticsTransformer()
    diff_score_pipe = MetaboliticsPipeline(['reaction-diff'])

    n_splits = 10
    train_scores_res, test_scores_res = [], []

    # Dosya yolları
    error_log_path = os.path.join(results_dir, "coad_react_error_v0.txt")
    scores_path = os.path.join(results_dir, 'scores_react_coad_v0_normal.txt')

    count = 1
    with open(error_log_path, 'w') as error_file:
        skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=43)

        for train_index, test_index in skf.split(X_breast, y_breast):
            try:
                print("geldi 1")
                y_train = [y_breast[i] for i in train_index]
                y_test = [y_breast[i] for i in test_index]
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
                y_train_enc = label_encoder.transform(y_train)
                y_test_enc  = label_encoder.transform(y_test)

                ml_pipeline = Pipeline([
                    ('vect', DictVectorizer(sparse=False)),
                    ('pca', PCA()),
                    ('std', StandardScaler()),
                    ('clf', LogisticRegression(C=0.3e-11, random_state=43))
                    # ('clf', XGBClassifier(
                    #     n_estimators=200,
                    #     learning_rate=0.05,
                    #     max_depth=4,
                    #     subsample=0.8,
                    #     colsample_bytree=0.8,
                    #     random_state=43,
                    #     use_label_encoder=False,
                    #     eval_metric='logloss'
                    # ))
                ])

                # print("geldi 6 öncesi")
                # try:
                #     X_vect = DictVectorizer(sparse=False).fit_transform(X_train_diff)
                #     print("vect shape:", X_vect.shape)
                #     model = XGBClassifier(
                #         n_estimators=10,
                #         max_depth=3,
                #         use_label_encoder=False,
                #         eval_metric='logloss'
                #     )
                #     model.fit(X_vect, y_train_enc)
                #     print("fit bitti")
                # except Exception as e:
                #     print("XGB hata:", e)

                # print("geldi 6")
                # proc = psutil.Process(os.getpid())

                # print("DEBUG: before fit")
                # print("Type X_train_diff:", type(X_train_diff))
                # print("Length X_train_diff:", len(X_train_diff))
                # if isinstance(X_train_diff, (list, tuple)) and len(X_train_diff)>0:
                #     print("Type of first element:", type(X_train_diff[0]))
                #     print("Sample element keys (if dict):", list(X_train_diff[0].keys())[:20] if isinstance(X_train_diff[0], dict) else str(X_train_diff[0])[:200])
                # # memory
                # print("Memory (MB):", proc.memory_info().rss/1024/1024)
                start = time.time()
                ml_pipeline.fit(X_train_diff, y_train_enc)
                print("Fit finished in", time.time() - start, "seconds")

                # ml_pipeline.fit(X_train_diff, y_train)

                # === Model Kaydet ===
                model_path = os.path.join(results_dir, f"model_fold_{count}.pkl")
                joblib.dump(ml_pipeline, model_path)
                print(f"Model saved: {model_path}")

                # === Train/Test skorları ===
                y_train_pred = ml_pipeline.predict(X_train_diff)
                train_score = f1_score(y_train_enc, y_train_pred, pos_label=1)
                train_scores_res.append(train_score)

                X_breast_test_scaled = fold_change_scaler_metab.transform([X_breast_mapped[i] for i in test_index])
                X_tr_test_scaled = fold_change_scaler_gene.transform([X_tr[i] for i in test_index])
                X_test_transformed = metabolitics_transformer.transform(X=X_breast_test_scaled, X_tr=X_tr_test_scaled)
                X_test_diff = diff_score_pipe.transform(X=X_test_transformed)

                y_test_pred = ml_pipeline.predict(X_test_diff)
                test_score = f1_score(y_test_enc, y_test_pred, pos_label=1)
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
                    X_train_diff, train_index, y_train, 
                    os.path.join(results_dir, f"react_diff_scores_train_fold_{count}.csv")
                )
                save_diff_scores(
                    X_test_diff, test_index, y_test, 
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
