# Normal libraries
import numpy as np
import pandas as pd
import joblib  # en üste ekle
from preprocessing import *
from preprocessing.metabolitics_pipeline import MetaboliticsPipeline
import json
from sklearn_utils.preprocessing import *
from utils import load_metabolite_mapping
# Sklearn libraries
from sklearn_utils.utils import SkUtilsIO, filter_by_label
from sklearn_utils.preprocessing import FeatureRenaming
from sklearn.pipeline import Pipeline
from sklearn.decomposition import PCA
from sklearn.feature_extraction import DictVectorizer
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
from sklearn.tree import DecisionTreeClassifier
from sklearn.preprocessing import MinMaxScaler, StandardScaler
from sklearn.svm import SVC
from sklearn_utils.visualization import plot_heatmap
from sklearn_utils.utils import feature_importance_report
from sklearn.model_selection import cross_val_score, StratifiedKFold, KFold, cross_validate
from sklearn.base import clone
from sklearn.utils import shuffle
from sklearn.metrics import accuracy_score
from sklearn.metrics import f1_score

def record_classification_indices(y_true, y_pred, indices, file_obj, set_name):
    misclassified = [indices[i] for i, (t, p) in enumerate(zip(y_true, y_pred)) if t != p]
    correctly_classified = [indices[i] for i, (t, p) in enumerate(zip(y_true, y_pred)) if t == p]
    correctly_predicted_healthy = [indices[i] for i, (t, p) in enumerate(zip(y_true, y_pred)) if t == p and t == "healthy"]
    correctly_predicted_cancer = [indices[i] for i, (t, p) in enumerate(zip(y_true, y_pred)) if t == p and t == "c"]

    file_obj.write(f"\n=== {set_name.upper()} SET ===\n")
    file_obj.write(f"Misclassified {set_name} indices: {misclassified}\n")
    file_obj.write(f"Correctly classified {set_name} indices: {correctly_classified}\n")
    file_obj.write(f"Correctly predicted healthy {set_name} indices: {correctly_predicted_healthy}\n")
    file_obj.write(f"Correctly predicted cancer {set_name} indices: {correctly_predicted_cancer}\n")


if __name__ == "__main__":
    # Set options for what ?
    # pd.set_option('display.max_columns', None)
    # pd.set_option('display.max_rows', None)
    # pd.set_option('display.float_format', '{:.2g}'.format)

    # Read data
    X_breast, y_breast = SkUtilsIO("/ari/users/scelik/metabOmics-main-local/omicNetwork/Databases/metabData_coad.csv").from_csv(label_column='Factors')
    X_tr, y_tr = SkUtilsIO("/ari/users/scelik/metabOmics-main-local/omicNetwork/Databases/geneData_coad.csv").from_csv(label_column='Factors')

    drugs_df = pd.read_csv("/ari/users/scelik/metabOmics-main-local/omicNetwork/Databases/final_parsed_data_with_just_short_indications.csv")
    drugs = list(drugs_df["DrugBank ID"].unique())
    print("Number of drugs: ", len(drugs))

    name_mapping_transformer = FeatureRenaming(load_metabolite_mapping("new-synonym", X_breast, "Coad_Cancer"))
    X_breast_mapped = name_mapping_transformer.fit_transform(X_breast, y_breast)
    print("Number of matched metabolite : ", len(X_breast_mapped[0]))

    metabolitics_transformer = MetaboliticsTransformer()
    # metabolitics_transformer = MetaboliticsTransformer(drug=list(["DB00539"]))
    # metabolitics_transformer = MetaboliticsTransformer(drug=drugs)

    diff_score_pipe = MetaboliticsPipeline([
        'reaction-diff'
        #'feature-selection',
        #'pathway-transformer',
        #'transport-pathway-elimination'
    ])

    # Define cross-validation parameters
    n_splits = 10

    train_scores_res = []
    test_scores_res = []

    dosya_adi = "coad_react_error_v0.txt"
    classified_indices_file_name = "classified_indices"
    count = 1

    with open(dosya_adi, 'w') as json_file:

        skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=43)

        # Iterate over the splits
        for train_index, test_index in skf.split(X_breast, y_breast):
            try :
                y_train, y_test = [y_breast[i] for i in train_index], [y_breast[i] for i in test_index]

                # Fold Change Scaling
                fold_change_scaler_metab = FoldChangeScaler('healthy')
                X_breast_train_scaled = fold_change_scaler_metab.fit_transform(X=[X_breast_mapped[i] for i in train_index], y=y_train)
                print("fold change scaler metab")
                fold_change_scaler_gene = FoldChangeScaler('healthy')
                X_tr_scaled = fold_change_scaler_gene.fit_transform(X=[X_tr[i] for i in train_index], y=y_train)
                print("fold change scaler gene")

                X_train_transformed = metabolitics_transformer.transform(
                    X=X_breast_train_scaled, X_tr=X_tr_scaled, y=y_train)
                print("reaction diff score")
                X_train_diff = diff_score_pipe.fit_transform(X=X_train_transformed, y=y_train)

                ml_pipeline = Pipeline([
                    ('vect', DictVectorizer(sparse=False)),
                    ('pca', PCA()),
                    ('std', StandardScaler()),
                    ('clf', LogisticRegression(C=0.3e-11, random_state=43))
                ])
                ml_pipeline.fit(X_train_diff, y_train)
                model_path = f"coad_model_fold_{count}.pkl"
                joblib.dump(ml_pipeline, model_path)
                print(f"Model saved to {model_path}")
                y_train_pred = ml_pipeline.predict(X_train_diff)
                #json_file.write(f'y_train : {y_train}\n')
                #json_file.write(f'y_train_pred : {y_train_pred}\n')
                train_score = f1_score(y_train, y_train_pred, pos_label='healthy')
                train_scores_res.append(train_score)

                # Evaluate the pipeline on the test set
                X_breast_test_scaled = fold_change_scaler_metab.transform(X=[X_breast_mapped[i] for i in test_index])
                X_tr_test_scaled = fold_change_scaler_gene.transform(X=[X_tr[i] for i in test_index])
                X_test_transformed = metabolitics_transformer.transform(X=X_breast_test_scaled, X_tr=X_tr_test_scaled)
                X_test_diff = diff_score_pipe.transform(X=X_test_transformed)

                y_test_pred = ml_pipeline.predict(X_test_diff)
                #json_file.write(f'y_test : {y_test}\n')
                #json_file.write(f'y_test_pred : {y_test_pred}\n')
                test_score = f1_score(y_test, y_test_pred, pos_label='healthy')
                test_scores_res.append(test_score)

                with open(f"{classified_indices_file_name}_{count}_results.txt", "w") as f:
                    record_classification_indices(y_test, y_test_pred, test_index, f, "test")
                    record_classification_indices(y_train, y_train_pred, train_index, f, "train")


                react_diff_score = "coad_react_v0_diff_score_fold_" + str(count) + ".txt"
                with open(react_diff_score, 'w') as react_diff_file:
                    react_diff_file.write(f'\nTrain diff score: {X_train_diff}\n')
                    react_diff_file.write(f'\nTest diff score: {X_test_diff}\n')
                    react_diff_file.write(f'\ny_train: {y_train}\n')
                    react_diff_file.write(f'\ny_test: {y_test}\n')

                count += 1
            except Exception as e:
                json_file.write(f'Error occured : {str(e)}\n')
                break
    with open('scores_react_coad_v0_normal.txt', 'w') as f:
        try:
            average_accuracy = np.mean(test_scores_res)
            std_dev_accuracy = np.std(test_scores_res)

            average_train_score = np.mean(train_scores_res)
            std_dev_train_score = np.std(train_scores_res)

            f.write(f'Test F1 Scores: {test_scores_res}\n')
            f.write(f'Train F1 Scores: {train_scores_res}\n')

            f.write(f'Average Test Score: {average_accuracy}\n')
            f.write(f'Standard Deviation of Test Score: {std_dev_accuracy}\n')

            f.write(f'Average Train Score: {average_train_score}\n')
            f.write(f'Standard Deviation of Train Score: {std_dev_train_score}\n')
        except Exception as e:
            f.write(f'Error occured : {str(e)}\n')
