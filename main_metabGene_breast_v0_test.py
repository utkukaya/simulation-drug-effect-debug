import re
import numpy as np
import pandas as pd
import joblib
from preprocessing import *
from preprocessing.metabolitics_pipeline import MetaboliticsPipeline
from sklearn_utils.utils import SkUtilsIO
from sklearn_utils.preprocessing import FeatureRenaming, FoldChangeScaler
from utils import load_metabolite_mapping

def extract_correctly_predicted_cancer_indices(file_path):
    with open(file_path, "r") as f:
        content = f.read()
    match = re.search(r"Correctly predicted cancer test indices: \[([^\]]*)\]", content)
    if not match:
        raise ValueError("Dosyada 'Correctly predicted cancer test indices' kısmı bulunamadı.")
    indices = [int(x.strip()) for x in match.group(1).split(",") if x.strip().isdigit()]
    return indices

if __name__ == "__main__":
    drugs_df = pd.read_csv("omicNetwork/Databases/final_parsed_data_with_just_short_indications.csv")
    breast_drugs_df = drugs_df[drugs_df["Short Indications"].str.contains("breast", case=False, na=False)]
    for drug_id in breast_drugs_df['DrugBank ID'].unique():

        classified_file = "model_results/classified_indices_3_results.txt"
        test_indices = extract_correctly_predicted_cancer_indices(classified_file)
        print(f"Loaded correctly predicted cancer test indices: {test_indices}")

        # === 2. Veriyi yükle ===
        X_breast, y_breast = SkUtilsIO("omicNetwork/Databases/metabData_breast.csv").from_csv(label_column='Factors')
        X_tr, y_tr = SkUtilsIO("omicNetwork/Databases/geneData_breast.csv").from_csv(label_column='Factors')

        # === 3. Mapping işlemi ===
        name_mapping_transformer = FeatureRenaming(load_metabolite_mapping("new-synonym", X_breast, "Breast_Cancer"))
        X_breast_mapped = name_mapping_transformer.fit_transform(X_breast, y_breast)

        # === 4. Pipeline'ları hazırla ===
        # metabolitics_transformer = MetaboliticsTransformer()
        metabolitics_transformer = MetaboliticsTransformer(drug=list([drug_id]))

        diff_score_pipe = MetaboliticsPipeline(['reaction-diff'])

        # === 5. Modeli yükle ===
        fold_num = 1
        model_path = "model_results/breast_model_fold_3.pkl"
        ml_pipeline = joblib.load(model_path)
        print(f"Model loaded from {model_path}")

        # === 6. FoldChange ile normalize et ===
        fold_change_scaler_metab = FoldChangeScaler('healthy')
        fold_change_scaler_gene = FoldChangeScaler('healthy')
        X_breast_scaled = fold_change_scaler_metab.fit_transform(X_breast, y_breast)
        X_tr_scaled = fold_change_scaler_gene.fit_transform(X_tr, y_breast)

        # === 7. Seçilen örnekleri al ===
        X_breast_test = [X_breast_scaled[i] for i in test_indices]
        X_tr_test = [X_tr_scaled[i] for i in test_indices]
        y_test = [y_breast[i] for i in test_indices]


        # === 8. Diff score hesapla ===

        # Tüm veriyi kullanarak diff_score_pipe'i fit et
        X_all_transformed = metabolitics_transformer.transform(X=X_breast_scaled, X_tr=X_tr_scaled, y=y_breast)

        # Diff pipeline'ı fit et (healthy referans buradan öğrenilir)
        X_all_diff = diff_score_pipe.fit_transform(X=X_all_transformed, y=y_breast)

        # Sadece test indekslerine karşılık gelen satırları al
        X_test_diff = [X_all_diff[i] for i in test_indices]
        y_test = [y_breast[i] for i in test_indices]

        # # === 8. Diff score hesapla ===
        # X_test_transformed = metabolitics_transformer.transform(X=X_breast_test, X_tr=X_tr_test, y=y_test)
        # # X_test_diff = diff_score_pipe.fit_transform(X=X_test_transformed, y=y_test)
        # X_test_diff = diff_score_pipe.transform(X_test_transformed)

        # === 9. Model ile tahmin yap ===
        y_pred = ml_pipeline.predict(X_test_diff)

        # === 10. Sonuçları yaz ===
        output_file = f"retest_results/retest_results_fold_{fold_num}_{drug_id}.txt"
        with open(output_file, "w") as f:
            for i, idx in enumerate(test_indices):
                f.write(f"Index {idx}: True Label = {y_test[i]}, Predicted = {y_pred[i]}\n")
            same_preds = sum([1 for i, v in enumerate(y_pred) if v == y_test[i]])
            f.write(f"\nSame predictions as before: {same_preds}/{len(test_indices)}\n")

        print(f"Re-test results saved to {output_file}")
