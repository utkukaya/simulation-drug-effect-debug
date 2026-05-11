import pandas as pd 
import os 

BASE_DIR = os.path.dirname(os.path.abspath(__file__))


def ensure_sample_id(df, from_col):
    df = df.copy()
    df["SampleID"] = df[from_col].astype(str)
    if from_col != "SampleID":
        df.drop(columns=[from_col], inplace=True)
    return df


# def read_data(fold_num=1):

#     # === Dosyaları oku ===
#     train_without = pd.read_csv(f"{BASE_DIR}/../uhem_results/results/react_diff_scores_train_fold_{fold_num}.csv")
#     test_without = pd.read_csv(f"{BASE_DIR}/../uhem_results/results/react_diff_scores_test_fold_{fold_num}.csv")


#     train_with = pd.read_csv(f"{BASE_DIR}/../uhem_results_new/results_with_drug_folded_model_test_new_081225/DB00002/DB00002_fold_{fold_num}_train_diff_scores.csv")
#     test_with = pd.read_csv(f"{BASE_DIR}/../uhem_results_new/results_with_drug_folded_model_test_new_081225/DB00002/DB00002_fold_{fold_num}_test_diff_scores.csv")
#     # train_with = pd.read_csv(f"uhem_results/results_with_drug_folded_model_test/DB00002/DB00002_fold_{fold_num}_train_diff_scores.csv")
#     # test_with = pd.read_csv(f"uhem_results/results_with_drug_folded_model_test/DB00002/DB00002_fold_{fold_num}_test_diff_scores.csv")


#     # train_with = pd.read_csv(f"uhem_results/results_with_drug_folded_model_test/DB00112/DB00112_fold_{fold_num}_train_diff_scores.csv")
#     # test_with = pd.read_csv(f"uhem_results/results_with_drug_folded_model_test/DB00112/DB00112_fold_{fold_num}_test_diff_scores.csv")

#     # === Train ve test'i birleştir ===
#     df_without_drug = pd.concat([train_without, test_without], ignore_index=True)
#     df_with_drug = pd.concat([train_with, test_with], ignore_index=True)

#     # === Ortak sample kolonuna göre sıralama ===
#     df_without_drug = df_without_drug.sort_values(by="SampleIndex").reset_index(drop=True)
#     df_with_drug = df_with_drug.sort_values(by="SampleID").reset_index(drop=True)

#     import re

#     def parse_cancer_prediction_file(file_path):
#         """
#         Dosya formatı:
#         Index X: True Label = c, Predicted = Y

#         Predicted 1 → cancer_to_healthy_indices
#         Predicted 0 → cancer_to_cancer_indices
#         """
#         cancer_to_healthy_indices = []
#         cancer_to_cancer_indices = []

#         pattern = r"Index\s+(\d+):.*Predicted\s*=\s*(\d+)"

#         with open(file_path, "r") as f:
#             for line in f:
#                 line = line.strip()
#                 match = re.match(pattern, line)
#                 if match:
#                     idx = int(match.group(1))
#                     pred = int(match.group(2))

#                     if pred == 1:
#                         cancer_to_healthy_indices.append(idx)
#                     else:  # pred == 0
#                         cancer_to_cancer_indices.append(idx)

#         return cancer_to_healthy_indices, cancer_to_cancer_indices


#     all_cancer_to_healthy_indices = []
#     all_cancer_to_cancer_indices = []

#     for i in range(1,11):
#         cancer_to_healthy_indices, cancer_to_cancer_indices = parse_cancer_prediction_file((f"{BASE_DIR}/../uhem_results/results_with_drug_folded_model_test/DB00002/retest_results_fold_{i}.txt"))
#         all_cancer_to_healthy_indices.extend(cancer_to_healthy_indices)
#         all_cancer_to_cancer_indices.extend(cancer_to_cancer_indices)


#     healthy_samples_without_drug = df_without_drug[df_without_drug["Label"] == "healthy"]
#     healthy_samples_with_drug = df_with_drug[df_with_drug["Label"] == "healthy"]
#     cancer_samples_without_drug = df_without_drug[df_without_drug["Label"] == "c"]
#     cancer_samples_with_drug = df_with_drug[df_with_drug["Label"] == "c"]
#     cancer_to_cancer_samples_with_drug = df_with_drug[df_with_drug['SampleID'].isin(all_cancer_to_cancer_indices)].copy()
#     cancer_to_healthy_samples_with_drug = df_with_drug[df_with_drug['SampleID'].isin(all_cancer_to_healthy_indices)].copy()

#     return healthy_samples_without_drug, cancer_samples_without_drug, cancer_to_healthy_samples_with_drug, cancer_to_cancer_samples_with_drug
#     # indices_to_remove = set(all_cancer_to_healthy_indices + all_cancer_to_cancer_indices)


def read_data(fold_num=1, drug_id = "DB00002",folder_before_drug="results_with_lr_11_01_2026_c_3_breast", drug_folder="results_with_drug_folded_model_test_04_01_2026_th_00001", healthy_label="healthy", cancer_label="c"):
    path_results_without = f"truba/{folder_before_drug}/react_diff_scores"
    path_results_with = f"truba/{drug_folder}/{drug_id}/{drug_id}_fold"
    path_retest = f"truba/{drug_folder}/{drug_id}/retest_results_fold"
    # path_results_with = f"truba/results_with_drug_folded_model_test_22_12_2025/{drug_id}/{drug_id}_fold"
    # path_retest = f"truba/results_with_drug_folded_model_test_22_12_2025/{drug_id}/retest_results_fold"
    # === Dosyaları oku ===
    train_without = pd.read_csv(f"{BASE_DIR}/../{path_results_without}_train_fold_{fold_num}.csv")
    test_without  = pd.read_csv(f"{BASE_DIR}/../{path_results_without}_test_fold_{fold_num}.csv")

    train_with = pd.read_csv(
        f"{BASE_DIR}/../{path_results_with}_{fold_num}_train_diff_scores.csv"
    )
    test_with = pd.read_csv(
        f"{BASE_DIR}/../{path_results_with}_{fold_num}_test_diff_scores.csv"
    )

    # === Train + test birleştir ===
    df_without_drug = pd.concat([train_without, test_without], ignore_index=True)
    df_with_drug    = pd.concat([train_with, test_with], ignore_index=True)

    # === SampleID normalize et ===
    df_without_drug = ensure_sample_id(df_without_drug, from_col="SampleIndex")
    df_with_drug    = ensure_sample_id(df_with_drug,    from_col="SampleID")

    # === Sırala ===
    df_without_drug = df_without_drug.sort_values(by="SampleID").reset_index(drop=True)
    df_with_drug    = df_with_drug.sort_values(by="SampleID").reset_index(drop=True)

    # # === Prediction file parsing ===
    # import re

    # def parse_cancer_prediction_file(file_path):
    #     cancer_to_healthy = []
    #     cancer_to_cancer = []
    #     pattern = r"Index\s+(\d+):.*Predicted\s*=\s*(\d+)"

    #     with open(file_path) as f:
    #         for line in f:
    #             m = re.match(pattern, line.strip())
    #             if m:
    #                 idx, pred = int(m.group(1)), int(m.group(2))
    #                 if pred == "healthy":
    #                 #if pred == 1:
    #                     cancer_to_healthy.append(str(idx))
    #                 else:
    #                     cancer_to_cancer.append(str(idx))
    #     return cancer_to_healthy, cancer_to_cancer

    import re

    def parse_cancer_prediction_file(file_path):
        cancer_to_healthy = []
        cancer_to_cancer = []

        # pattern = r"Index\s+(\d+):.*Predicted\s*=\s*(\w+)"
        pattern = r"Index\s+([\d\.]+):.*Predicted\s*=\s*(\w+)"


        with open(file_path) as f:
            for line in f:
                m = re.search(pattern, line)
                if m:
                    # idx = int(m.group(1))
                    idx = int(float(m.group(1)))
                    pred = m.group(2)

                    if pred == "healthy":
                        cancer_to_healthy.append(str(idx))
                    else:
                        cancer_to_cancer.append(str(idx))

        return cancer_to_healthy, cancer_to_cancer


    all_cancer_to_healthy = []
    all_cancer_to_cancer = []

    for i in range(1, 11):
        h, c = parse_cancer_prediction_file(
            f"{BASE_DIR}/../{path_retest}_{i}.txt"
        )
        all_cancer_to_healthy.extend(h)
        all_cancer_to_cancer.extend(c)

    # === Grupları ayır ===
    healthy_samples_without_drug = df_without_drug[df_without_drug["Label"] == healthy_label]
    cancer_samples_without_drug  = df_without_drug[df_without_drug["Label"] == cancer_label]

    cancer_to_healthy_samples_with_drug = df_with_drug[
        df_with_drug["SampleID"].isin(all_cancer_to_healthy)
    ].copy()

    cancer_to_cancer_samples_with_drug = df_with_drug[
        df_with_drug["SampleID"].isin(all_cancer_to_cancer)
    ].copy()

    return (
        healthy_samples_without_drug,
        cancer_samples_without_drug,
        cancer_to_healthy_samples_with_drug,
        cancer_to_cancer_samples_with_drug
    )



def filter_columns_according_to_neighbors(df_h, df_c, df_c_h, df_c_c, drug_id="DB00002", neighbor_radius=2):

    # all_neighbors = pd.read_csv(f"{BASE_DIR}/../coad_cancer_neighbors_2_radius_{drug_id}.csv")
    all_neighbors = pd.read_csv(f"{BASE_DIR}/../coad_cancer_neighbors_0_radius_{drug_id}_random_walk.csv")

    if(neighbor_radius == 1):
        all_neighbors = pd.read_csv(f"{BASE_DIR}/../coad_cancer_neighbors_1_radius_{drug_id}.csv")

    if(neighbor_radius == 0):
        all_neighbors = pd.read_csv(f"{BASE_DIR}/../coad_cancer_neighbors_0_radius_{drug_id}_random_walk.csv")

    
    cols_to_keep = all_neighbors["label"].tolist() + ["SampleID", "SampleIndex", "Label"]
    cols_to_keep = list(dict.fromkeys(cols_to_keep))

    ex_cols = [col for col in df_h.columns 
            if col.lower().startswith("ex")]

    healthy_samples_without_drug_filtered = df_h.drop(
        columns=ex_cols,
        errors="ignore"
    )

    cancer_samples_without_drug_filtered = df_c.drop(
        columns=ex_cols,
        errors="ignore"
    )

    cancer_to_healthy_samples_with_drug_filtered = df_c_h.drop(
        columns=ex_cols,
        errors="ignore"
    )

    cancer_to_cancer_samples_with_drug_filtered = df_c_c.drop(
        columns=ex_cols,
        errors="ignore"
    )

    healthy_samples_without_drug_filtered = healthy_samples_without_drug_filtered.loc[:, 
        df_h.columns.intersection(cols_to_keep)
    ]

    cancer_samples_without_drug_filtered = cancer_samples_without_drug_filtered.loc[:, 
        df_c.columns.intersection(cols_to_keep)
    ]

    cancer_to_healthy_samples_with_drug_filtered = cancer_to_healthy_samples_with_drug_filtered.loc[:, 
        df_c_h.columns.intersection(cols_to_keep)
    ]

    cancer_to_cancer_samples_with_drug_filtered = cancer_to_cancer_samples_with_drug_filtered.loc[:, 
        df_c_c.columns.intersection(cols_to_keep)
    ]

    return healthy_samples_without_drug_filtered, cancer_samples_without_drug_filtered, cancer_to_healthy_samples_with_drug_filtered, cancer_to_cancer_samples_with_drug_filtered



def filter_columns_by_excluding_neighbors(df_h, df_c, df_c_h, df_c_c):

    all_neighbors = pd.read_csv(f"{BASE_DIR}/../coad_cancer_neighbors_2_radius.csv")
    
    cols_to_remove = all_neighbors["All_Neighbor"].tolist()
    cols_to_remove = list(dict.fromkeys(cols_to_remove))

    ex_cols = [col for col in df_h.columns 
            if col.lower().startswith("ex")]

    healthy_samples_without_drug_filtered = df_h.drop(
        columns=cols_to_remove + ex_cols,
        errors="ignore"
    )

    cancer_samples_without_drug_filtered = df_c.drop(
        columns=cols_to_remove + ex_cols,
        errors="ignore"
    )

    cancer_to_healthy_samples_with_drug_filtered = df_c_h.drop(
        columns=cols_to_remove + ex_cols,
        errors="ignore"
    )

    cancer_to_cancer_samples_with_drug_filtered = df_c_c.drop(
        columns=cols_to_remove + ex_cols,
        errors="ignore"
    )

    return healthy_samples_without_drug_filtered, cancer_samples_without_drug_filtered, cancer_to_healthy_samples_with_drug_filtered, cancer_to_cancer_samples_with_drug_filtered

