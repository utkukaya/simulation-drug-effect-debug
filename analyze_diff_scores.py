import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import matplotlib.colors as mcolors
import os

def compare_diff_scores(drug_path, train_or_test, fold_num, drug_id):
    # === Dosyaları oku ===
    drug_df = pd.read_csv(drug_path)
    normal_df = pd.read_csv(f"/ari/users/scelik/metabOmics-main-local/scripts/results/react_diff_scores_{train_or_test}_fold_{fold_num}.csv")

    # === Ortak örnekleri bul ===
    common_samples = set(drug_df["SampleID"]).intersection(set(normal_df["SampleIndex"]))

    # === Çıktı klasörü ===
    folder_path = f"figures_for_diff_scores/{drug_id}"
    os.makedirs(folder_path, exist_ok=True)

    for sample_id in common_samples:
        save_path = f"{folder_path}/diff_scores_fold_{fold_num}_{drug_id}_sample_{sample_id}_{train_or_test}.jpg"

        if os.path.exists(save_path):
            print(f"{save_path} zaten mevcut, atlanıyor.")
            continue

        print(f"{save_path} kaydediliyor...")

        # === Seçilen örneğe ait satırları al ===
        row_drug = drug_df[drug_df["SampleID"] == sample_id].set_index("SampleID")
        row_react = normal_df[normal_df["SampleIndex"] == sample_id].set_index("SampleIndex")

        # === Ortak metabolitleri bul ===
        common_mets = [col for col in row_drug.columns if col in row_react.columns and col != "Label"]

        # === Farkları hesapla ve sırala ===
        diffs = (row_drug[common_mets].iloc[0] - row_react[common_mets].iloc[0]).sort_values(ascending=False)

        # === Güvenli renk skalası oluştur ===
        vmin, vmax = diffs.min(), diffs.max()
        if vmin == vmax or vmin > 0 or vmax < 0:
            norm = mcolors.Normalize(vmin=vmin, vmax=vmax)
        else:
            norm = mcolors.TwoSlopeNorm(vmin=vmin, vcenter=0, vmax=vmax)

        cmap = plt.cm.RdYlGn
        colors = [cmap(norm(val)) for val in diffs.values]

        # === MaxDiff Bar Plot ===
        plt.figure(figsize=(20, 10))
        sns.barplot(x=diffs.index, y=diffs.values, palette=colors)
        plt.axhline(0, color='black', linewidth=0.8)
        plt.xticks(
            ticks=range(0, len(diffs), max(1, len(diffs)//20)),
            labels=diffs.index[::max(1, len(diffs)//20)],
            rotation=60,
            ha='right'
        )
        plt.ylabel("Difference (Drug - React)")
        plt.title(f"MaxDiff Bar Chart for Sample {sample_id}")
        plt.tight_layout()
        plt.savefig(save_path, dpi=300)
        plt.close()  # Bellek sızıntısını önler


import os
import re

results_dir = "/ari/users/scelik/metabOmics-main-local/scripts/results_with_drug_folded_model_test/results_with_drug_folded_model_test"
all_results = []

for drug_folder in os.listdir(results_dir):
    drug_path = os.path.join(results_dir, drug_folder)
    if not os.path.isdir(drug_path):
        continue

    for file_name in os.listdir(drug_path):
        if not file_name.endswith(".csv"):
            continue
        
        if not file_name.startswith(f"{drug_folder}_fold_"):
            continue

        file_path = os.path.join(drug_path, file_name)
        fold_match = re.search(r"fold_(\d+)", file_name)
        fold_num = int(fold_match.group(1)) if fold_match else None
        train_or_test = "train" if "train" in file_path else "test"
        print(drug_folder, fold_num, train_or_test)
        compare_diff_scores(file_path, train_or_test, fold_num, drug_folder)
