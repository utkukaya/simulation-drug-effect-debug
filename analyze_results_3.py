import os
import re
import pandas as pd
from collections import defaultdict


def summarize_drug_results_df(root_dir):

    results = defaultdict(lambda: defaultdict(lambda: {
        "healthy": set(),
        "cancer": set()
    }))

    path_pattern = re.compile(
        r"results_with_18_04_2026_xgboost_(.*?)_(DB\d+)_new"
    )

    line_pattern = re.compile(
        r"Index\s+([\d\.]+):\s+True Label\s*=\s*([\d\.]+),\s*Predicted\s*=\s*(\d+)"
    )

    print("🔍 Scanning directory...")

    for root, dirs, files in os.walk(root_dir):

        for file in files:

            if not file.startswith("retest_results_fold_"):
                continue

            full_path = os.path.join(root, file)

            match = path_pattern.search(full_path)

            if not match:
                continue

            disease = match.group(1)
            drug_id = match.group(2)

            with open(full_path, "r") as f:
                text = f.read()

            for m in line_pattern.finditer(text):

                sample_id = int(float(m.group(1)))
                true_label = int(float(m.group(2)))
                pred_label = int(float(m.group(3)))

                # sadece başlangıçta cancer olan sample'lar
                if true_label != 0:
                    continue

                if pred_label == 1:
                    results[disease][drug_id]["healthy"].add(sample_id)
                else:
                    results[disease][drug_id]["cancer"].add(sample_id)

    rows = []

    for disease in sorted(results.keys()):

        for drug in sorted(results[disease].keys()):

            rows.append({
                "disease": disease,
                "drug": drug,
                "cancer_to_healthy": sorted(
                    results[disease][drug]["healthy"]
                ),
                "cancer_to_cancer": sorted(
                    results[disease][drug]["cancer"]
                ),
                "n_cancer_to_healthy": len(
                    results[disease][drug]["healthy"]
                ),
                "n_cancer_to_cancer": len(
                    results[disease][drug]["cancer"]
                )
            })

    summary_df = pd.DataFrame(rows)

    
    excel_path = "all_drug_summary.csv"
    summary_df.to_csv(excel_path, index=False)
    
    print(f"✅ Excel saved: {excel_path}")
    
    return summary_df
    
    
summary_df = summarize_drug_results_df(
    "/arf/scratch/acakmak/results_18_04_2026"
)
