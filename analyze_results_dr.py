import os
import re
import pandas as pd
from collections import defaultdict


def summarize_drug_results_df(root_dir):

    results = defaultdict(
        lambda: defaultdict(
            lambda: {
                "healthy": set(),
                "cancer": set()
            }
        )
    )

    pattern = re.compile(
        r"results_with_18_04_2026_xgboost_(.*?)_(DB\d+)_new"
    )

    print("Scanning prediction files...")

    for root, dirs, files in os.walk(root_dir):

        for file in files:

            if not file.endswith("_predictions.csv"):
                continue

            full_path = os.path.join(
                root,
                file
            )
            
            # Eski sonuç klasörlerini atla
            if "_22_06_2026" in full_path:
                continue
            
            #print(full_path)            
            if "_pathways" in full_path:
                continue

            match = pattern.search(
                full_path
            )

            if not match:
                continue

            disease = match.group(1)
            drug_id = match.group(2)
            if(disease == "breast" and drug_id == "DB00675"):
                print(full_path)
            try:

                df = pd.read_csv(
                    full_path
                )

            except Exception as e:

                print(
                    "Failed:",
                    full_path,
                    e
                )

                continue

            if len(df) == 0:
                continue

            for _, row in df.iterrows():

                sample_id = int(
                    row["SampleID"]
                )

                converted = bool(
                    row["CancerToHealthy"]
                )

                print(sample_id, " - ", converted) 
                if converted:

                    results[
                        disease
                    ][
                        drug_id
                    ][
                        "healthy"
                    ].add(
                        sample_id
                    )

                else:

                    results[
                        disease
                    ][
                        drug_id
                    ][
                        "cancer"
                    ].add(
                        sample_id
                    )

    rows = []

    for disease in sorted(
        results.keys()
    ):

        for drug in sorted(
            results[disease].keys()
        ):
            healthy_ids = sorted(
                results[disease][drug]["healthy"]
            )

            cancer_ids = sorted(
                results[disease][drug]["cancer"]
            )

            print(drug, " - ", disease, " - ", healthy_ids, " - ", cancer_ids)  

            rows.append({

                "disease":
                    disease,

                "drug":
                    drug,

                "cancer_to_healthy":
                    healthy_ids,

                "cancer_to_cancer":
                    cancer_ids,

                "n_cancer_to_healthy":
                    len(healthy_ids),

                "n_cancer_to_cancer":
                    len(cancer_ids),

                "conversion_rate":
                    len(healthy_ids)
                    /
                    (
                        len(healthy_ids)
                        +
                        len(cancer_ids)
                    )
                    if (
                        len(healthy_ids)
                        +
                        len(cancer_ids)
                    ) > 0
                    else 0

            })

    summary_df = pd.DataFrame(
        rows
    )

    output_file = (
        "all_drug_summary_dr_26072026.csv"
    )

    summary_df.to_csv(
        output_file,
        index=False
    )

    print(
        f"Saved: {output_file}"
    )

    return summary_df


summary_df = summarize_drug_results_df(
    "/arf/scratch/acakmak/results_18_04_2026"
)

print(summary_df.head())