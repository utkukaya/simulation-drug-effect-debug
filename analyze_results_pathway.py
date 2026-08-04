import os
import re
import pandas as pd
from collections import defaultdict


pathway_groups = [
    "Central Carbon & Energy Metabolism",
    "Amino Acid & Nitrogen Metabolism",
    "Lipid, Steroid, & Membrane Metabolism",
    "Nucleotide Metabolism",
    "Cellular Transport Architecture",
    "Complex Glycan & Structural Carbohydrate Metabolism",
    "Vitamins, Cofactors, & Xenobiotic Metabolism",
    "Boundary, Maintenance, & System Demands"
]


for pathway_group in pathway_groups:
    
    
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
                print(pathway_group, file)
                if not file.endswith(f"_predictions_{pathway_group}.csv"):
                    continue
    
                full_path = os.path.join(
                    root,
                    file
                )
    
                print(full_path)            
                if "_pathways" not in full_path:
                    continue
    
                match = pattern.search(
                    full_path
                )
    
                if not match:
                    continue
    
                disease = match.group(1)
                drug_id = match.group(2)
    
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
    

        safe_pathway_group = re.sub(r"[^\w\s]", "", pathway_group)
        safe_pathway_group = safe_pathway_group.replace(" ", "_")
        
        output_file = (
            f"all_drug_summary_pathway_{safe_pathway_group}.csv"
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