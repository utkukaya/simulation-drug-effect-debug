from collections import defaultdict
import numpy as np
import pandas as pd

def compute_pathway_scores(model, df, metric='mean', sample_column='SampleID', group_label=None):
    """
    Birden fazla sample içeren bir DF'deki reaction diff-score'lardan
    pathway skorlarını hesaplayarak wide-format bir pathway matrisi döndürür.

    Output columns:
        SampleID | Pathway1 | Pathway2 | ... | Group (opsiyonel)
    """

    # === 1. Reaction → Pathway mapping ===
    pathway_to_reactions = defaultdict(list)
    for rxn in model.reactions:
        if rxn.subsystem:
            pathway_to_reactions[rxn.subsystem].append(rxn.id)

    # === 2. Reaction kolonlarını bul ===
    reaction_cols = [c for c in df.columns if c not in [sample_column, "Label", "Group"]]

    # === 3. Tüm sample'lar için pathway skorları ===
    output_rows = []

    for idx, row in df.iterrows():
        sample_id = row[sample_column]
        reaction_scores = row[reaction_cols].to_dict()

        # Sample için pathway skorlarını tutacağımız dict
        sample_pathway_scores = {sample_column: sample_id}

        if group_label is not None:
            sample_pathway_scores["Group"] = group_label

        # Her pathway için skor hesapla
        for pathway, rxns in pathway_to_reactions.items():
            scores = [reaction_scores[r] for r in rxns if r in reaction_scores]

            if not scores:
                sample_pathway_scores[pathway] = np.nan
                continue

            if metric == 'mean':
                score_val = np.mean(scores)
            elif metric == 'sum':
                score_val = np.sum(scores)
            elif metric == 'max':
                score_val = np.max(scores)
            elif metric == 'min':
                score_val = np.min(scores)
            else:
                raise ValueError("metric must be one of: mean, sum, max, min")

            sample_pathway_scores[pathway] = score_val

        output_rows.append(sample_pathway_scores)

    # === 4. Wide format DataFrame oluştur ===
    df_out = pd.DataFrame(output_rows)

    # SampleID başa gelsin
    cols = [sample_column] + [c for c in df_out.columns if c not in [sample_column]]
    df_out = df_out[cols]

    return df_out

