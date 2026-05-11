
import numpy as np
import pandas as pd
from sklearn.metrics.pairwise import cosine_similarity, euclidean_distances


# def groupwise_distance_metrics(df_h, df_c, df_c_h, df_c_c=None):
#     """
#     Computes groupwise similarity / distance metrics between groups.

#     Returns
#     -------
#     pd.DataFrame with:
#     - Mean / Median Cosine Similarity
#     - Mean / Median Cosine Distance
#     - Mean / Median Euclidean Distance
#     - Pairwise Count
#     """

#     def prep(df):
#         return df.drop(columns=["SampleID", "Label"], errors="ignore").values

#     X = {
#         "H": prep(df_h),
#         "C": prep(df_c),
#         "Drug(C>H)": prep(df_c_h),
#     }

#     pairs = [
#         ("H", "H"),
#         ("H", "C"),
#         ("Drug(C>H)", "Drug(C>H)"),
#         ("Drug(C>H)", "H"),
#         ("Drug(C>H)", "C"),
#         ("C", "C"),
#     ]

#     results = []

#     for a, b in pairs:
#         Xa, Xb = X[a], X[b]

#         # --- Cosine similarity ---
#         cos_sim = cosine_similarity(Xa, Xb)
#         cos_dist = 1.0 - cos_sim

#         # --- Euclidean distance ---
#         euc_dist = euclidean_distances(Xa, Xb)

#         results.append({
#             "Group Pair": f"{a} - {b}",

#             "Mean Cosine Similarity": float(np.mean(cos_sim)),
#             "Median Cosine Similarity": float(np.median(cos_sim)),

#             "Mean Cosine Distance": float(np.mean(cos_dist)),
#             "Median Cosine Distance": float(np.median(cos_dist)),

#             "Mean Euclidean Distance": float(np.mean(euc_dist)),
#             "Median Euclidean Distance": float(np.median(euc_dist)),

#             "Pairwise Count": Xa.shape[0] * Xb.shape[0],
#         })

#     return pd.DataFrame(results)

import numpy as np
import pandas as pd
from sklearn.metrics.pairwise import cosine_similarity, euclidean_distances


def groupwise_distance_metrics(
    df_h,
    df_c,
    df_c_h=None,
    df_c_c=None,
    min_samples=1
):
    """
    Computes groupwise similarity / distance metrics between groups.
    Handles empty / missing groups safely.

    Parameters
    ----------
    df_h : pd.DataFrame
        Healthy samples
    df_c : pd.DataFrame
        Cancer samples
    df_c_h : pd.DataFrame or None
        Drug-applied cancer predicted as healthy
    df_c_c : pd.DataFrame or None
        Drug-applied cancer predicted as cancer
    min_samples : int
        Minimum samples required to compute pairwise metrics

    Returns
    -------
    pd.DataFrame
    """

    def prep(df):
        if df is None or len(df) < min_samples:
            return None
        X = df.drop(columns=["SampleID", "Label"], errors="ignore").values
        if X.shape[0] < min_samples:
            return None
        return X

    # --- Prepare groups ---
    X = {
        "H": prep(df_h),
        "C": prep(df_c),
        "Drug(C>H)": prep(df_c_h),
        "Drug(C>C)": prep(df_c_c),
    }

    # --- Define desired pairs ---
    pairs = [
        ("H", "H"),
        ("H", "C"),
        ("C", "C"),
        ("Drug(C>H)", "Drug(C>H)"),
        ("Drug(C>H)", "H"),
        ("Drug(C>H)", "C"),
        ("Drug(C>C)", "Drug(C>C)"),
        ("Drug(C>C)", "H"),
        ("Drug(C>C)", "C"),
    ]

    results = []

    for a, b in pairs:
        Xa, Xb = X.get(a), X.get(b)

        # Skip if one of the groups is missing / empty
        if Xa is None or Xb is None:
            continue

        # --- Compute distances ---
        cos_sim = cosine_similarity(Xa, Xb)
        cos_dist = 1.0 - cos_sim
        euc_dist = euclidean_distances(Xa, Xb)

        results.append({
            "Group Pair": f"{a} - {b}",

            "Mean Cosine Similarity": float(np.mean(cos_sim)),
            "Median Cosine Similarity": float(np.median(cos_sim)),

            "Mean Cosine Distance": float(np.mean(cos_dist)),
            "Median Cosine Distance": float(np.median(cos_dist)),

            "Mean Euclidean Distance": float(np.mean(euc_dist)),
            "Median Euclidean Distance": float(np.median(euc_dist)),

            "Pairwise Count": Xa.shape[0] * Xb.shape[0],
        })

    return pd.DataFrame(results)
