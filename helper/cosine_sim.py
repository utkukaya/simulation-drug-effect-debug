import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from sklearn.preprocessing import StandardScaler
from sklearn.metrics.pairwise import cosine_similarity

# def cosine_similarity_4dfs(
#     df_h, df_c, df_c_h, df_c_c,
#     features=None,
#     sample_col="SampleID",
#     scale=True,
#     figsize=(18, 14),
#     show_ticklabels=True,
#     save_path=None,
#     title="Cosine Similarity"
# ):

#     # -----------------------
#     # 1) DF'leri birleştir
#     # -----------------------
#     def tag_df(df, group):
#         df = df.copy()
#         df["group"] = group
#         return df

#     df_all = pd.concat([
#         tag_df(df_h, "H"),
#         tag_df(df_c, "C"),
#         tag_df(df_c_h, "C_to_H"),
#         tag_df(df_c_c, "C_to_C")
#     ], ignore_index=True)

#     # -----------------------
#     # 2) Feature seçimi
#     # -----------------------
#     drop_cols = ["group", "Label", sample_col]
#     if features is None:
#         features = df_all.drop(columns=[c for c in drop_cols if c in df_all.columns]).columns.tolist()

#     X = df_all[features].replace([np.inf, -np.inf], np.nan)
#     X = X.fillna(X.mean())

#     # -----------------------
#     # 3) Scale
#     # -----------------------
#     if scale:
#         scaler = StandardScaler()
#         X = scaler.fit_transform(X)

#     X = pd.DataFrame(
#         X,
#         columns=features,
#         index=df_all[sample_col]
#     )

#     # -----------------------
#     # 4) Sample etiketleri (DF + SampleID)
#     # -----------------------
#     df_all["sample_label"] = (
#         df_all["group"] + " | " + df_all[sample_col].astype(str)
#     )

#     X.index = df_all["sample_label"]

#     # -----------------------
#     # 5) Cosine similarity
#     # -----------------------
#     cos_sim = cosine_similarity(X)

#     cos_sim_df = pd.DataFrame(
#         cos_sim,
#         index=X.index,
#         columns=X.index
#     )

#     # -----------------------
#     # 6) Group sırasına göre sırala
#     # -----------------------
#     order = (
#         df_all[["sample_label", "group"]]
#         .drop_duplicates()
#         .sort_values("group")["sample_label"]
#         .tolist()
#     )

#     cos_sim_df = cos_sim_df.loc[order, order]

#     # -----------------------
#     # 7) Heatmap
#     # -----------------------
#     plt.figure(figsize=figsize)
#     sns.heatmap(
#         cos_sim_df,
#         cmap="viridis",
#         xticklabels=show_ticklabels,
#         yticklabels=show_ticklabels,
#         vmin=0,
#         vmax=1
#     )

#     # -----------------------
#     # 8) Group boundary çizgileri
#     # -----------------------
#     group_sizes = (
#         df_all.groupby("group")["sample_label"]
#         .nunique()
#         .sort_index()
#         .values
#     )

#     boundaries = np.cumsum(group_sizes)

#     for b in boundaries[:-1]:
#         plt.axhline(b, color="white", lw=2)
#         plt.axvline(b, color="white", lw=2)

#     plt.title(title)
#     plt.xlabel("Samples (Group | SampleID)")
#     plt.ylabel("Samples (Group | SampleID)")
#     plt.tight_layout()
#     if save_path is not None:
#         plt.savefig(save_path, dpi=300)
#     plt.show()

#     return cos_sim_df, df_all


import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from sklearn.preprocessing import StandardScaler
from sklearn.metrics.pairwise import cosine_similarity, cosine_distances


def cosine_similarity_4dfs(
    df_h, df_c, df_c_h, df_c_c,
    features=None,
    sample_col="SampleID",
    scale=False,
    figsize=(18, 14),
    show_ticklabels=True,
    save_path=None,
    title="Cosine Similarity"
):

    # -----------------------
    # 1) DF'leri birleştir
    # -----------------------
    def tag_df(df, group):
        df = df.copy()
        df["group"] = group
        return df

    df_all = pd.concat([
        tag_df(df_h,   "H"),
        tag_df(df_c,   "C"),
        tag_df(df_c_h, "C_to_H"),
        tag_df(df_c_c, "C_to_C")
    ], ignore_index=True)

    # -----------------------
    # 2) Feature seçimi
    # -----------------------
    drop_cols = ["group", "Label", sample_col]
    if features is None:
        features = df_all.drop(
            columns=[c for c in drop_cols if c in df_all.columns]
        ).columns.tolist()

    X = df_all[features].replace([np.inf, -np.inf], np.nan)

    # ✅ FIX 1: fillna ÖNCE, sonra numpy array'e çevir
    X = X.fillna(X.mean())

    # -----------------------
    # 3) Scale
    # -----------------------
    if scale:
        scaler = StandardScaler()
        X_values = scaler.fit_transform(X)  # numpy array döner
    else:
        X_values = X.values  # ✅ FIX 2: explicit .values ile numpy array al

    # # ✅ FIX 3: NaN kontrolü — scale=False durumunda da güvenlik için
    # if np.isnan(X_values).any():
    #     print("[WARN] NaN detected after preprocessing, filling with 0...")
    #     X_values = np.nan_to_num(X_values, nan=0.0)

    # ✅ FIX 3: NaN güvenlik kontrolü — mean ile doldur
    if np.isnan(X_values).any():
        print("[WARN] NaN detected after preprocessing, filling with column means...")
        col_means = np.nanmean(X_values, axis=0)          # her feature'ın mean'i
        nan_mask = np.isnan(X_values)                      # NaN konumları
        X_values[nan_mask] = np.take(col_means, np.where(nan_mask)[1])  # yerleştir

    # -----------------------
    # 4) Sample etiketleri (DF + SampleID)
    # -----------------------
    df_all["sample_label"] = (
        df_all["group"] + " | " + df_all[sample_col].astype(str)
    )

    X = pd.DataFrame(
        X_values,
        columns=features,
        index=df_all["sample_label"]   # ✅ FIX 4: index burada doğrudan set edildi
    )

    # -----------------------
    # 5) Cosine similarity
    # -----------------------
    cos_sim = cosine_similarity(X_values)  # ✅ FIX 5: numpy array direkt ver

    cos_sim_df = pd.DataFrame(
        cos_sim,
        index=X.index,
        columns=X.index
    )

    # -----------------------
    # 6) Group sırasına göre sırala
    # -----------------------
    order = (
        df_all[["sample_label", "group"]]
        .drop_duplicates()
        .sort_values("group")["sample_label"]
        .tolist()
    )

    cos_sim_df = cos_sim_df.loc[order, order]

    # -----------------------
    # 7) Heatmap
    # -----------------------
    plt.figure(figsize=figsize)
    sns.heatmap(
        cos_sim_df,
        cmap="viridis",
        xticklabels=show_ticklabels,
        yticklabels=show_ticklabels,
        vmin=-1,
        vmax=1
    )

    # -----------------------
    # 8) Group boundary çizgileri
    # -----------------------
    group_sizes = (
        df_all.groupby("group")["sample_label"]
        .nunique()
        .sort_index()
        .values
    )

    boundaries = np.cumsum(group_sizes)

    for b in boundaries[:-1]:
        plt.axhline(b, color="white", lw=2)
        plt.axvline(b, color="white", lw=2)

    plt.title(title)
    plt.xlabel("Samples (Group | SampleID)")
    plt.ylabel("Samples (Group | SampleID)")
    plt.tight_layout()
    if save_path is not None:
        plt.savefig(save_path, dpi=300)
    plt.show()

    return cos_sim_df, df_all