from sklearn.preprocessing import StandardScaler
import umap
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

def umap_on_top_features_and_centroids(
    df_h, df_c, df_c_h, df_c_c,
    top_features,
    n_neighbors=15,
    min_dist=0.1,
    n_components=2,
    random_state=42
):
    # -----------------------
    # 1) Grupları birleştir
    # -----------------------
    df_all = pd.concat([
        df_h.assign(group="H"),
        df_c.assign(group="C"),
        df_c_h.assign(group="C_to_H"),
        df_c_c.assign(group="C_to_C")
    ], ignore_index=True)

    # -----------------------
    # 2) Sadece top SHAP feature’lar
    # -----------------------
    X = df_all[top_features].copy()
    y = df_all["group"]

    X = X.replace([np.inf, -np.inf], np.nan)
    X = X.fillna(X.mean())

    # -----------------------
    # 3) Standardizasyon
    # -----------------------
    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X)

    # -----------------------
    # 4) UMAP
    # -----------------------
    reducer = umap.UMAP(
        n_neighbors=n_neighbors,
        min_dist=min_dist,
        n_components=n_components,
        metric="euclidean",
        random_state=random_state
    )

    X_umap = reducer.fit_transform(X_scaled)

    df_umap = pd.DataFrame(
        X_umap,
        columns=[f"UMAP{i+1}" for i in range(n_components)]
    )
    df_umap["group"] = y.values

    # -----------------------
    # 5) Centroid’ler
    # -----------------------
    centroids = df_umap.groupby("group").mean()

    # -----------------------
    # 6) Plot
    # -----------------------
    plt.figure(figsize=(10, 8))

    colors = {
        "H": "green",
        "C": "red",
        "C_to_H": "blue",
        "C_to_C": "black"
    }

    for g in df_umap.group.unique():
        plt.scatter(
            df_umap[df_umap.group == g]["UMAP1"],
            df_umap[df_umap.group == g]["UMAP2"],
            label=g,
            alpha=0.4,
            color=colors[g]
        )

        # centroid
        plt.scatter(
            centroids.loc[g, "UMAP1"],
            centroids.loc[g, "UMAP2"],
            color=colors[g],
            edgecolor="yellow",
            s=300,
            marker="X"
        )

    plt.xlabel("UMAP1")
    plt.ylabel("UMAP2")
    plt.title("UMAP on XGBoost Top-20 SHAP Diff Scores")
    plt.legend()
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.show()

    return df_umap, centroids



from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

def pca_on_top_features_and_centroids(
    df_h, df_c, df_c_h, df_c_c,
    top_features,
    n_components=2
):
    # -----------------------
    # 1) Grupları birleştir
    # -----------------------
    df_all = pd.concat([
        df_h.assign(group="H"),
        df_c.assign(group="C"),
        df_c_h.assign(group="C_to_H"),
        df_c_c.assign(group="C_to_C")
    ], ignore_index=True)

    # -----------------------
    # 2) Sadece top SHAP feature’lar
    # -----------------------
    X = df_all[top_features].copy()
    y = df_all["group"]

    X = X.replace([np.inf, -np.inf], np.nan)
    X = X.fillna(X.mean())

    # -----------------------
    # 3) Standardizasyon
    # -----------------------
    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X)

    # -----------------------
    # 4) PCA
    # -----------------------
    pca = PCA(n_components=n_components)
    X_pca = pca.fit_transform(X_scaled)

    df_pca = pd.DataFrame(
        X_pca,
        columns=[f"PC{i+1}" for i in range(n_components)]
    )
    df_pca["group"] = y.values

    # -----------------------
    # 5) Centroid’ler
    # -----------------------
    centroids = df_pca.groupby("group").mean()

    # -----------------------
    # 6) Plot
    # -----------------------
    plt.figure(figsize=(10, 8))

    colors = {
        "H": "green",
        "C": "red",
        "C_to_H": "blue",
        "C_to_C": "black"
    }

    for g in df_pca.group.unique():
        plt.scatter(
            df_pca[df_pca.group == g]["PC1"],
            df_pca[df_pca.group == g]["PC2"],
            label=g,
            alpha=0.4,
            color=colors[g]
        )

        # centroid
        plt.scatter(
            centroids.loc[g, "PC1"],
            centroids.loc[g, "PC2"],
            color=colors[g],
            edgecolor="yellow",
            s=300,
            marker="X"
        )

    plt.xlabel("PC1")
    plt.ylabel("PC2")
    plt.title("PCA on XGBoost Top-20 SHAP Diff Scores")
    plt.legend()
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.show()

    return df_pca, centroids




import pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
from sklearn.manifold import TSNE
import umap
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np


# def cluster_diff_scores(
#     df_h, df_c, df_d_c_h, df_d_c_c=None,
#     save_path=None,
#     clustering_num=2,
#     method="tsne"   # "pca", "tsne", "umap"
# ):

#     # 1. SampleIndex → SampleID
#     # for df in [df_h, df_c, df_d_c_h, df_d_c_c]:
#     #     if "SampleIndex" in df.columns:
#     #         df.rename(columns={"SampleIndex": "SampleID"}, inplace=True)

#     for i, df in enumerate([df_h, df_c, df_d_c_h, df_d_c_c]):
#         if "SampleIndex" in df.columns:
#             df.rename(columns={"SampleIndex": "SampleID"}, inplace=True)
#         elif "SampleID" not in df.columns:
#             df["SampleID"] = [f"S{i}_{j}" for j in range(len(df))]

#     # 2. Ortak numeric kolonları bul
#     common_cols = (
#         set(df_h.columns)
#         .intersection(df_c.columns)
#         .intersection(df_d_c_h.columns)
#         .intersection(df_d_c_c.columns)
#     )

#     common_cols = [c for c in common_cols if c not in ["SampleID", "Label", "Group"]]
#     common_cols = [c for c in common_cols if pd.api.types.is_numeric_dtype(df_h[c])]
#     common_cols = sorted(common_cols)

#     print(f"Common {len(common_cols)} metabolites found")

#     # 3. Grupları ekle
#     df_h["Group"] = "Healthy_without_drug"
#     df_c["Group"] = "Cancer_without_drug"
#     df_d_c_h["Group"] = "Drug C → H"
#     df_d_c_c["Group"] = "Drug C → C"

#     if df_d_c_c is not None:
#         df_d_c_c["Group"] = "Drug C → C"
#     # 4. Combine

#     combined = pd.concat([
#         df_h[["SampleID", "Group"] + common_cols],
#         df_c[["SampleID", "Group"] + common_cols],
#         df_d_c_h[["SampleID", "Group"] + common_cols],
#         df_d_c_c[["SampleID", "Group"] + common_cols]
#     ], ignore_index=True)

#     # 5. X matrisi
#     X = combined[common_cols].replace([np.inf, -np.inf], np.nan)
#     X = X.fillna(X.mean())

#     # 6. Scaling
#     scaler = StandardScaler()
#     X_scaled = scaler.fit_transform(X)

#     # === 7. KMeans ===
#     kmeans = KMeans(n_clusters=clustering_num, random_state=42, n_init=10)
#     combined["Cluster"] = kmeans.fit_predict(X_scaled)

#     # === 8. Embedding method ===
#     if method.lower() == "pca":
#         reducer = PCA(n_components=2)
#         X_emb = reducer.fit_transform(X_scaled)
#         label_x = "PCA1"
#         label_y = "PCA2"

#     elif method.lower() == "tsne":
#         reducer = TSNE(n_components=2, perplexity=30, learning_rate=200, random_state=42)
#         X_emb = reducer.fit_transform(X_scaled)
#         label_x = "t-SNE1"
#         label_y = "t-SNE2"

#     elif method.lower() == "umap":
#         reducer = umap.UMAP(
#             n_neighbors=15,
#             min_dist=0.1,
#             n_components=2,
#             metric="euclidean",
#             random_state=42
#         )
#         X_emb = reducer.fit_transform(X_scaled)
#         label_x = "UMAP1"
#         label_y = "UMAP2"

#     else:
#         raise ValueError("method must be: 'pca', 'tsne', 'umap'")

#     # Embed sonucu ekle
#     combined[label_x] = X_emb[:, 0]
#     combined[label_y] = X_emb[:, 1]

#     # --- Plot ---
#     group_markers = {
#         "Healthy_without_drug": "o",
#         "Cancer_without_drug": "s",
#         "Drug C → H": "D",
#         "Drug C → C": "X"
#     }

#     cluster_palette = sns.color_palette("Set1", clustering_num)

#     plt.figure(figsize=(20, 10))

#     sns.scatterplot(
#         data=combined,
#         x=label_x,
#         y=label_y,
#         hue="Cluster",            # renk = cluster
#         palette=cluster_palette,
#         style="Group",            # sembol = group
#         markers=group_markers,
#         s=200,
#         alpha=0.9
#     )

#     plt.title(f"Clustering on Diff Scores using {method.upper()}", fontsize=16)
#     plt.xlabel(label_x)
#     plt.ylabel(label_y)
#     plt.grid(alpha=0.3)
#     plt.tight_layout()

#     if save_path:
#         plt.savefig(save_path, dpi=300)

#     plt.show()

#     return combined

def cluster_diff_scores(
    df_h,
    df_c,
    df_d_c_h,
    df_d_c_c=None,          # 👈 opsiyonel
    save_path=None,
    clustering_num=2,
    method="tsne",           # "pca", "tsne", "umap"
    title= "Clustering on Diff Scores using"
):

    # --------------------------------------------------
    # 1. Aktif dataframe'leri ve grup isimlerini topla
    # --------------------------------------------------
    dfs = [
        (df_h, "Healthy_without_drug"),
        (df_c, "Cancer_without_drug"),
        (df_d_c_h, "Drug C → H")
    ]

    if df_d_c_c is not None:
        dfs.append((df_d_c_c, "Drug C → C"))

    processed_dfs = []

    # --------------------------------------------------
    # 2. SampleID güvenli şekilde oluştur + Group ekle
    # --------------------------------------------------
    for i, (df, group_name) in enumerate(dfs):
        df = df.copy()

        if "SampleIndex" in df.columns:
            df.rename(columns={"SampleIndex": "SampleID"}, inplace=True)
        elif "SampleID" not in df.columns:
            df["SampleID"] = [f"S{i}_{j}" for j in range(len(df))]

        df["Group"] = group_name
        processed_dfs.append(df)

    # --------------------------------------------------
    # 3. Ortak numeric kolonları bul
    # --------------------------------------------------
    common_cols = set(processed_dfs[0].columns)

    for df in processed_dfs[1:]:
        common_cols &= set(df.columns)

    common_cols = [
        c for c in common_cols
        if c not in ["SampleID", "Label", "Group"]
        and pd.api.types.is_numeric_dtype(processed_dfs[0][c])
    ]

    common_cols = sorted(common_cols)
    print(f"Common {len(common_cols)} metabolites found")

    # --------------------------------------------------
    # 4. Combine
    # --------------------------------------------------
    combined = pd.concat(
        [df[["SampleID", "Group"] + common_cols] for df in processed_dfs],
        ignore_index=True
    )

    # --------------------------------------------------
    # 5. X matrisi
    # --------------------------------------------------
    X = combined[common_cols].replace([np.inf, -np.inf], np.nan)
    X = X.fillna(X.mean())

    # --------------------------------------------------
    # 6. Scaling
    # --------------------------------------------------
    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X)

    # --------------------------------------------------
    # 7. KMeans
    # --------------------------------------------------
    kmeans = KMeans(n_clusters=clustering_num, random_state=42, n_init=10)
    combined["Cluster"] = kmeans.fit_predict(X_scaled)

    # --------------------------------------------------
    # 8. Embedding
    # --------------------------------------------------
    if method.lower() == "pca":
        reducer = PCA(n_components=2)
        X_emb = reducer.fit_transform(X_scaled)
        label_x, label_y = "PCA1", "PCA2"

    elif method.lower() == "tsne":
        reducer = TSNE(
            n_components=2,
            perplexity=30,
            learning_rate=200,
            random_state=42
        )
        X_emb = reducer.fit_transform(X_scaled)
        label_x, label_y = "t-SNE1", "t-SNE2"

    elif method.lower() == "umap":
        reducer = umap.UMAP(
            n_neighbors=15,
            min_dist=0.1,
            n_components=2,
            metric="euclidean",
            random_state=42
        )
        X_emb = reducer.fit_transform(X_scaled)
        label_x, label_y = "UMAP1", "UMAP2"

    else:
        raise ValueError("method must be: 'pca', 'tsne', 'umap'")

    combined[label_x] = X_emb[:, 0]
    combined[label_y] = X_emb[:, 1]

    # --------------------------------------------------
    # 9. Plot
    # --------------------------------------------------
    group_markers = {
        "Healthy_without_drug": "o",
        "Cancer_without_drug": "s",
        "Drug C → H": "D",
        "Drug C → C": "X"
    }

    cluster_palette = sns.color_palette("Set1", clustering_num)

    plt.figure(figsize=(20, 10))

    sns.scatterplot(
        data=combined,
        x=label_x,
        y=label_y,
        hue="Cluster",
        palette=cluster_palette,
        style="Group",
        markers=group_markers,
        s=200,
        alpha=0.9
    )

    plt.title(f"{title} ({method.upper()})", fontsize=16)
    plt.xlabel(label_x)
    plt.ylabel(label_y)
    plt.grid(alpha=0.3)
    plt.tight_layout()

    if save_path:
        plt.savefig(save_path, dpi=300)

    plt.show()

    return combined





import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from sklearn.preprocessing import StandardScaler

def hierarchical_clustering_4dfs(
    df_h, df_c, df_c_h, df_c_c,
    features=None,
    method="ward",
    metric="euclidean",
    save_path=None,
    suptitle="Hierarchical Clustering (SampleID-based)",
    xticklabels=False
):
    import pandas as pd
    import numpy as np
    import seaborn as sns
    import matplotlib.pyplot as plt
    from sklearn.preprocessing import StandardScaler
    from matplotlib.patches import Patch

    # -----------------------
    # 0) SampleID uyumu
    # -----------------------
    df_h = df_h.copy()
    df_c = df_c.copy()
    df_c_h = df_c_h.copy()
    df_c_c = df_c_c.copy()

    # df_h & df_c : SampleIndex -> SampleID
    # df_h["SampleID"] = df_h["SampleIndex"]
    # df_c["SampleID"] = df_c["SampleIndex"]

    # -----------------------
    # 1) Group tag
    # -----------------------
    def tag_df(df, group):
        df = df.copy()
        df["group"] = group
        return df

    df_all = pd.concat([
        tag_df(df_h, "H"),
        tag_df(df_c, "C"),
        tag_df(df_c_h, "C_to_H"),
        tag_df(df_c_c, "C_to_C")
    ], ignore_index=True)

    # -----------------------
    # 2) Feature seçimi
    # -----------------------
    drop_cols = ["group", "Label", "SampleID", "SampleIndex"]
    drop_cols = [c for c in drop_cols if c in df_all.columns]

    if features is None:
        features = df_all.drop(columns=drop_cols).columns.tolist()

    X = df_all[features]
    X = X.replace([np.inf, -np.inf], np.nan)
    X = X.fillna(X.mean())

    # -----------------------
    # 3) Scale
    # -----------------------
    # scaler = StandardScaler()
    # X_scaled = scaler.fit_transform(X)

    X_scaled = pd.DataFrame(
        # X_scaled,
        X.values,
        columns=features,
        index=df_all["SampleID"]   # 🔥 GERÇEK SAMPLE ID
    )

    # -----------------------
    # 4) Row colors
    # -----------------------
    palette = {
        "H": "green",
        "C": "red",
        "C_to_H": "blue",
        "C_to_C": "black"
    }

    row_colors = df_all.set_index("SampleID")["group"].map(palette)

    # -----------------------
    # 5) Clustermap
    # -----------------------
    g = sns.clustermap(
        X_scaled,
        method=method,
        metric=metric,
        row_colors=row_colors,
        xticklabels=xticklabels,
        yticklabels=True,
        cmap="RdBu_r", 
        figsize=(20, 10)
    )

    # -----------------------
    # 6) Legend (sağ üst)
    # -----------------------
    legend_elements = [
        Patch(facecolor="green", label="H"),
        Patch(facecolor="red", label="C"),
        Patch(facecolor="blue", label="C_to_H"),
        Patch(facecolor="black", label="C_to_C")
    ]

    g.ax_heatmap.legend(
        handles=legend_elements,
        title="Groups",
        loc="upper left",
        bbox_to_anchor=(1.02, 1),
        borderaxespad=0
    )

    plt.suptitle(suptitle, y=1.02)

    if save_path is not None:
        plt.savefig(save_path, dpi=300, bbox_inches="tight")

    plt.show()

    return df_all, g
