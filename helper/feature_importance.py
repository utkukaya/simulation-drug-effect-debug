import shap
import numpy as np
import pandas as pd
from joblib import load

def top20_diffscore_shap_with_pickle(
    healthy, cancer, drug_h, drug_c, model_path, feature_num = 20
):

    # --------------------------
    # 1) Pipeline modelini yükle
    # --------------------------
    model = load(model_path)
    vect = model.named_steps["vect"]
    pca  = model.named_steps["pca"]
    # std  = model.named_steps["std"]
    clf  = model.named_steps["clf"]

    # --------------------------
    # 2) DataFrame → dict list
    # --------------------------
    def df_to_dict(df):
        return df.to_dict(orient="records")

    X = pd.concat([healthy, cancer, drug_h, drug_c])
    X_dict = df_to_dict(X)

    # --------------------------
    # 3) Pipeline içindeki transform 
    # --------------------------
    X_vect = vect.transform(X_dict)        # dict → numeric
    X_pca  = pca.transform(X_vect)         # PCA dönüşümü
    # X_std  = std.transform(X_pca)          # scaling

    # --------------------------
    # 4) TreeExplainer kullan
    # --------------------------
    # explainer = shap.TreeExplainer(clf)
    # shap_values = explainer.shap_values(X_pca)
    explainer = shap.LinearExplainer(clf, X_pca)
    shap_values = explainer.shap_values(X_pca)

    # İkili sınıflamada shap_values liste verir
    if isinstance(shap_values, list):
        shap_values = shap_values[1]

    # --------------------------
    # 5) PCA SHAP → gerçek feature SHAP
    # --------------------------
    # PCA: original_features x n_components
    # shap_values_pca: n_samples x n_components

    shap_real = np.dot(shap_values, pca.components_)   # n_samples x original_features
    shap_mean = np.mean(np.abs(shap_real), axis=0)

    feature_names = vect.feature_names_  # orijinal feature adları


    feature_importance = pd.DataFrame({
        "Feature": feature_names,
        "Mean_SHAP": shap_mean
    })

    valid_features = set(X.columns)

    feature_importance = feature_importance[
        feature_importance["Feature"].isin(valid_features)
    ]

    return feature_importance.sort_values("Mean_SHAP", ascending=False).head(feature_num)



import lime.lime_tabular
import numpy as np
import pandas as pd
from joblib import load


def lime_top20_for_sample(df, sample_id, model_path):

    # --------------------------
    # 1) Pipeline modelini yükle
    # --------------------------
    model = load(model_path)
    vect = model.named_steps["vect"]
    pca  = model.named_steps["pca"]
    std  = model.named_steps["std"]
    clf  = model.named_steps["clf"]

    # --------------------------
    # 2) Sample'ı bul
    # --------------------------
    row = df[df["SampleID"] == sample_id]
    if row.empty:
        raise ValueError(f"SampleID {sample_id} DF içinde bulunamadı.")

    row = row.drop(columns=["SampleID"])
    X_dict = row.to_dict(orient="records")

    # --------------------------
    # 3) Pipeline transform
    # --------------------------
    X_vect = vect.transform(X_dict)
    X_pca  = pca.transform(X_vect)
    X_std  = std.transform(X_pca)

    # --------------------------
    # 4) LIME hazırlığı
    # --------------------------
    explainer = lime.lime_tabular.LimeTabularExplainer(
        training_data=np.zeros_like(X_std),
        feature_names=[f"PCA{i+1}" for i in range(X_std.shape[1])],
        mode="classification"
    )

    explanation = explainer.explain_instance(
        data_row=X_std[0],
        predict_fn=clf.predict_proba,
        num_features=X_std.shape[1]
    )

    # --------------------------
    # 5) LIME hangi label için yaptıysa onu al
    # --------------------------
    selected_label = list(explanation.local_exp.keys())[0]

    lime_list = explanation.as_list(label=selected_label)

    # PCA feature index + weight to vector
    lime_weights_pca = np.zeros(X_std.shape[1])

    for name, w in lime_list:
        idx = int(name.replace("PCA", "").split()[0]) - 1
        lime_weights_pca[idx] = w

    # --------------------------
    # 6) PCA → Orijinal feature dönüşümü
    # --------------------------
    # lime_original = PCA_weights @ PCA_components
    lime_original = lime_weights_pca @ pca.components_

    feature_names = vect.feature_names_


    df_cols = set(map(str, df.columns))


    df_lime = pd.DataFrame({
        "Feature": feature_names,
        "LIME_Weight": lime_original
    })

    filtered_df_lime = df_lime[df_lime["Feature"].isin(df_cols)]

    return filtered_df_lime.reindex(
        filtered_df_lime.LIME_Weight.abs()
        .sort_values(ascending=False)
        .head(20)
        .index
    )



import matplotlib.pyplot as plt

def plot_lime_top20_bar(top20_df, sample_id="7", save_path = None):
    """
    top20_features_lime DataFrame'i alır
    Feature vs LIME_Weight bar grafiği çizer.
    """

    df = top20_df.copy()
    df = df.sort_values("LIME_Weight", ascending=True)  # daha güzel görünür

    plt.figure(figsize=(20, 10))
    
    colors = ["red" if w < 0 else "green" for w in df["LIME_Weight"]]

    plt.barh(df["Feature"], df["LIME_Weight"], color=colors)
    plt.xlabel("LIME Weight", fontsize=12)
    plt.ylabel("Feature", fontsize=12)
    plt.title(f"Top 20 LIME Features (Sample {sample_id})", fontsize=14)

    plt.tight_layout()

    # if(save_path is not None):
    #     plt.savefig(save_path, dpi=300)
        
    plt.show()
