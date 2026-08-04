"""
Case Study: Secilen 2-3 Ilacin Ag Uzerindeki Etki Mekanizmasi

Senin MetaboliticsAnalysis sinifini kullanarak, her ilac icin:

  1) DrugBank hedef genlerini bulur (drug_analyzer.drug_target)
  2) Bu genlerden BFS ile DOGRUDAN ulasilan reaksiyonlari bulur
     (gene_to_reactions -- senin mevcut fonksiyonun, degistirilmedi)
  3) Bu reaksiyonlarin subsystem/pathway bilgisini (Recon3D model
     annotasyonundan) cikarir
  4) Ilac UYGULANMADAN ONCE ve SONRA (apply_blocked_reactions_to_model ile)
     bu reaksiyonlarin FVA (flux variability) araligini karsilastirir --
     "hangi flux'i ne kadar kesiyor" sorusunun sayisal cevabi
  5) Subsystem seviyesinde ozet + gorsel + markdown rapor uretir

DOLDURMAN GEREKEN KISIM:
  - MetaboliticsAnalysis sinifinin bulundugu .py dosyasinin import yolu
  - CASE_STUDY_DRUGS listesi (analiz edilecek 2-3 ilac DrugBank ID'si)
"""

import os
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from cobra.flux_analysis.variability import flux_variability_analysis

# TODO: MetaboliticsAnalysis sinifinin bulundugu dosyaya gore duzelt
from analysis import MetaboliticsAnalysis   # <-- adjust


# =====================================================
# CONFIG
# =====================================================

MODEL_NAME = "recon3D"

# Analiz edilecek 2-3 ilac (DrugBank ID)
CASE_STUDY_DRUGS = [
    "DB00544",
    "DB00563",
    "DB00675",
    "DB00783",
    "DB00990",
    "DB12015",
    "DB00848",
    "DB09343",
]

OUTPUT_DIR = "case_study_mechanism"
os.makedirs(OUTPUT_DIR, exist_ok=True)


# =====================================================
# PART 1 -- tek bir ilac icin mekanizma analizi
# =====================================================

def analyze_drug_mechanism(drug_id, model_name=MODEL_NAME):
    """
    Bir ilacin ag uzerindeki DOGRUDAN etki mekanizmasini cikarir:
      target_genes                 : DrugBank hedef genleri
      directly_affected_reactions  : BFS ile ulasilan reaksiyon ID'leri
      fva_comparison                : ilac oncesi/sonrasi FVA karsilastirmasi
                                       (subsystem, GPR, range azalma % dahil)
    """

    print(f"\n{'='*80}\n{drug_id} analiz ediliyor\n{'='*80}")

    ma = MetaboliticsAnalysis(model=model_name, drug=drug_id)
    G, _ = ma._load_graph()

    target_genes = ma.drug_analyzer.drug_target(drug_id)
    if not target_genes:
        print(f"  {drug_id}: DrugBank hedef geni bulunamadi, atlanıyor")
        return None

    print(f"  Hedef genler ({len(target_genes)}): {target_genes}")

    blocked_reactions = ma.gene_to_reactions(drug_id, G)
    reaction_ids = sorted({
        r if isinstance(r, str) else r.get_id()
        for r in blocked_reactions
    })

    if not reaction_ids:
        print(f"  {drug_id}: hedef genler modeldeki hicbir reaksiyona bagli degil, atlanıyor")
        return None

    print(f"  Dogrudan etkilenen reaksiyon sayisi: {len(reaction_ids)}")

    # ---- Reaksiyon meta-bilgisi (subsystem, GPR, baseline bound) ----
    reaction_info = []
    for rid in reaction_ids:
        try:
            rxn = ma.model.reactions.get_by_id(rid)
            reaction_info.append({
                "reaction_id": rid,
                "reaction_name": rxn.name,
                "subsystem": rxn.subsystem,
                "gpr": rxn.gene_reaction_rule,
                "baseline_lb": rxn.lower_bound,
                "baseline_ub": rxn.upper_bound,
            })
        except KeyError:
            print(f"    Uyari: {rid} modelde bulunamadi, atlanıyor")

    if not reaction_info:
        print(f"  {drug_id}: hicbir reaksiyon modelde eslesmedi")
        return None

    reaction_info_df = pd.DataFrame(reaction_info).set_index("reaction_id")

    # ---- Baseline FVA (ilac YOK) ----
    print("  Baseline FVA calisiyor...")
    with ma.model:
        fva_baseline = flux_variability_analysis(
            ma.model, reaction_list=reaction_ids, processes=1
        )

    # ---- Post-drug FVA (hedef genlerin baglandigi reaksiyonlar suppress edilmis) ----
    print("  Post-drug FVA calisiyor...")
    with ma.model:
        ma.apply_blocked_reactions_to_model(blocked_reactions)
        fva_postdrug = flux_variability_analysis(
            ma.model, reaction_list=reaction_ids, processes=1
        )

    comparison = fva_baseline.join(
        fva_postdrug, lsuffix="_baseline", rsuffix="_postdrug"
    )
    comparison["range_baseline"] = (
        comparison["maximum_baseline"] - comparison["minimum_baseline"]
    )
    comparison["range_postdrug"] = (
        comparison["maximum_postdrug"] - comparison["minimum_postdrug"]
    )
    comparison["range_reduction_pct"] = (
        (comparison["range_baseline"] - comparison["range_postdrug"])
        / comparison["range_baseline"].replace(0, np.nan)
    ) * 100

    result_df = reaction_info_df.join(comparison)
    result_df = result_df.sort_values("range_reduction_pct", ascending=False)

    return {
        "drug_id": drug_id,
        "target_genes": target_genes,
        "directly_affected_reactions": reaction_ids,
        "fva_comparison": result_df,
    }


# =====================================================
# PART 2 -- subsystem seviyesinde ozet
# =====================================================

def summarize_by_subsystem(fva_comparison_df):
    """
    Reaksiyon-seviyesindeki etkiyi subsystem (pathway) seviyesine toplar:
    etki tek bir reaksiyonda mi kaliyor yoksa pathway'in genelinde mi
    yayiliyor, bunu gorebilmek icin.
    """
    summary = (
        fva_comparison_df
        .groupby("subsystem")
        .agg(
            n_reactions=("range_reduction_pct", "count"),
            mean_range_reduction_pct=("range_reduction_pct", "mean"),
            max_range_reduction_pct=("range_reduction_pct", "max"),
        )
        .sort_values("mean_range_reduction_pct", ascending=False)
    )
    return summary


# =====================================================
# PART 3 -- gorsel + rapor
# =====================================================

def plot_mechanism_summary(drug_id, fva_comparison_df, out_dir):
    """
    Her reaksiyon icin flux range azalma yuzdesini, subsystem'e gore
    renklendirilmis bar grafik olarak cizer.
    """
    df = fva_comparison_df.dropna(subset=["range_reduction_pct"]).copy()
    if df.empty:
        print(f"  {drug_id}: gorsellenecek veri yok (tum range_reduction_pct NaN)")
        return None

    subsystems = df["subsystem"].fillna("Bilinmiyor").unique()
    color_map = {s: plt.cm.tab20(i % 20) for i, s in enumerate(subsystems)}
    colors = df["subsystem"].fillna("Bilinmiyor").map(color_map)

    fig, ax = plt.subplots(figsize=(10, max(4, 0.35 * len(df))))
    ax.barh(df.index, df["range_reduction_pct"], color=colors)
    ax.set_xlabel("Flux Aralığı Azalma (%)")
    ax.set_title(f"{drug_id}: Doğrudan Etkilenen Reaksiyonlarda Flux Kısıtlanması")
    ax.invert_yaxis()

    handles = [
        plt.Rectangle((0, 0), 1, 1, color=color_map[s]) for s in subsystems
    ]
    ax.legend(handles, subsystems, title="Subsystem", loc="lower right", fontsize=8)

    fig.tight_layout()
    out_path = os.path.join(out_dir, f"mechanism_{drug_id}.png")
    fig.savefig(out_path, dpi=150)
    plt.close(fig)

    print(f"  Grafik kaydedildi: {out_path}")
    return out_path


def generate_mechanism_report(drug_id, result, subsystem_summary, out_dir):
    """
    Ilac icin markdown formatinda mekanizma raporu uretir. Literatur
    baglantisi bolumu TODO olarak bırakildi -- hedef gen/pathway netlestikten
    sonra ayrica web arastirmasiyla doldurulacak.
    """

    fva_df = result["fva_comparison"]
    top_reactions = fva_df.head(10)

    lines = []
    lines.append(f"# {drug_id} — Ağ Üzerinde Etki Mekanizması\n")

    lines.append("## Hedef Genler\n")
    lines.append(", ".join(result["target_genes"]) + "\n")

    lines.append(f"## Doğrudan Etkilenen Reaksiyonlar ({len(result['directly_affected_reactions'])})\n")
    lines.append(
        "Aşağıdaki tablo, ilaç öncesi (baseline) ve sonrası (post-drug) FVA "
        "flux aralıklarını ve aralığın ne kadar azaldığını gösteriyor "
        "(büyük azalma = flux'un daha sıkı kısıtlandığı reaksiyon):\n"
    )
    lines.append(top_reactions[[
        "reaction_name", "subsystem", "gpr",
        "range_baseline", "range_postdrug", "range_reduction_pct",
    ]].to_markdown())
    lines.append("")

    lines.append("## Subsystem (Pathway) Bazında Özet\n")
    lines.append(
        "Etkinin tek bir reaksiyonda mı kaldığı yoksa pathway'in genelinde mi "
        "yayıldığını gösterir:\n"
    )
    lines.append(subsystem_summary.to_markdown())
    lines.append("")

    lines.append("## Literatür Bağlantısı (TODO)\n")
    lines.append(
        "_Bu bölüm, yukarıdaki hedef gen(ler) ve en çok etkilenen subsystem "
        "netleştikten sonra, o enzim/pathway'in bu kanser tipindeki bilinen "
        "rolüyle (örn. Warburg etkisi, glutamin bağımlılığı, lipogenez vb.) "
        "ilişkilendirilerek doldurulacak._\n"
    )

    report_text = "\n".join(lines)
    out_path = os.path.join(out_dir, f"report_{drug_id}.md")
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(report_text)

    print(f"  Rapor kaydedildi: {out_path}")
    return out_path


# =====================================================
# MAIN
# =====================================================

if __name__ == "__main__":

    all_results = {}

    for drug_id in CASE_STUDY_DRUGS:
        result = analyze_drug_mechanism(drug_id)
        if result is None:
            continue

        all_results[drug_id] = result

        subsystem_summary = summarize_by_subsystem(result["fva_comparison"])
        print(f"\n  Subsystem ozeti ({drug_id}):")
        print(subsystem_summary)

        result["fva_comparison"].to_csv(
            os.path.join(OUTPUT_DIR, f"fva_comparison_{drug_id}.csv")
        )
        subsystem_summary.to_csv(
            os.path.join(OUTPUT_DIR, f"subsystem_summary_{drug_id}.csv")
        )

        plot_mechanism_summary(drug_id, result["fva_comparison"], OUTPUT_DIR)
        generate_mechanism_report(drug_id, result, subsystem_summary, OUTPUT_DIR)

    # ---- Ilaclar arasi karsilastirma: ortak vs ilaca-ozgu subsystem'ler ----
    if len(all_results) >= 2:
        print(f"\n{'='*80}\nİlaçlar arası karşılaştırma\n{'='*80}")

        subsystem_sets = {
            drug_id: set(res["fva_comparison"]["subsystem"].dropna().unique())
            for drug_id, res in all_results.items()
        }

        drug_ids = list(subsystem_sets.keys())
        for i in range(len(drug_ids)):
            for j in range(i + 1, len(drug_ids)):
                d1, d2 = drug_ids[i], drug_ids[j]
                shared = subsystem_sets[d1] & subsystem_sets[d2]
                only_d1 = subsystem_sets[d1] - subsystem_sets[d2]
                only_d2 = subsystem_sets[d2] - subsystem_sets[d1]

                print(f"\n{d1} vs {d2}")
                print(f"  Ortak subsystem'ler: {shared}")
                print(f"  Sadece {d1}'de: {only_d1}")
                print(f"  Sadece {d2}'de: {only_d2}")

        with open(os.path.join(OUTPUT_DIR, "cross_drug_comparison.json"), "w") as f:
            json.dump(
                {d: sorted(s) for d, s in subsystem_sets.items()},
                f, indent=2, ensure_ascii=False,
            )

    print(f"\nTAMAMLANDI -> {OUTPUT_DIR}")