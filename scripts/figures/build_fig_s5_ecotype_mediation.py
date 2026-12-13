import os
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as patches

mpl.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
mpl.rcParams["axes.unicode_minus"] = False
mpl.rcParams["xtick.labelsize"] = 10.0
mpl.rcParams["ytick.labelsize"] = 10.0
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42

RES_DIR = r"D:\活酵母试验\方案B_深度升级分析_20261207\results_highlevel"
OUT_SUP = r"D:\活酵母试验\iMetaOmics_投稿材料_20261207_方案B升级版\03_Supporting_Information"
OUT_SUITE = r"D:\活酵母试验\方案B_深度升级分析_20261207\Final_Figures_Upgraded"

def build_fig_s5():
    enr = pd.read_csv(os.path.join(RES_DIR, "prevotella_ecotype_enrichment.csv")).set_index("Feature")
    med = pd.read_csv(os.path.join(RES_DIR, "causal_mediation_results.csv")).set_index("Chain_ID")

    fig = plt.figure(figsize=(16.0, 6.8), facecolor="white")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.25], wspace=0.46)

    # =========================================================================
    # Panel A: 219-Prevotella Ecotype Functional Partitioning (Spearman rho & Ecotype I vs II)
    # =========================================================================
    ax_a = fig.add_subplot(gs[0, 0])
    feat_list = [
        ("BetaGlucan_to_Starch_ratio", "β-Glucan / Starch CAZy ratio"),
        ("BetaGlucan_GH", "β-Glucan GH copies"),
        ("KO_maeB", r"$\mathit{maeB}$ (malic enzyme)"),
        ("KO_pct", r"$\mathit{pct}$ (propionate CoA-trans.)"),
        ("KO_bsh", r"$\mathit{bsh}$ (bile salt hydrolase)"),
        ("Hemicellulose_GH", "Hemicellulose GH"),
        ("KO_but_buk", r"$\mathit{but}$/$\mathit{buk}$ (butyrate)"),
        ("CAZy_GH43", "GH43 (arabinofuranosidase)"),
        ("CAZy_GH2", "GH2 (β-galactosidase)"),
        ("Pectin_CAZy", "Pectin CAZy"),
        ("KO_mcmA", r"$\mathit{mcmA}$ (methylmalonyl-CoA mut.)"),
        ("CAZy_GH77", "GH77 (4-α-glucanotransferase)"),
        ("KO_epi", r"$\mathit{epi}$ (methylmalonyl-CoA epim.)"),
    ]
    feat_list = [(k, lbl) for k, lbl in feat_list if k in enr.index]
    # Order from top (+rho) to bottom (-rho)
    feat_list.sort(key=lambda x: enr.loc[x[0], "Spearman_rho_meanFC"])

    y_pos = np.arange(len(feat_list))
    rhos = [enr.loc[k, "Spearman_rho_meanFC"] for k, _ in feat_list]
    qs = [enr.loc[k, "Spearman_q_meanFC"] for k, _ in feat_list]
    ps = [enr.loc[k, "Spearman_p_meanFC"] for k, _ in feat_list]
    mwu_qs = [enr.loc[k, "MWU_q"] for k, _ in feat_list]

    cols = ["#3FA776" if r > 0 else ("#1D5668" if q < 0.05 else "#8AB8C4") for r, q in zip(rhos, qs)]
    ax_a.axvline(0, color="#4A5568", lw=1.0, ls="--", zorder=1)
    ax_a.barh(y_pos, rhos, height=0.65, color=cols, edgecolor="#2D3748", lw=0.6, zorder=3)

    for yi, (k, _), r, q, p, mq in zip(y_pos, feat_list, rhos, qs, ps, mwu_qs):
        star = "***" if q < 0.001 else ("**" if q < 0.01 else ("*" if q < 0.05 else ("†" if p < 0.05 else "")))
        mwu_tag = " [I≠II*]" if mq < 0.05 else ""
        if r >= 0:
            ax_a.text(r + 0.012, yi, f"{r:+.2f}{star}{mwu_tag}", ha="left", va="center", fontsize=8.6,
                      fontweight="bold" if (q < 0.05 or p < 0.05) else "normal", color="#1A202C")
        else:
            ax_a.text(r - 0.012, yi, f"{r:+.2f}{star}{mwu_tag}", ha="right", va="center", fontsize=8.6,
                      fontweight="bold" if (q < 0.05 or p < 0.05) else "normal", color="#1A202C")

    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels([lbl for _, lbl in feat_list], fontsize=9.2, fontweight="bold")
    ax_a.set_xlim(-0.58, 0.30)
    ax_a.set_ylim(-0.8, len(feat_list) - 0.3)
    ax_a.set_xlabel(r"Spearman $\rho$ with MAG mean $\mathrm{log_2}$FC (n = 219 $\mathit{Prevotella}$ MAGs)", fontsize=10.2, fontweight="bold")
    ax_a.set_title(r"A  $\mathit{Prevotella}$ ecotype functional partitioning (Ecotype I n=131 vs II n=36)", fontsize=11.6, fontweight="bold", loc="left", pad=10)
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.grid(axis="x", color="#EDF2F7", lw=0.7, zorder=0)
    ax_a.text(0.0, -0.18, "* q < 0.05, ** q < 0.01, *** q < 0.001 (BH-FDR); † nominal P < 0.05; [I≠II*]: Ecotype I vs II Mann–Whitney U BH-FDR q < 0.05",
              transform=ax_a.transAxes, ha="left", va="top", fontsize=8.0, color="#4A5568", style="italic")

    # =========================================================================
    # Panel B: Bootstrap Causal Mediation Analysis (5,000 resamples, n = 45)
    # =========================================================================
    ax_b = fig.add_subplot(gs[0, 1])
    med_list = [
        ("Chain1_EcoScore_PropBut_CPT1B", r"$\mathit{Prevotella}$ Ecotype → Prop/But → $\mathit{CPT1B}$"),
        ("Chain1_SC_ButPct_CPT1B", r"SC vs CON → Butyrate % → $\mathit{CPT1B}$"),
        ("Chain1_SC_PropBut_CPT1B", r"SC vs CON → Prop/But → $\mathit{CPT1B}$"),
        ("Chain1_SC_PropBut_PPAR", "SC vs CON → Prop/But → Hepatic PPAR"),
        ("Chain1_SC_PropBut_FADegrad", "SC vs CON → Prop/But → Hepatic FA Degrad."),
        ("Chain1_SC_PropBut_FASN", r"SC vs CON → Prop/But → $\mathit{FASN}$"),
        ("Chain1_SC_ButPct_FASN", r"SC vs CON → Butyrate % → $\mathit{FASN}$"),
        ("Chain2a_maeBpct_ButPct_SerumTBA", r"$\mathit{maeB}$/$\mathit{pct}$ → Butyrate % → Serum TBA"),
        ("Chain2b_SC_SerumTC_LiverChol", "SC vs CON → Serum TC → Hepatic Chol."),
        ("Chain2b_SC_SerumTBA_HMGCS2", r"SC vs CON → Serum TBA → $\mathit{HMGCS2}$"),
    ]
    med_list = [(k, lbl) for k, lbl in med_list if k in med.index][::-1]

    y_m = np.arange(len(med_list))
    ax_b.axvline(0, color="#4A5568", lw=1.0, ls="--", zorder=1)
    for yi, (cid, lbl) in enumerate(med_list):
        r = med.loc[cid]
        acme = r["ACME"]
        lo, hi = r["ACME_CI_lo"], r["ACME_CI_hi"]
        pv = r["ACME_boot_P"]
        pm = r["Prop_Mediated_pct"]
        sig = pv < 0.05
        col = ("#1E5A44" if acme > 0 else "#B8422B") if sig else "#8C96A0"
        ax_b.plot([lo, hi], [yi, yi], color=col, lw=2.4 if sig else 1.6, zorder=3)
        ax_b.scatter([acme], [yi], s=62 if sig else 44, color=col, edgecolor="white", lw=0.8, zorder=4)
        p_txt = f"P={pv:.3f}" if pv >= 0.001 else "P<0.001"
        pm_txt = f" ({pm:.0f}% med.)" if (0 < pm <= 100 and sig) else ""
        ax_b.text(0.60, yi, f"{acme:+.2f} [{lo:+.2f}, {hi:+.2f}]  {p_txt}{pm_txt}",
                  ha="left", va="center", fontsize=8.3,
                  fontweight="bold" if sig else "normal", color="#1A202C" if sig else "#4A5568")

    ax_b.set_yticks(y_m)
    ax_b.set_yticklabels([lbl for _, lbl in med_list], fontsize=9.1, fontweight="bold")
    ax_b.set_xlim(-0.72, 1.38)
    ax_b.set_xlabel("Standardized Indirect Effect (ACME ± 95% Bootstrap CI, 5,000 resamples)", fontsize=10.2, fontweight="bold")
    ax_b.set_title("B  Bootstrap causal mediation across the rumen–serum–liver cascade (n = 45)", fontsize=11.6, fontweight="bold", loc="left", pad=10)
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.grid(axis="x", color="#EDF2F7", lw=0.7, zorder=0)

    leg_b = [
        plt.Line2D([0], [0], color="#1E5A44", lw=2.4, marker="o", markersize=6.5, label="Positive ACME (P < 0.05)"),
        plt.Line2D([0], [0], color="#B8422B", lw=2.4, marker="o", markersize=6.5, label="Negative ACME (P < 0.05)"),
        plt.Line2D([0], [0], color="#8C96A0", lw=1.8, marker="o", markersize=5.5, label="Trend (0.05 ≤ P < 0.12)"),
    ]
    ax_b.legend(handles=leg_b, loc="upper left", frameon=True, facecolor="white", edgecolor="#E2E8F0", fontsize=8.3)

    for out_dir in (OUT_SUP, OUT_SUITE):
        plt.savefig(os.path.join(out_dir, "Figure_S5_Prevotella_Ecotype_and_Mediation.pdf"), bbox_inches="tight", dpi=300)
        plt.savefig(os.path.join(out_dir, "Figure_S5_Prevotella_Ecotype_and_Mediation.png"), bbox_inches="tight", dpi=300)
    plt.close(fig)
    print("Saved Figure_S5_Prevotella_Ecotype_and_Mediation!")

if __name__ == "__main__":
    build_fig_s5()
