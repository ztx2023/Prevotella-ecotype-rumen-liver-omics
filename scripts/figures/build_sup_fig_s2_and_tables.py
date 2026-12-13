"""Upgrade Figure S2 (tight Y-axes, unified master palette) and build updated Supporting_Information_S2_Tables.xlsx."""
import os
import shutil
import numpy as np
import pandas as pd
import openpyxl
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as patches

mpl.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
mpl.rcParams["axes.unicode_minus"] = False
mpl.rcParams["xtick.labelsize"] = 10.2
mpl.rcParams["ytick.labelsize"] = 10.2
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42

BASE_FUNC = r"D:\活酵母试验\数据分析\Function_level\data"
PLANB_DATA = r"D:\活酵母试验\方案B_深度升级分析_20261207\data"
OUT_PKG = r"D:\活酵母试验\iMetaOmics_投稿材料_20261207_方案B升级版"
SUP_DIR = os.path.join(OUT_PKG, "03_Supporting_Information")
os.makedirs(SUP_DIR, exist_ok=True)

GRP_ORDER = ["CON", "SC100", "SC300"]
GRP_COLS = {"CON": "#8C96A0", "SC100": "#3FA776", "SC300": "#1E5A44"}

def sig_stars(p):
    return "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else ""))

def build_fig_s2_upgraded():
    c_fab = pd.read_csv(os.path.join(BASE_FUNC, "func_lipid_biosynthesis_contrib.csv"))
    s_fab = pd.read_csv(os.path.join(BASE_FUNC, "func_lipid_biosynthesis_stats.csv")).set_index("Gene")
    c_hyd = pd.read_csv(os.path.join(BASE_FUNC, "func_lipid_biohydrogenation_contrib.csv"))
    s_hyd = pd.read_csv(os.path.join(BASE_FUNC, "func_lipid_biohydrogenation_stats.csv")).set_index("Gene")
    c_lip = pd.read_csv(os.path.join(BASE_FUNC, "func_lipid_lipolysis_contrib.csv"))
    s_lip = pd.read_csv(os.path.join(BASE_FUNC, "func_lipid_lipolysis_stats.csv")).set_index("Gene")

    top_genera = ["Prevotella", "Sodaliphilus", "Treponema_D", "RGIG7114", "Eubacterium_Q", "Cryptobacteroides", "Bulleidia"]
    g_pal = {
        "Prevotella": "#C85A2B",
        "Sodaliphilus": "#236B58",
        "Treponema_D": "#4D8EA0",
        "RGIG7114": "#6E9A84",
        "Eubacterium_Q": "#E09F3E",
        "Cryptobacteroides": "#D9C375",
        "Bulleidia": "#8C7AA9",
        "Others": "#D9DEE3",
    }

    def plot_panel(ax, df_c, df_s, features, title, ylabel="Gene-copy-weighted MAG TPM (millions)"):
        df_c = df_c.copy()
        df_c["Genus_clean"] = df_c["Genus"].astype(str).str.replace("g__", "", regex=False)
        df_c["Genus_plot"] = df_c["Genus_clean"].where(df_c["Genus_clean"].isin(top_genera), "Others")

        anim_tot = df_c.groupby(["Gene", "Group", "Sample"])["Value"].sum().reset_index()
        sem_df = anim_tot.groupby(["Gene", "Group"])["Value"].agg(["mean", lambda x: x.std(ddof=1)/np.sqrt(len(x))])
        sem_df.columns = ["mean", "sem"]
        g_mean = df_c.groupby(["Gene", "Group", "Sample", "Genus_plot"])["Value"].sum().reset_index()
        g_mean = g_mean.groupby(["Gene", "Group", "Genus_plot"])["Value"].mean().unstack(fill_value=0)

        stack_order = ["Others"] + top_genera[::-1]
        bar_w = 0.24
        offsets = {"CON": -0.26, "SC100": 0.0, "SC300": 0.26}
        max_y = 0.0

        for fi, feat in enumerate(features):
            if feat not in sem_df.index.get_level_values(0):
                continue
            feat_top = 0.0
            for g in GRP_ORDER:
                x = fi + offsets[g]
                bot = 0.0
                for gn in stack_order:
                    val = g_mean.loc[(feat, g), gn] / 1e6 if ((feat, g) in g_mean.index and gn in g_mean.columns) else 0.0
                    ax.bar(x, val, bottom=bot, width=bar_w, color=g_pal[gn], edgecolor=GRP_COLS[g], lw=0.65, zorder=2)
                    bot += val
                err = sem_df.loc[(feat, g), "sem"] / 1e6 if (feat, g) in sem_df.index else 0.0
                ax.errorbar(x, bot, yerr=err, fmt="none", ecolor="#2D3748", elinewidth=0.9, capsize=2.2, zorder=4)
                feat_top = max(feat_top, bot + err)
                ax.add_patch(patches.Rectangle((x - bar_w/2, -0.06), bar_w, 0.035, transform=ax.get_xaxis_transform(),
                                               facecolor=GRP_COLS[g], edgecolor="none", clip_on=False))
            if feat in df_s.index:
                r = df_s.loc[feat]
                q1 = r.get("MWU_p_adj_CON_vs_SC100", 1.0)
                q3 = r.get("MWU_p_adj_CON_vs_SC300", 1.0)
                q31 = r.get("MWU_p_adj_SC100_vs_SC300", 1.0)
                step_h = feat_top * 0.08 + 0.005
                cur_y = feat_top * 1.05
                if q1 < 0.05:
                    ax.plot([fi-0.26, fi-0.26, fi, fi], [cur_y, cur_y+step_h*0.35, cur_y+step_h*0.35, cur_y], color="#1A202C", lw=0.85)
                    ax.text(fi-0.13, cur_y+step_h*0.38, sig_stars(q1), ha="center", va="bottom", fontsize=9.8, fontweight="bold")
                    cur_y += step_h * 1.15
                if q3 < 0.05:
                    ax.plot([fi-0.26, fi-0.26, fi+0.26, fi+0.26], [cur_y, cur_y+step_h*0.35, cur_y+step_h*0.35, cur_y], color="#1A202C", lw=0.85)
                    ax.text(fi, cur_y+step_h*0.38, sig_stars(q3), ha="center", va="bottom", fontsize=9.8, fontweight="bold")
                    cur_y += step_h * 1.15
                if q31 < 0.05:
                    ax.plot([fi, fi, fi+0.26, fi+0.26], [cur_y, cur_y+step_h*0.35, cur_y+step_h*0.35, cur_y], color="#1A202C", lw=0.85)
                    ax.text(fi+0.13, cur_y+step_h*0.38, sig_stars(q31), ha="center", va="bottom", fontsize=9.8, fontweight="bold")
                    cur_y += step_h * 1.15
                max_y = max(max_y, cur_y)
            else:
                max_y = max(max_y, feat_top * 1.15)

        ax.set_ylim(0, max_y * 1.12)
        ax.set_xticks(range(len(features)))
        ax.set_xticklabels(features, fontsize=10.7, fontweight="bold", style="italic")
        ax.tick_params(axis="x", pad=12)
        ax.set_ylabel(ylabel, fontsize=10.7, fontweight="bold")
        ax.set_title(title, fontsize=12.8, fontweight="bold", loc="left", pad=8)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        ax.grid(axis="y", color="#EDF2F7", lw=0.7, zorder=0)

    fig = plt.figure(figsize=(14.5, 9.2), facecolor="white")
    gs = fig.add_gridspec(2, 2, height_ratios=[1.05, 0.95], width_ratios=[0.75, 1.25], wspace=0.25, hspace=0.42)

    ax_a = fig.add_subplot(gs[0, :])
    fab_feats = [f for f in ["fabD", "fabH", "fabB/F", "fabG", "fabZ", "fabI"] if f in c_fab["Gene"].unique()]
    plot_panel(ax_a, c_fab, s_fab, fab_feats, "A  Fatty-acid biosynthesis markers")

    ax_b = fig.add_subplot(gs[1, 0])
    hyd_feats = [f for f in ["ohyA"] if f in c_hyd["Gene"].unique()]
    plot_panel(ax_b, c_hyd, s_hyd, hyd_feats, "B  Oleate hydration")

    ax_c = fig.add_subplot(gs[1, 1])
    lip_feats = [f for f in ["lipA", "pldA"] if f in c_lip["Gene"].unique()]
    plot_panel(ax_c, c_lip, s_lip, lip_feats, "C  Lipolysis-associated markers", ylabel="")

    gen_handles = [patches.Patch(facecolor=g_pal[g], edgecolor="#4A5568", lw=0.5, label=g.replace("_", " ")) for g in top_genera + ["Others"]]
    grp_handles = [patches.Patch(facecolor=GRP_COLS[g], edgecolor="none", label=g) for g in GRP_ORDER]
    fig.legend(handles=gen_handles, title="Contributing Genus", loc="upper center", bbox_to_anchor=(0.38, 0.99),
               ncol=8, frameon=True, facecolor="#F7FAFC", edgecolor="#E2E8F0", fontsize=9.3, title_fontsize=9.8)
    fig.legend(handles=grp_handles, title="Treatment", loc="upper center", bbox_to_anchor=(0.86, 0.99),
               ncol=3, frameon=True, facecolor="#F7FAFC", edgecolor="#E2E8F0", fontsize=9.5, title_fontsize=9.8)

    plt.savefig(os.path.join(SUP_DIR, "Figure_S2.pdf"), bbox_inches="tight", dpi=300)
    plt.savefig(os.path.join(SUP_DIR, "Figure_S2.png"), bbox_inches="tight", dpi=300)
    plt.close(fig)
    print("Saved upgraded Figure_S2")

def build_updated_s2_tables():
    orig_xlsx = r"D:\活酵母试验\iMetaOmics_投稿材料_20261130\03_Supporting_Information\Supporting_Information_S2_Tables.xlsx"
    out_xlsx = os.path.join(SUP_DIR, "Supporting_Information_S2_Tables.xlsx")
    shutil.copy2(orig_xlsx, out_xlsx)

    # Append Plan B tables cleanly as new sheets (keeping all original S1-S9 sheets intact!)
    new_tables = [
        ("Table S10_Species_Diff", os.path.join(PLANB_DATA, "species_differential.csv")),
        ("Table S11_MAG_Ecotypes", os.path.join(PLANB_DATA, "mag_differential_annotated.csv")),
        ("Table S12_Pathway_KOs", os.path.join(PLANB_DATA, "pathway_ko_summary.csv")),
        ("Table S13_Serum_Fat", os.path.join(PLANB_DATA, "serum_fat_phenotype_summary.csv")),
        ("Table S14_Mantel_Tripartite", os.path.join(PLANB_DATA, "tripartite_correlations.csv")),
        ("Table S15_Mantel_Summary", os.path.join(PLANB_DATA, "mantel_test_results.csv")),
        ("Table S16_Species_Carriers", os.path.join(PLANB_DATA, "species_functional_carriers.csv")),
        ("Table S17_Species_Host_Corr", os.path.join(PLANB_DATA, "species_host_correlations.csv")),
    ]
    with pd.ExcelWriter(out_xlsx, engine="openpyxl", mode="a", if_sheet_exists="replace") as writer:
        for sheet_name, csv_path in new_tables:
            df = pd.read_csv(csv_path)
            df.to_excel(writer, sheet_name=sheet_name[:31], index=False)
    print("Built updated Supporting_Information_S2_Tables.xlsx with Tables S1–S17")

if __name__ == "__main__":
    build_fig_s2_upgraded()
    build_updated_s2_tables()
