import os
import shutil
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Ellipse
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from scipy.stats import kruskal, mannwhitneyu, gaussian_kde, spearmanr
from statsmodels.stats.multitest import multipletests

# Unified publication typography (zero missing-glyph warnings)
mpl.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
mpl.rcParams["axes.unicode_minus"] = False
mpl.rcParams["xtick.labelsize"] = 10.2
mpl.rcParams["ytick.labelsize"] = 10.2
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42

OUT_SUITE = r"D:\活酵母试验\方案B_深度升级分析_20261207\Final_Figures_Upgraded"
os.makedirs(OUT_SUITE, exist_ok=True)

GRP_ORDER = ["CON", "SC100", "SC300"]
GRP_COLS = {"CON": "#8C96A0", "SC100": "#3FA776", "SC300": "#1E5A44"}

np.random.seed(20261207)

# =============================================================================
# Helper: Sleek Raincloud (Half-Violin + Jitter + Mean ± SEM)
# =============================================================================
def draw_raincloud(ax, data_list, positions, colors, width=0.32, jitter=0.075, pt_size=20):
    for pos, vals, col in zip(positions, data_list, colors):
        vals = np.asarray(vals, dtype=float)
        vals = vals[~np.isnan(vals)]
        if len(vals) < 3:
            continue
        # Half-violin on left of pos
        try:
            kde = gaussian_kde(vals, bw_method=0.45)
            ys = np.linspace(vals.min() - 0.05*(vals.max()-vals.min()+1e-6),
                             vals.max() + 0.05*(vals.max()-vals.min()+1e-6), 120)
            dens = kde(ys)
            dens = dens / (dens.max() + 1e-12) * width
            ax.fill_betweenx(ys, pos - dens, pos - 0.02, facecolor=col, alpha=0.32, edgecolor=col, lw=0.9, zorder=2)
        except Exception:
            pass
        # Jittered points on right of pos
        xs = pos + 0.06 + np.random.uniform(0, jitter * 1.8, size=len(vals))
        ax.scatter(xs, vals, s=pt_size, color=col, alpha=0.85, edgecolor="white", lw=0.35, zorder=3)
        # Mean ± SEM bar at pos + 0.02
        m, sem = vals.mean(), vals.std(ddof=1) / np.sqrt(len(vals))
        ax.errorbar(pos + 0.02, m, yerr=sem, fmt="o", color="#1A202C", ecolor="#1A202C",
                    markersize=4.5, elinewidth=1.4, capsize=3.5, zorder=5)

def sig_stars(p):
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return ""

def add_bracket(ax, x1, x2, y, h, text, fontsize=10.4):
    ax.plot([x1, x1, x2, x2], [y, y + h, y + h, y], color="#2D3748", lw=0.95)
    ax.text((x1 + x2) / 2, y + h + 0.005 * (ax.get_ylim()[1] - ax.get_ylim()[0]),
            text, ha="center", va="bottom", fontsize=fontsize, fontweight="bold", color="#1A202C")

# =============================================================================
# FIGURE 1 (UPGRADED): Rumen pH, Fermentation Profiles & Apparent Fibre Digestibility
# =============================================================================
def build_fig1():
    pheno = pd.read_excel(r"D:\活酵母试验\活酵母常规数据.xlsx").set_index("SampleID")
    pheno["Prop_pct"] = pheno["Propionate (mmol/L)"] / pheno["Total VFA (mmol/L)"] * 100.0
    pheno["But_pct"] = pheno["Butyrate (mmol/L)"] / pheno["Total VFA (mmol/L)"] * 100.0
    pheno["pH_twm"] = (pheno["pH-0h"] + 2 * pheno["pH-3h"] + pheno["pH-6h"]) / 4.0

    fig, axes = plt.subplots(2, 3, figsize=(15.5, 9.2), facecolor="white")
    plt.subplots_adjust(wspace=0.28, hspace=0.35)

    # Panel A: 0-6h Postprandial pH trajectory
    ax = axes[0, 0]
    times = [0, 3, 6]
    tcols = ["pH-0h", "pH-3h", "pH-6h"]
    for g in GRP_ORDER:
        sub = pheno[pheno["Group"] == g][tcols]
        for _, row in sub.iterrows():
            ax.plot(times, row.values, color=GRP_COLS[g], alpha=0.16, lw=0.75, zorder=1)
        means = sub.mean().values
        sems = sub.std(ddof=1).values / np.sqrt(len(sub))
        ci95 = 2.145 * sems
        ax.fill_between(times, means - ci95, means + ci95, color=GRP_COLS[g], alpha=0.18, zorder=2)
        ax.plot(times, means, color=GRP_COLS[g], lw=2.4, marker="o", markersize=6.5, markeredgecolor="white", markeredgewidth=0.6, label=g, zorder=4)
    ax.set_xticks(times)
    ax.set_xlabel("Hours after morning feeding", fontsize=11.6, fontweight="bold")
    ax.set_ylabel("Rumen pH", fontsize=11.6, fontweight="bold")
    ax.set_title("A  Postprandial rumen pH trajectory", fontsize=12.8, fontweight="bold", loc="left")
    ax.text(0.04, 0.06, "GEE Treatment × Time P = 0.036", transform=ax.transAxes, fontsize=10.0, fontweight="bold", color="#2D3748")
    ax.legend(frameon=False, ncol=3, loc="upper right", fontsize=10.4)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color="#EDF2F7", lw=0.7)

    # Panel B: Feeding-window mean differences from CON (bootstrap 95% CI)
    ax = axes[0, 1]
    ax.axvline(0, color="#718096", ls="--", lw=1.0)
    def boot_diff(g_name, col, n_boot=4000):
        a = pheno[pheno["Group"] == g_name][col].values
        b = pheno[pheno["Group"] == "CON"][col].values
        diffs = [np.random.choice(a, len(a), replace=True).mean() - np.random.choice(b, len(b), replace=True).mean() for _ in range(n_boot)]
        return a.mean() - b.mean(), np.percentile(diffs, 2.5), np.percentile(diffs, 97.5)

    items = [
        ("6 h", "SC100", "pH-6h", 1.15, "q = 0.0028 **"),
        ("6 h", "SC300", "pH-6h", 0.85, "q = 0.255"),
        ("0–6 h mean", "SC100", "pH_twm", 0.15, "q = 0.031 *"),
        ("0–6 h mean", "SC300", "pH_twm", -0.15, "q = 0.262"),
    ]
    for _, g, col, y, qlbl in items:
        d, lo, hi = boot_diff(g, col)
        ax.plot([lo, hi], [y, y], color=GRP_COLS[g], lw=2.6, zorder=3)
        ax.scatter([d], [y], s=58, color=GRP_COLS[g], edgecolor="white", lw=0.8, zorder=4)
        ax.text(1.24, y, qlbl, ha="right", va="center", fontsize=9.8,
                fontweight="bold" if "*" in qlbl else "normal", color="#1A202C" if "*" in qlbl else "#4A5568")
    ax.set_yticks([0.0, 1.0])
    ax.set_yticklabels(["0–6 h mean", "6 h"], fontsize=11.2, fontweight="bold")
    ax.set_xlim(-0.18, 1.28)
    ax.set_ylim(-0.62, 1.62)
    ax.set_xlabel("Mean pH difference from CON (95% bootstrap CI)", fontsize=10.8, fontweight="bold")
    ax.set_title("B  Feeding-window pH contrasts", fontsize=12.8, fontweight="bold", loc="left")
    b_handles = [
        plt.Line2D([0], [0], color=GRP_COLS["SC100"], lw=2.4, marker="o", markersize=6, label="SC100 vs CON"),
        plt.Line2D([0], [0], color=GRP_COLS["SC300"], lw=2.4, marker="o", markersize=6, label="SC300 vs CON"),
    ]
    ax.legend(handles=b_handles, frameon=False, ncol=2, loc="upper right", fontsize=9.2, handlelength=1.6, columnspacing=1.0)
    ax.text(0.02, 0.04, "Bars: mean diff ± 95% bootstrap CI; q: BH-adjusted Wilcoxon vs CON",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=8.4, color="#4A5568", style="italic")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="x", color="#EDF2F7", lw=0.7)

    # Panel C: Terminal rumen pH (Raincloud)
    ax = axes[0, 2]
    vals_c = [pheno[pheno["Group"] == g]["post-slaughter rumen pH"].values for g in GRP_ORDER]
    draw_raincloud(ax, vals_c, [0, 1, 2], [GRP_COLS[g] for g in GRP_ORDER])
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(GRP_ORDER, fontsize=11.0, fontweight="bold")
    ax.set_ylabel("Rumen pH at slaughter", fontsize=11.6, fontweight="bold")
    ax.set_title("C  Terminal rumen pH", fontsize=12.8, fontweight="bold", loc="left")
    ax.text(0.04, 0.95, "Kruskal–Wallis P = 0.042\n(Pairwise q > 0.05)", transform=ax.transAxes, ha="left", va="top", fontsize=9.8, color="#4A5568")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color="#EDF2F7", lw=0.7)

    # Panel D: Terminal VFA molar fractions (Butyrate & Propionate Raincloud)
    ax = axes[1, 0]
    b_vals = [pheno[pheno["Group"] == g]["But_pct"].values for g in GRP_ORDER]
    p_vals = [pheno[pheno["Group"] == g]["Prop_pct"].values for g in GRP_ORDER]
    draw_raincloud(ax, b_vals, [0.0, 0.55, 1.1], [GRP_COLS[g] for g in GRP_ORDER], width=0.18, jitter=0.04, pt_size=16)
    draw_raincloud(ax, p_vals, [2.1, 2.65, 3.2], [GRP_COLS[g] for g in GRP_ORDER], width=0.18, jitter=0.04, pt_size=16)
    ax.set_ylim(0, 56)
    add_bracket(ax, 0.0, 0.55, 30.5, 1.3, "***")
    add_bracket(ax, 0.0, 1.1, 35.0, 1.3, "**")
    add_bracket(ax, 2.1, 2.65, 45.5, 1.3, "***")
    add_bracket(ax, 2.1, 3.2, 50.0, 1.3, "**")
    ax.set_xticks([0.55, 2.65]); ax.set_xticklabels(["Butyrate", "Propionate"], fontsize=11.6, fontweight="bold")
    ax.set_ylabel("Molar fraction (%)", fontsize=11.6, fontweight="bold")
    ax.set_title("D  Terminal VFA molar fractions", fontsize=12.8, fontweight="bold", loc="left")
    d_handles = [patches.Patch(facecolor=GRP_COLS[g], edgecolor="#2D3748", lw=0.5, label=g) for g in GRP_ORDER]
    ax.legend(handles=d_handles, frameon=False, ncol=3, loc="upper left", fontsize=9.8, handlelength=1.2, columnspacing=0.9)
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color="#EDF2F7", lw=0.7)

    # Panel E: Group-adjusted rank-residual pH vs Total VFA
    ax = axes[1, 1]
    g_dum = pd.get_dummies(pheno["Group"], drop_first=True, dtype=float)
    X = np.column_stack([np.ones(len(pheno)), g_dum.values])
    P = X @ np.linalg.pinv(X)
    r_ph = pheno["post-slaughter rumen pH"].rank().values
    r_vfa = pheno["Total VFA (mmol/L)"].rank().values
    e_ph = r_ph - P @ r_ph
    e_vfa = r_vfa - P @ r_vfa
    for g in GRP_ORDER:
        m = (pheno["Group"] == g).values
        ax.scatter(e_ph[m], e_vfa[m], s=32, color=GRP_COLS[g], alpha=0.88, edgecolor="white", lw=0.4, label=g, zorder=3)
    sl, ic = np.polyfit(e_ph, e_vfa, 1)
    xs = np.linspace(e_ph.min(), e_ph.max(), 100)
    ax.plot(xs, sl * xs + ic, color="#2D3748", lw=1.6, zorder=4)
    ax.set_xlabel("Terminal pH (group-adjusted rank residual)", fontsize=11.0, fontweight="bold")
    ax.set_ylabel("Total VFA (group-adjusted rank residual)", fontsize=11.0, fontweight="bold")
    ax.set_title("E  Matched pH and total VFA association", fontsize=12.8, fontweight="bold", loc="left")
    ax.text(0.96, 0.94, "Group-adjusted ρ = −0.774\nPermutation P = 0.0001", transform=ax.transAxes,
            ha="right", va="top", fontsize=10.0, fontweight="bold", color="#1A202C",
            bbox=dict(boxstyle="round,pad=0.28", fc="#F7FAFC", ec="#CBD5E0", lw=0.8))
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(color="#EDF2F7", lw=0.7)

    # Panel F: Apparent ADF Digestibility (Raincloud, verified BH q-values: SC100vC q=0.0024**, SC300vC q=0.024*, SC100v300 ns!)
    ax = axes[1, 2]
    adf_vals = [pheno[pheno["Group"] == g]["ADF digestibility, %"].values for g in GRP_ORDER]
    draw_raincloud(ax, adf_vals, [0, 1, 2], [GRP_COLS[g] for g in GRP_ORDER])
    ax.set_ylim(10, 50)
    add_bracket(ax, 0, 1, 40.0, 1.2, "** (q = 0.0024)")
    add_bracket(ax, 0, 2, 44.5, 1.2, "* (q = 0.024)")
    ax.set_xticks([0, 1, 2]); ax.set_xticklabels(GRP_ORDER, fontsize=11.0, fontweight="bold")
    ax.set_ylabel("Apparent ADF digestibility (%)", fontsize=11.6, fontweight="bold")
    ax.set_title("F  Apparent fibre digestibility", fontsize=12.8, fontweight="bold", loc="left")
    ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color="#EDF2F7", lw=0.7)

    plt.savefig(os.path.join(OUT_SUITE, "Figure_1_Upgraded.pdf"), bbox_inches="tight", dpi=300)
    plt.savefig(os.path.join(OUT_SUITE, "Figure_1_Upgraded.png"), bbox_inches="tight", dpi=300)
    plt.close(fig)
    print("Saved Figure_1_Upgraded")

# =============================================================================
# FIGURE 2 (UPGRADED): Diversity Rainclouds, PCoA + Marginal Densities, Harmonious Composition
# =============================================================================
def build_fig2():
    alpha = pd.read_csv(r"D:\活酵母试验\数据分析\Genus_level\data\alpha_diversity.csv")
    pcoa = pd.read_csv(r"D:\活酵母试验\数据分析\Genus_level\data\pcoa_braycurtis.csv")
    bc = pd.read_csv(r"D:\活酵母试验\数据分析\Genus_level\data\bray_curtis.csv", index_col=0)
    phy = pd.read_csv(r"D:\活酵母试验\数据分析\Phylum_level\data\phylum_composition_groupmean.csv")
    gen = pd.read_csv(r"D:\活酵母试验\数据分析\Genus_level\data\genus_composition_groupmean.csv")
    gen_sig = pd.read_csv(r"D:\活酵母试验\数据分析\Genus_level\data\genus_composition_significance.csv").set_index("Taxon")

    # Compute PCoA-space distance to group spatial median (PERMDISP visual proxy matching betadisper)
    disp_vals = []
    for _, row in pcoa.iterrows():
        g = row["Group"]
        sub = pcoa[pcoa["Group"] == g]
        med = sub[["PCoA1", "PCoA2"]].median().values
        d = np.linalg.norm(row[["PCoA1", "PCoA2"]].values - med)
        disp_vals.append(d)
    pcoa["Dispersion"] = disp_vals

    fig = plt.figure(figsize=(15.8, 12.2), facecolor="white")
    # Balanced vertical split: top 50% (A & B), bottom 38% (C & D) so 16-item Genus legend aligns strictly with 0-100% Y-axis!
    gs_tl = fig.add_gridspec(2, 2, left=0.06, right=0.47, top=0.92, bottom=0.49, wspace=0.34, hspace=0.48)
    gs_tr = fig.add_gridspec(2, 2, left=0.54, right=0.97, top=0.94, bottom=0.49, width_ratios=[4.5, 1.0], height_ratios=[0.95, 4.5], wspace=0.05, hspace=0.05)
    gs_bot = fig.add_gridspec(1, 2, left=0.06, right=0.88, top=0.40, bottom=0.05, wspace=0.48)

    alpha_panels = [
        ("Shannon", "Shannon diversity\n(KW P = 0.095)", None),
        ("Simpson", "Simpson diversity\n(KW P = 0.133)", None),
        ("Observed", "Observed richness\n(KW P = 0.042)", (0, 2, "*")),
        ("Dispersion", "Community dispersion\n(PERMDISP P = 0.0022)", "disp"),
    ]
    for idx, (col, title, brk) in enumerate(alpha_panels):
        ax = fig.add_subplot(gs_tl[idx // 2, idx % 2])
        src = pcoa if col == "Dispersion" else alpha
        dlist = [src[src["Group"] == g][col].values for g in GRP_ORDER]
        draw_raincloud(ax, dlist, [0, 1, 2], [GRP_COLS[g] for g in GRP_ORDER], width=0.28, jitter=0.07, pt_size=15)
        ymax = max(v.max() for v in dlist); ymin = min(v.min() for v in dlist); yr = ymax - ymin + 1e-6
        if brk == "disp":
            ax.set_ylim(ymin - 0.08*yr, ymax + 0.36*yr)
            add_bracket(ax, 0, 1, ymax + 0.06*yr, 0.03*yr, "*")
            add_bracket(ax, 0, 2, ymax + 0.19*yr, 0.03*yr, "**")
        elif isinstance(brk, tuple):
            ax.set_ylim(ymin - 0.08*yr, ymax + 0.28*yr)
            add_bracket(ax, brk[0], brk[1], ymax + 0.07*yr, 0.03*yr, brk[2])
        else:
            ax.set_ylim(ymin - 0.08*yr, ymax + 0.16*yr)
        ax.set_xticks([0, 1, 2]); ax.set_xticklabels(GRP_ORDER, fontsize=9.8, fontweight="bold")
        ax.set_title(title, fontsize=10.2, fontweight="bold", pad=6)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        ax.grid(axis="y", color="#EDF2F7", lw=0.6)
        if idx == 0:
            ax.text(-0.26, 1.32, "A  Alpha diversity and multivariate dispersion", transform=ax.transAxes, fontsize=13.2, fontweight="bold")

    # Panel B: PCoA + Marginal Densities
    ax_pcoa = fig.add_subplot(gs_tr[1, 0])
    ax_top = fig.add_subplot(gs_tr[0, 0], sharex=ax_pcoa)
    ax_rgt = fig.add_subplot(gs_tr[1, 1], sharey=ax_pcoa)
    markers = {"CON": "s", "SC100": "^", "SC300": "o"}

    for g in GRP_ORDER:
        sub = pcoa[pcoa["Group"] == g]
        x, y = sub["PCoA1"].values, sub["PCoA2"].values
        ax_pcoa.scatter(x, y, s=52, color=GRP_COLS[g], marker=markers[g], alpha=0.88, edgecolor="white", lw=0.5, label=g, zorder=4)
        # 80% confidence ellipse
        cov = np.cov(x, y)
        vals, vecs = np.linalg.eigh(cov)
        order = vals.argsort()[::-1]
        vals, vecs = vals[order], vecs[:, order]
        theta = np.degrees(np.arctan2(*vecs[:, 0][::-1]))
        w, h = 2 * 1.8 * np.sqrt(np.maximum(vals, 1e-6))
        ell = Ellipse((x.mean(), y.mean()), width=w, height=h, angle=theta,
                      facecolor=GRP_COLS[g], alpha=0.14, edgecolor=GRP_COLS[g], lw=1.2, ls="--", zorder=2)
        ax_pcoa.add_patch(ell)
        # Centroid diamond
        ax_pcoa.scatter([x.mean()], [y.mean()], s=95, color=GRP_COLS[g], marker="D", edgecolor="#1A202C", lw=1.0, zorder=5)
        # Marginals
        xs = np.linspace(pcoa["PCoA1"].min()-0.15, pcoa["PCoA1"].max()+0.15, 150)
        ys = np.linspace(pcoa["PCoA2"].min()-0.12, pcoa["PCoA2"].max()+0.12, 150)
        dx = gaussian_kde(x, bw_method=0.5)(xs)
        dy = gaussian_kde(y, bw_method=0.5)(ys)
        ax_top.fill_between(xs, 0, dx, color=GRP_COLS[g], alpha=0.35, lw=1.1, edgecolor=GRP_COLS[g])
        ax_rgt.fill_betweenx(ys, 0, dy, color=GRP_COLS[g], alpha=0.35, lw=1.1, edgecolor=GRP_COLS[g])

    ax_pcoa.axhline(0, color="#CBD5E0", ls=":", lw=0.8); ax_pcoa.axvline(0, color="#CBD5E0", ls=":", lw=0.8)
    ax_pcoa.set_xlabel("PCoA 1 (39.8%)", fontsize=11.6, fontweight="bold")
    ax_pcoa.set_ylabel("PCoA 2 (13.3%)", fontsize=11.6, fontweight="bold")
    ax_pcoa.text(0.97, 0.96, "PERMANOVA R² = 0.172, P = 0.0003\nPERMDISP F = 6.62, P = 0.0022",
                 transform=ax_pcoa.transAxes, ha="right", va="top", fontsize=9.8, fontweight="bold",
                 bbox=dict(boxstyle="round,pad=0.28", fc="white", ec="#CBD5E0", alpha=0.92))
    ax_pcoa.legend(frameon=True, facecolor="white", edgecolor="#E2E8F0", loc="lower left", fontsize=10.4)
    ax_pcoa.spines["top"].set_visible(False); ax_pcoa.spines["right"].set_visible(False)
    ax_top.axis("off"); ax_rgt.axis("off")
    ax_top.set_title("B  Bray–Curtis PCoA of genus-level community structure", fontsize=13.4, fontweight="bold", loc="left", pad=6)

    # Harmonious muted palette for composition charts (instead of harsh rainbow)
    phy_pal = ["#319795", "#4299E1", "#68D391", "#5A67D8", "#ED8936", "#9F7AEA", "#F6AD55", "#E53E3E", "#805AD5", "#A0AEC0", "#E2E8F0"]
    gen_pal = ["#DD6B20", "#3182CE", "#319795", "#48BB78", "#ECC94B", "#9F7AEA", "#ED64A6", "#667EEA", "#38B2AC", "#F56565",
               "#A0AEC0", "#68D391", "#F6AD55", "#B794F4", "#63B3ED", "#E2E8F0"]

    # Panel C: Phylum-level composition (normalized strictly to 100.0%)
    ax_c = fig.add_subplot(gs_bot[0, 0])
    pcol = phy.columns[0]
    phy_vals = phy[["CON", "SC100", "SC300"]].astype(float).copy()
    phy_vals = phy_vals.div(phy_vals.sum(axis=0), axis=1) * 100.0
    bottom = np.zeros(3)
    for idx, (_, row) in enumerate(phy.iterrows()):
        vals = phy_vals.iloc[idx].values
        lbl = str(row[pcol]).replace("p__", "")
        ax_c.bar([0, 1, 2], vals, bottom=bottom, width=0.56, color=phy_pal[idx % len(phy_pal)], edgecolor="white", lw=0.4, label=lbl)
        bottom += vals
    ax_c.set_xticks([0, 1, 2]); ax_c.set_xticklabels(GRP_ORDER, fontsize=11.2, fontweight="bold")
    ax_c.set_ylabel("Relative abundance (%)", fontsize=11.6, fontweight="bold")
    ax_c.set_ylim(0, 102)
    ax_c.set_title("C  Phylum-level composition (Top 10 + Others)", fontsize=12.8, fontweight="bold", loc="left", pad=8)
    handles, labels = ax_c.get_legend_handles_labels()
    ax_c.legend(handles[::-1], labels[::-1], bbox_to_anchor=(1.02, 1.0), loc="upper left", frameon=False, fontsize=9.4, labelspacing=0.45, handlelength=1.2)
    ax_c.spines["top"].set_visible(False); ax_c.spines["right"].set_visible(False)

    # Panel D: Genus-level composition (strictly 100.0% + true genera italicized)
    ax_d = fig.add_subplot(gs_bot[0, 1])
    gcol = gen.columns[0]
    gen_vals = gen[["CON", "SC100", "SC300"]].astype(float).copy()
    gen_vals = gen_vals.div(gen_vals.sum(axis=0), axis=1) * 100.0
    true_genera_fig2 = {
        "Prevotella", "Sodaliphilus", "Cryptobacteroides", "Treponema_D",
        "Eubacterium_Q", "Bulleidia", "Methanobrevibacter_A", "Saccharofermentans", "Bilifractor"
    }
    bottom = np.zeros(3)
    for idx, (_, row) in enumerate(gen.iterrows()):
        vals = gen_vals.iloc[idx].values
        raw_name = str(row[gcol])
        clean = raw_name.replace("g__", "")
        star = ""
        if raw_name in gen_sig.index:
            s = str(gen_sig.loc[raw_name, "significance"])
            star = f" {s}" if s not in ("ns", "nan", "") else ""
        elif clean in gen_sig.index:
            s = str(gen_sig.loc[clean, "significance"])
            star = f" {s}" if s not in ("ns", "nan", "") else ""
        if clean in true_genera_fig2:
            disp_name = r"$\mathit{" + clean.replace("_", r"\_") + r"}$" + star
        else:
            disp_name = f"{clean}{star}"
        ax_d.bar([0, 1, 2], vals, bottom=bottom, width=0.56, color=gen_pal[idx % len(gen_pal)], edgecolor="white", lw=0.4, label=disp_name)
        bottom += vals
    ax_d.set_xticks([0, 1, 2]); ax_d.set_xticklabels(GRP_ORDER, fontsize=11.2, fontweight="bold")
    ax_d.set_ylabel("Relative abundance (%)", fontsize=11.6, fontweight="bold")
    ax_d.set_ylim(0, 102)
    ax_d.set_title("D  Genus-level composition (Top 15 + Others)", fontsize=12.8, fontweight="bold", loc="left", pad=8)
    handles, labels = ax_d.get_legend_handles_labels()
    ax_d.legend(handles[::-1], labels[::-1], bbox_to_anchor=(1.02, 1.0), loc="upper left", frameon=False, fontsize=8.8, labelspacing=0.24, handlelength=1.15)
    ax_d.spines["top"].set_visible(False); ax_d.spines["right"].set_visible(False)

    plt.savefig(os.path.join(OUT_SUITE, "Figure_2_Upgraded.pdf"), bbox_inches="tight", dpi=300)
    plt.savefig(os.path.join(OUT_SUITE, "Figure_2_Upgraded.png"), bbox_inches="tight", dpi=300)
    plt.close(fig)
    print("Saved Figure_2_Upgraded")

# =============================================================================
# FIGURE 4 (UPGRADED): Merged Tight-Scale CAZy + Substrate + Cell-Wall + Dicarboxylate
# =============================================================================
def build_fig4():
    base = r"D:\活酵母试验\数据分析\Function_level\data"
    c6 = pd.read_csv(os.path.join(base, "func_cazy_sixclass_contrib.csv"))
    s6 = pd.read_csv(os.path.join(base, "func_cazy_sixclass_stats.csv")).set_index("Gene")
    csub = pd.read_csv(os.path.join(base, "func_cazy_ghsubstrate_contrib.csv"))
    ssub = pd.read_csv(os.path.join(base, "func_cazy_ghsubstrate_stats.csv")).set_index("Gene")
    ccw = pd.read_csv(os.path.join(base, "func_yeast_cellwall_contrib.csv"))
    scw = pd.read_csv(os.path.join(base, "func_yeast_cellwall_stats.csv")).set_index("Gene")
    cdic = pd.read_csv(os.path.join(base, "func_yeast_dicarboxylate_contrib.csv"))
    sdic = pd.read_csv(os.path.join(base, "func_yeast_dicarboxylate_stats.csv")).set_index("Gene")

    # Unified genus palette (top 6 recurring + Others)
    top_genera = ["Prevotella", "Sodaliphilus", "Cryptobacteroides", "Treponema_D", "CAG-269", "UBA4372"]
    g_pal = {
        "Prevotella": "#E66101",
        "Sodaliphilus": "#009E73",
        "Cryptobacteroides": "#E6AB02",
        "Treponema_D": "#56B4E9",
        "CAG-269": "#2D4F4E",
        "UBA4372": "#FDB863",
        "Others": "#D9DEE3",
    }

    def plot_contrib_panel(ax, df_c, df_s, features, feat_labels, title, y_scale=1e6,
                           ylabel="Gene-copy-weighted MAG TPM (millions)", xtick_fontsize=10.2, italic_xticks=False):
        df_c = df_c.copy()
        df_c["Genus_clean"] = df_c["Genus"].astype(str).str.replace("g__", "", regex=False)
        df_c["Genus_plot"] = df_c["Genus_clean"].where(df_c["Genus_clean"].isin(top_genera), "Others")

        # Animal-level totals for SEM
        anim_tot = df_c.groupby(["Gene", "Group", "Sample"])["Value"].sum().reset_index()
        sem_df = anim_tot.groupby(["Gene", "Group"])["Value"].agg(["mean", lambda x: x.std(ddof=1)/np.sqrt(len(x))])
        sem_df.columns = ["mean", "sem"]

        # Genus mean per Gene x Group
        g_mean = df_c.groupby(["Gene", "Group", "Sample", "Genus_plot"])["Value"].sum().reset_index()
        g_mean = g_mean.groupby(["Gene", "Group", "Genus_plot"])["Value"].mean().unstack(fill_value=0)

        stack_order = ["Others"] + top_genera[::-1]
        bar_w = 0.24
        offsets = {"CON": -0.26, "SC100": 0.0, "SC300": 0.26}

        # Pass 1: draw bars & errorbars, record each feature's bar top and panel-wide max bar top
        feat_tops = {}
        panel_bar_max = 0.0
        for fi, feat in enumerate(features):
            if feat not in sem_df.index.get_level_values(0):
                continue
            feat_top = 0.0
            for g in GRP_ORDER:
                x = fi + offsets[g]
                bot = 0.0
                for gen_name in stack_order:
                    val = g_mean.loc[(feat, g), gen_name] / y_scale if ((feat, g) in g_mean.index and gen_name in g_mean.columns) else 0.0
                    ax.bar(x, val, bottom=bot, width=bar_w, color=g_pal[gen_name], edgecolor=GRP_COLS[g], lw=0.65, zorder=2)
                    bot += val
                err = sem_df.loc[(feat, g), "sem"] / y_scale if (feat, g) in sem_df.index else 0.0
                ax.errorbar(x, bot, yerr=err, fmt="none", ecolor="#2D3748", elinewidth=0.9, capsize=2.2, zorder=4)
                feat_top = max(feat_top, bot + err)
                # Bottom treatment indicator strip
                ax.add_patch(patches.Rectangle((x - bar_w/2, -0.055), bar_w, 0.032, transform=ax.get_xaxis_transform(),
                                               facecolor=GRP_COLS[g], edgecolor="none", clip_on=False))
            feat_tops[fi] = feat_top
            panel_bar_max = max(panel_bar_max, feat_top)

        # Pass 2: draw significance brackets with uniform panel-scaled vertical spacing (zero collision on short bars!)
        max_y = panel_bar_max * 1.10
        brk_h = panel_bar_max * 0.022
        step_y = panel_bar_max * 0.115
        base_pad = panel_bar_max * 0.045
        for fi, feat in enumerate(features):
            if fi not in feat_tops or feat not in df_s.index:
                continue
            r = df_s.loc[feat]
            q1 = r.get("MWU_p_adj_CON_vs_SC100", 1.0)
            q3 = r.get("MWU_p_adj_CON_vs_SC300", 1.0)
            cur_y = feat_tops[fi] + base_pad
            if q1 < 0.05:
                ax.plot([fi - 0.26, fi - 0.26, fi, fi], [cur_y, cur_y + brk_h, cur_y + brk_h, cur_y], color="#1A202C", lw=0.9)
                ax.text(fi - 0.13, cur_y + brk_h + panel_bar_max * 0.008, sig_stars(q1),
                        ha="center", va="bottom", fontsize=9.6, fontweight="bold", color="#1A202C")
                cur_y += step_y
            if q3 < 0.05:
                ax.plot([fi - 0.26, fi - 0.26, fi + 0.26, fi + 0.26], [cur_y, cur_y + brk_h, cur_y + brk_h, cur_y], color="#1A202C", lw=0.9)
                ax.text(fi, cur_y + brk_h + panel_bar_max * 0.008, sig_stars(q3),
                        ha="center", va="bottom", fontsize=9.6, fontweight="bold", color="#1A202C")
                cur_y += step_y
            max_y = max(max_y, cur_y)

        ax.set_ylim(0, max_y * 1.08)
        ax.set_xticks(range(len(features)))
        ax.set_xticklabels(feat_labels, fontsize=xtick_fontsize, fontweight="bold",
                           style="italic" if italic_xticks else "normal")
        ax.tick_params(axis="x", pad=12)
        ax.set_ylabel(ylabel, fontsize=10.7, fontweight="bold")
        ax.set_title(title, fontsize=12.8, fontweight="bold", loc="left", pad=8)
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        ax.grid(axis="y", color="#EDF2F7", lw=0.7, zorder=0)

    fig = plt.figure(figsize=(16.0, 10.4), facecolor="white")
    gs = fig.add_gridspec(2, 2, width_ratios=[0.95, 1.48], height_ratios=[1.05, 0.95], wspace=0.22, hspace=0.42)

    # Panel A: Major CAZy classes (GH, GT, PL, CE, CBM)
    ax_a = fig.add_subplot(gs[0, 0])
    plot_contrib_panel(ax_a, c6, s6, ["GH", "GT", "PL", "CE", "CBM"], ["GH", "GT", "PL", "CE", "CBM"], "A  Major CAZy classes")

    # Panel B: Substrate-associated CAZy groups (clean wrapped x-labels, zero collision)
    ax_b = fig.add_subplot(gs[0, 1])
    sub_feats = [f for f in ssub.index if f in csub["Gene"].unique()]
    pref_sub = ["Cellulose", "Hemicellulose", "Pectin", "Starch_glycogen", "Fructan", "Peptidoglycan", "Oligosaccharides"]
    sub_ord = [f for f in pref_sub if f in sub_feats] + [f for f in sub_feats if f not in pref_sub]
    sub_label_map = {
        "Cellulose": "Cellulose",
        "Hemicellulose": "Hemi-\ncellulose",
        "Pectin": "Pectin",
        "Starch_glycogen": "Starch /\nGlycogen",
        "Starch/Glycogen": "Starch /\nGlycogen",
        "Fructan": "Fructan",
        "Peptidoglycan": "Peptido-\nglycan",
        "Oligosaccharides": "Oligo-\nsaccharides",
        "Oligosaccharide": "Oligo-\nsaccharide",
    }
    sub_lbls = [sub_label_map.get(f, f.replace("_", "/\n").replace("/", "/\n")) for f in sub_ord]
    plot_contrib_panel(ax_b, csub, ssub, sub_ord, sub_lbls, "B  Substrate-associated CAZy groups", ylabel="", xtick_fontsize=9.2)

    # Panel C: Cell-wall substrates (Mannan, Beta-glucan, Chitin)
    ax_c = fig.add_subplot(gs[1, 0])
    cw_ord = [f for f in ["Mannan", "Beta_glucan", "beta_glucan", "β-glucan", "Chitin"] if f in ccw["Gene"].unique()]
    if not cw_ord:
        cw_ord = list(ccw["Gene"].unique())[:3]
    cw_lbls = [f.replace("Beta_glucan", "β-glucan").replace("beta_glucan", "β-glucan") for f in cw_ord]
    plot_contrib_panel(ax_c, ccw, scw, cw_ord, cw_lbls, "C  Cell-wall-associated functions")

    # Panel D: Dicarboxylate-associated functions (italicized gene symbols: dcuB, mdh, maeB, fumC)
    ax_d = fig.add_subplot(gs[1, 1])
    dic_ord = [f for f in ["dcuB", "mdh", "maeB", "fumC"] if f in cdic["Gene"].unique()]
    if not dic_ord:
        dic_ord = list(cdic["Gene"].unique())[:4]
    plot_contrib_panel(ax_d, cdic, sdic, dic_ord, dic_ord, "D  Dicarboxylate-associated functions", ylabel="", italic_xticks=True)

    # Single unified top legend (true genera italicized, uncultured placeholders upright)
    italic_fig4_genera = {"Prevotella", "Sodaliphilus", "Cryptobacteroides", "Treponema_D"}
    gen_handles = []
    for g in top_genera + ["Others"]:
        lbl = (r"$\mathit{" + g.replace("_", r"\_") + r"}$") if g in italic_fig4_genera else g
        gen_handles.append(patches.Patch(facecolor=g_pal[g], edgecolor="#4A5568", lw=0.5, label=lbl))
    grp_handles = [patches.Patch(facecolor=GRP_COLS[g], edgecolor="none", label=g) for g in GRP_ORDER]
    fig.legend(handles=gen_handles, title="Contributing Genus", loc="upper center", bbox_to_anchor=(0.37, 0.995),
               ncol=7, frameon=True, facecolor="#F7FAFC", edgecolor="#E2E8F0", fontsize=9.6, title_fontsize=10.0)
    fig.legend(handles=grp_handles, title="Treatment (bar order & bottom block)", loc="upper center", bbox_to_anchor=(0.84, 0.995),
               ncol=3, frameon=True, facecolor="#F7FAFC", edgecolor="#E2E8F0", fontsize=9.6, title_fontsize=10.0)

    plt.savefig(os.path.join(OUT_SUITE, "Figure_4_Upgraded.pdf"), bbox_inches="tight", dpi=300)
    plt.savefig(os.path.join(OUT_SUITE, "Figure_4_Upgraded.png"), bbox_inches="tight", dpi=300)
    plt.close(fig)
    print("Saved Figure_4_Upgraded")

# =============================================================================
# FIGURE 6 (UPGRADED): Hepatic Lipid-Metabolic Pathway GSEA + 33-Gene Heatmap + 6 Rainclouds
# =============================================================================
def build_fig6():
    gsea = pd.read_csv(r"D:\活酵母试验\转录组分析\data\gsea_kegg.csv")
    mk_targeted_path = r"D:\活酵母试验\方案B_深度升级分析_20261207\results_highlevel\hepatic_33genes_targeted_fdr.csv"
    mk = pd.read_csv(mk_targeted_path) if os.path.exists(mk_targeted_path) else pd.read_csv(r"D:\活酵母试验\转录组分析\data\lipid_marker_genes.csv")
    norm_c = pd.read_csv(r"D:\活酵母试验\转录组分析\input\normalized_counts.csv", index_col=0)
    pheno = pd.read_excel(r"D:\活酵母试验\活酵母常规数据.xlsx").set_index("SampleID")
    if set(pheno.index).issubset(set(norm_c.columns)):
        norm_c = norm_c[pheno.index]
    else:
        norm_c = norm_c.loc[pheno.index].T

    fig = plt.figure(figsize=(15.6, 12.2), facecolor="white")
    gs_top = fig.add_gridspec(1, 2, left=0.16, right=0.89, top=0.94, bottom=0.46, width_ratios=[0.95, 1.05], wspace=0.48)
    gs_bot = fig.add_gridspec(2, 3, left=0.06, right=0.96, top=0.35, bottom=0.05, wspace=0.28, hspace=0.42)

    # --- Panel A: GSEA Dotplot (11 selected lipid KEGG pathways) ---
    ax_a = fig.add_subplot(gs_top[0, 0])
    target_paths = [
        ("oas03320", "PPAR signaling"),
        ("oas00071", "Fatty acid degradation"),
        ("oas04975", "Fat digestion and absorption"),
        ("oas04979", "Cholesterol metabolism"),
        ("oas00100", "Steroid biosynthesis"),
        ("oas00140", "Steroid hormone biosynthesis"),
        ("oas00120", "Primary bile acid biosynthesis"),
        ("oas00061", "Fatty acid biosynthesis"),
        ("oas01040", "Unsaturated FA biosynthesis"),
        ("oas00062", "Fatty acid elongation"),
        ("oas00561", "Glycerolipid metabolism"),
    ]
    contrasts = ["SC100_vs_CON", "SC300_vs_CON", "SC300_vs_SC100"]
    c_lbls = ["SC100 vs CON", "SC300 vs CON", "SC300 vs SC100"]

    # Identify column names in gsea_kegg.csv
    term_col = [c for c in gsea.columns if c.lower() in ("term", "pathway", "id")][0]
    cont_col = [c for c in gsea.columns if "contrast" in c.lower() or "comp" in c.lower()][0]
    nes_col = [c for c in gsea.columns if c.lower() == "nes"][0]
    p_col = [c for c in gsea.columns if "nom" in c.lower() or c.lower() in ("p", "pval", "p_value")][0]
    q_col = [c for c in gsea.columns if "fdr" in c.lower() or c.lower() in ("q", "qval", "fdr q-val")][0]

    cmap_nes = LinearSegmentedColormap.from_list("nes", ["#236477", "#8AB8C4", "#FFFFFF", "#EC9C7E", "#B8422B"])
    norm_nes = TwoSlopeNorm(vmin=-2.3, vcenter=0.0, vmax=2.3)

    for yi, (tid, tname) in enumerate(target_paths[::-1]):
        for xi, cont in enumerate(contrasts):
            sub = gsea[(gsea[term_col] == tid) & (gsea[cont_col] == cont)]
            if len(sub) == 0:
                continue
            nes = float(sub[nes_col].iloc[0])
            pv = max(float(sub[p_col].iloc[0]), 1e-4)
            qv = float(sub[q_col].iloc[0])
            sz = np.clip(-np.log10(pv), 0.3, 4.0) * 65
            ec = "#1A202C" if qv < 0.05 else "#CBD5E0"
            lw = 1.6 if qv < 0.05 else 0.5
            ax_a.scatter(xi, yi, s=sz, color=cmap_nes(norm_nes(np.clip(nes, -2.3, 2.3))), edgecolor=ec, lw=lw, zorder=3)

    ax_a.set_xticks([0, 1, 2]); ax_a.set_xticklabels(c_lbls, rotation=28, ha="right", fontsize=10.7, fontweight="bold")
    ax_a.set_yticks(range(len(target_paths))); ax_a.set_yticklabels([t[1] for t in target_paths[::-1]], fontsize=10.7, fontweight="bold")
    ax_a.set_xlim(-0.5, 2.5); ax_a.set_ylim(-0.6, len(target_paths) - 0.4)
    ax_a.set_title("A  Hepatic lipid-pathway GSEA enrichment", fontsize=12.8, fontweight="bold", loc="left", pad=10)
    ax_a.spines["top"].set_visible(False); ax_a.spines["right"].set_visible(False)
    ax_a.grid(color="#EDF2F7", lw=0.6, zorder=0)
    cb_a = plt.colorbar(mpl.cm.ScalarMappable(norm=norm_nes, cmap=cmap_nes), ax=ax_a, orientation="horizontal", fraction=0.045, pad=0.16)
    cb_a.set_label("NES (dark outline: GSEA FDR q < 0.05)", fontsize=9.4, fontweight="bold")
    cb_a.ax.tick_params(labelsize=9.0)
    # Bubble-size legend for -log10 P
    sz_handles = [
        ax_a.scatter([], [], s=np.clip(-np.log10(pv), 0.3, 4.0) * 65, color="#A0AEC0", edgecolor="#1A202C", lw=0.9, label=lbl)
        for pv, lbl in [(0.05, "P = 0.05"), (0.01, "P = 0.01"), (0.001, "P = 0.001")]
    ]
    ax_a.legend(handles=sz_handles, title=r"Bubble area ($-\log_{10} P$)", loc="upper left",
                bbox_to_anchor=(1.03, 1.0), frameon=True, facecolor="white", edgecolor="#E2E8F0",
                fontsize=8.6, title_fontsize=8.8, labelspacing=0.9, borderpad=0.6, handletextpad=0.8)

    # --- Panel B: 33 Lipid-Associated Marker Genes Heatmap (targeted-panel BH-FDR q) ---
    ax_b = fig.add_subplot(gs_top[0, 1])
    mk_ord = mk.sort_values(["CatOrder", "Gene"]).reset_index(drop=True)
    lfc_mat = mk_ord[["log2FC_SC100_vs_CON", "log2FC_SC300_vs_CON", "log2FC_SC300_vs_SC100"]].values
    q_mat = mk_ord[["q_targeted_SC100_vs_CON", "q_targeted_SC300_vs_CON", "q_targeted_SC300_vs_SC100"]].values

    im_b = ax_b.imshow(lfc_mat, cmap=cmap_nes, vmin=-2.0, vmax=2.0, aspect="auto")
    for r_i in range(lfc_mat.shape[0]):
        for c_i in range(lfc_mat.shape[1]):
            qv = q_mat[r_i, c_i]
            tc = "white" if abs(lfc_mat[r_i, c_i]) > 1.25 else "#1A202C"
            if qv < 0.05:
                st = sig_stars(qv)
                ax_b.add_patch(patches.Rectangle((c_i - 0.48, r_i - 0.48), 0.96, 0.96, fill=False, edgecolor="#1A202C", lw=1.05, zorder=4))
                ax_b.text(c_i, r_i, st, ha="center", va="center", fontsize=9.8, fontweight="bold", color=tc, zorder=5)
            elif qv < 0.10:
                ax_b.add_patch(patches.Rectangle((c_i - 0.48, r_i - 0.48), 0.96, 0.96, fill=False, edgecolor="#4A5568", lw=0.75, ls="--", zorder=4))
                ax_b.text(c_i, r_i, "†", ha="center", va="center", fontsize=9.2, fontweight="bold", color=tc, zorder=5)

    # Category color stripe on the right edge
    cat_cols = {
        "FA synthesis": "#E8B4B8",
        "FA oxidation / ketogenesis": "#88C9BF",
        "Cholesterol / bile acids": "#C9D6A3",
        "Nuclear regulation": "#C7B8EA",
        "Transport / storage": "#DFC59B",
    }
    uniq_cats = list(dict.fromkeys(mk_ord["Category"]))
    auto_pal = ["#E8B4B8", "#88C9BF", "#C9D6A3", "#C7B8EA", "#DFC59B", "#B8D0E8"]
    c_map_cat = {cat: cat_cols.get(cat, auto_pal[i % len(auto_pal)]) for i, cat in enumerate(uniq_cats)}
    for r_i, cat in enumerate(mk_ord["Category"]):
        ax_b.add_patch(patches.Rectangle((2.58, r_i - 0.5), 0.16, 1.0, facecolor=c_map_cat[cat], edgecolor="none", clip_on=False))

    ax_b.set_xticks([0, 1, 2]); ax_b.set_xticklabels(c_lbls, rotation=28, ha="right", fontsize=10.7, fontweight="bold")
    ax_b.set_yticks(range(len(mk_ord))); ax_b.set_yticklabels(mk_ord["Gene"], fontsize=9.3, fontweight="bold", style="italic")
    ax_b.set_xlim(-0.5, 2.52)
    ax_b.set_title("B  Targeted hepatic lipid-metabolic genes (33 markers)", fontsize=12.8, fontweight="bold", loc="left", pad=10)
    cb_b = plt.colorbar(im_b, ax=ax_b, orientation="horizontal", fraction=0.045, pad=0.16)
    cb_b.set_label(r"$\mathrm{log_2}$FC (targeted-panel BH-FDR: * q < 0.05, ** q < 0.01; † q < 0.10)", fontsize=8.8, fontweight="bold")
    cb_b.ax.tick_params(labelsize=9.0)
    cat_handles = [patches.Patch(facecolor=c_map_cat[c], label=c) for c in uniq_cats]
    ax_b.legend(handles=cat_handles, title="Gene category", bbox_to_anchor=(1.10, 1.0), loc="upper left", frameon=False, fontsize=9.3, title_fontsize=10.0)

    # --- Panel C: 6 Key Hepatic Genes (Raincloud with targeted-panel BH-FDR q) ---
    key_genes = ["CPT1B", "CPT2", "APOA4", "HMGCS2", "PLIN2", "FASN"]
    mk_idx = mk.set_index("Gene")
    for idx, gn in enumerate(key_genes):
        ax = fig.add_subplot(gs_bot[idx // 3, idx % 3])
        gid = str(mk_idx.loc[gn, "GeneID"]) if gn in mk_idx.index else gn
        lookup = gn if gn in norm_c.index else (gid if gid in norm_c.index else None)
        if lookup is not None:
            vals = [np.log2(norm_c.loc[lookup, pheno["Group"] == g].values + 1.0) for g in GRP_ORDER]
            draw_raincloud(ax, vals, [0, 1, 2], [GRP_COLS[g] for g in GRP_ORDER], width=0.28, jitter=0.07, pt_size=18)
            ymax = max(v.max() for v in vals); ymin = min(v.min() for v in vals); yr = ymax - ymin + 1e-6
            ax.set_ylim(ymin - 0.10*yr, ymax + 0.36*yr)
            if gn in mk_idx.index:
                q1 = mk_idx.loc[gn, "q_targeted_SC100_vs_CON"]
                q3 = mk_idx.loc[gn, "q_targeted_SC300_vs_CON"]
                if q1 < 0.05:
                    add_bracket(ax, 0, 1, ymax + 0.06*yr, 0.03*yr, f"{sig_stars(q1)} (q={q1:.3f})", fontsize=9.0)
                elif q1 < 0.10:
                    add_bracket(ax, 0, 1, ymax + 0.06*yr, 0.03*yr, f"† (q={q1:.3f})", fontsize=8.8)
                if q3 < 0.05:
                    add_bracket(ax, 0, 2, ymax + 0.20*yr, 0.03*yr, f"{sig_stars(q3)} (q={q3:.3f})", fontsize=9.0)
                elif q3 < 0.10:
                    add_bracket(ax, 0, 2, ymax + 0.20*yr, 0.03*yr, f"† (q={q3:.3f})", fontsize=8.8)
        ax.set_xticks([0, 1, 2]); ax.set_xticklabels(GRP_ORDER, fontsize=10.4, fontweight="bold")
        ax.set_ylabel(r"$\mathrm{log_2}$(norm. count + 1)", fontsize=10.0, fontweight="bold")
        ax.set_title(gn, fontsize=12.2, fontweight="bold", style="italic", loc="left")
        ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
        ax.grid(axis="y", color="#EDF2F7", lw=0.6)
        if idx == 0:
            ax.text(-0.18, 1.24, "C  Individual-animal expression of key hepatic lipid-metabolic genes",
                    transform=ax.transAxes, fontsize=13.4, fontweight="bold")

    plt.savefig(os.path.join(OUT_SUITE, "Figure_6_Upgraded.pdf"), bbox_inches="tight", dpi=300)
    plt.savefig(os.path.join(OUT_SUITE, "Figure_6_Upgraded.png"), bbox_inches="tight", dpi=300)
    plt.close(fig)
    print("Saved Figure_6_Upgraded")

# =============================================================================
# GRAPHICAL ABSTRACT (UPGRADED): Publication-Grade Horizontal Visual Summary
# =============================================================================
def build_graphical_abstract():
    fig, ax = plt.subplots(figsize=(14.0, 6.2), facecolor="white")
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 44)
    ax.axis("off")

    # Header banner
    ax.add_patch(FancyBboxPatch((1.5, 37.5), 97.0, 5.2, boxstyle="round,pad=0.3,rounding_size=1.0",
                                facecolor="#1B4332", edgecolor="none", zorder=1))
    ax.text(50, 40.9, "Live Yeast Reprograms Prevotella Ecotypes, Ruminal Fermentation & Hepatic Lipid Metabolism",
            ha="center", va="center", fontsize=13.5, fontweight="bold", color="white", zorder=2)
    ax.text(50, 38.6, "Matched 45-lamb rumen metagenomes (12,000 MAGs)  •  circulating lipid/bile-acid profiles  •  hepatic transcriptomes",
            ha="center", va="center", fontsize=11.0, color="#D8F3DC", zorder=2)

    # 4 Connected Flow Columns
    cols = [
        (2.0, 7.2, 21.5, 28.0, "#F0FFF4", "#2F855A", "1. Live Yeast Intervention",
         [("S. cerevisiae (Levucell SC)", "#1B4332", True),
          ("CON: 0 g/t  |  n = 15", "#4A5568", False),
          ("SC100: 100 g/t  |  n = 15", "#2F855A", True),
          ("SC300: 300 g/t  |  n = 15", "#1B4332", True),
          ("", "#FFFFFF", False),
          ("• 104/520 species altered (q < 0.05)", "#2D3748", False),
          ("• Prevotella ecotype selection:", "#9C4221", True),
          ("  β-glucan/Starch GH ↑ (P = 0.045)", "#9C4221", False),
          ("• Methanobrevibacter_A 0.24× ↓", "#553C9A", False)]),
        (26.5, 7.2, 23.0, 28.0, "#FFFAF0", "#DD6B20", "2. Ruminal Metabolic Shift",
         [("Carbohydrate Hydrolysis ↑", "#2F855A", True),
          ("  β-glucan (2.15×) & Fibre CAZy ↑", "#2D3748", False),
          ("  ADF Digestibility: 24.4% → 31.8%", "#2D3748", False),
          ("VFA & pH Remodelling", "#C05621", True),
          ("  maeB (2.11×) & pct (1.70×) ↑", "#2D3748", False),
          ("  Propionate ↑ (30.7% → 38.7%)", "#C05621", True),
          ("  crt/but (0.36×) → Butyrate ↓", "#2B6CB0", True),
          ("  ldh (0.61×) → 6h pH +0.61 ↑", "#2B6CB0", False),
          ("Bile-Acid Genes: bsh/hdhA ↓ (0.08×)", "#805AD5", True)]),
        (52.5, 7.2, 20.5, 28.0, "#FFF5F5", "#C53030", "3. Circulating Bridge",
         [("Serum Bile Acids & Lipids", "#9B2C2C", True),
          ("  TBA ↓ (9.88 → 8.30 μmol/L***)", "#C53030", True),
          ("  TC ↓ (2.88 → 2.44 mmol/L***)", "#C53030", False),
          ("  NEFA ↑*  |  FAS ↑ in SC100***", "#2D3748", False),
          ("  EE Digestibility ↑ (79.1%***)", "#2D3748", False),
          ("", "#FFFFFF", False),
          ("Group-Adjusted Coupling:", "#2D3748", True),
          ("  Hemicell. ↔ NEFA (ρ = +0.42**)", "#9B2C2C", False),
          ("  TBA ↔ Liver Glycerolip. (+0.37*)", "#9B2C2C", False)]),
        (76.0, 7.2, 22.0, 28.0, "#EBF8FF", "#2B6CB0", "4. Hepatic Lipid Program",
         [("Pathway Enrichment (SC300)", "#1A365D", True),
          ("  PPAR Signaling (NES = 2.20***)", "#2B6CB0", True),
          ("  FA Degradation (NES = 1.91**)", "#2B6CB0", True),
          ("  Cholesterol Metab. (NES = 1.87**)", "#2B6CB0", True),
          ("Targeted Gene Reprogramming", "#1A365D", True),
          ("  CPT1B ↑  |  CPT2 ↑  |  HMGCS2 ↑", "#2F855A", True),
          ("  APOA4 ↑  |  PLIN2 ↑", "#2F855A", False),
          ("  FASN ↓  |  ACACA ↓  |  ELOVL6 ↓", "#C53030", False),
          ("Prop% ↔ FA Biosyn (ρ = −0.39*)", "#2B6CB0", True)]),
    ]
    for x, y, w, h, fc, ec, title, lines in cols:
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.35,rounding_size=1.2",
                                    facecolor=fc, edgecolor=ec, lw=1.6, zorder=2))
        ax.add_patch(FancyBboxPatch((x, y + h - 3.6), w, 3.6, boxstyle="round,pad=0.35,rounding_size=1.0",
                                    facecolor=ec, edgecolor="none", zorder=3))
        ax.text(x + w/2, y + h - 1.8, title, ha="center", va="center", fontsize=12.0, fontweight="bold", color="white", zorder=4)
        for li, (txt, col, bold) in enumerate(lines):
            if txt:
                ax.text(x + 1.0, y + h - 5.8 - li * 2.38, txt, ha="left", va="center",
                        fontsize=9.9, fontweight="bold" if bold else "normal", color=col, zorder=4)

    # Thick connecting arrows between columns
    for x1, x2 in [(23.9, 26.1), (49.9, 52.1), (73.4, 75.6)]:
        arr = FancyArrowPatch((x1, 21.0), (x2, 21.0), arrowstyle="-|>,head_length=7,head_width=4.5",
                              color="#2D3748", lw=2.2, zorder=5)
        ax.add_patch(arr)

    # Bottom Mantel Coupling Bar
    ax.add_patch(FancyBboxPatch((1.5, 1.0), 97.0, 4.4, boxstyle="round,pad=0.25,rounding_size=0.8",
                                facecolor="#EDF2F7", edgecolor="#CBD5E0", lw=1.0, zorder=2))
    ax.text(50, 3.2,
            "Multivariate Mantel Coupling (n = 45):  Rumen MAGs ↔ Fermentation (r = 0.393, P = 0.0005)  |  "
            "Rumen MAGs ↔ Liver Lipid Transcriptome (r = 0.153, P = 0.032)  |  "
            "Rumen Pathways ↔ Liver (r = 0.140, P = 0.033)",
            ha="center", va="center", fontsize=9.0, fontweight="bold", color="#1A202C", zorder=3)

    plt.savefig(os.path.join(OUT_SUITE, "Graphical_Abstract_Upgraded.pdf"), bbox_inches="tight", dpi=300)
    plt.savefig(os.path.join(OUT_SUITE, "Graphical_Abstract_Upgraded.png"), bbox_inches="tight", dpi=300)
    plt.close(fig)
    print("Saved Graphical_Abstract_Upgraded")

# Copy already-polished Plan B figures into Final_Figures_Upgraded as Figures 3, 5, 7
def assemble_suite():
    src_fig = r"D:\活酵母试验\方案B_深度升级分析_20261207\figures"
    mapping = [
        ("Fig_B1_Phylogenetic_MAG_Ecotypes", "Figure_3_Phylogenetic_MAG_Ecotypes"),
        ("Fig_B2_Genome_Resolved_Metabolic_Pathway", "Figure_5_Metabolic_Pathway_Map"),
        ("Fig_B3_Tripartite_MultiOmics_Integration", "Figure_7_Tripartite_MultiOmics_Integration"),
    ]
    for s, d in mapping:
        for ext in (".pdf", ".png"):
            shutil.copy2(os.path.join(src_fig, s + ext), os.path.join(OUT_SUITE, d + ext))
    print("Assembled unified 7-Figure + Graphical Abstract suite in:", OUT_SUITE)

if __name__ == "__main__":
    build_fig1()
    build_fig2()
    build_fig4()
    build_fig6()
    build_graphical_abstract()
    assemble_suite()
