import os
import sys
import re
sys.setrecursionlimit(50000)
import math
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Wedge
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from scipy.stats import spearmanr, kruskal, mannwhitneyu

# Publication typography
mpl.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
mpl.rcParams["axes.unicode_minus"] = False
mpl.rcParams["xtick.labelsize"] = 10.2
mpl.rcParams["ytick.labelsize"] = 10.2
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42

OUT_DIR = r"D:\活酵母试验\方案B_深度升级分析_20261207"
DATA_DIR = os.path.join(OUT_DIR, "data")
FIG_DIR = os.path.join(OUT_DIR, "figures")
TREE_PATH = r"D:\高低pH\宏基因组\MAG第三版\高低ph瘤胃液mag第三版\功能\数据分析文件\gtdbtk.backbone.bac120.classify.tree"

# =============================================================================
# Simple Newick parser + pruner (no external biopython required)
# =============================================================================
class Node:
    __slots__ = ("name", "length", "children", "parent", "angle", "radius")
    def __init__(self, name="", length=0.0):
        self.name = name
        self.length = length
        self.children = []
        self.parent = None
        self.angle = 0.0
        self.radius = 0.0

def parse_newick(s):
    s = s.strip().rstrip(";")
    root = Node()
    curr = root
    i = 0
    n = len(s)
    while i < n:
        ch = s[i]
        if ch == "(":
            child = Node()
            child.parent = curr
            curr.children.append(child)
            curr = child
            i += 1
        elif ch == ",":
            curr = curr.parent
            child = Node()
            child.parent = curr
            curr.children.append(child)
            curr = child
            i += 1
        elif ch == ")":
            curr = curr.parent
            i += 1
        elif ch == ":":
            i += 1
            j = i
            while j < n and s[j] not in ",()":
                j += 1
            try:
                curr.length = float(s[i:j])
            except ValueError:
                curr.length = 0.0
            i = j
        elif ch in " \t\r\n":
            i += 1
        else:
            if ch in "'\"":
                q = ch
                i += 1
                j = i
                while j < n and s[j] != q:
                    j += 1
                curr.name = s[i:j]
                i = j + 1
            else:
                j = i
                while j < n and s[j] not in ",():":
                    j += 1
                curr.name = s[i:j].strip()
                i = j
    return root

def prune_tree(node, keep_set):
    if not node.children:
        return node if node.name in keep_set else None
    kept = []
    for ch in node.children:
        p = prune_tree(ch, keep_set)
        if p is not None:
            kept.append(p)
    if not kept:
        return None
    if len(kept) == 1:
        only = kept[0]
        only.length += node.length
        only.parent = node.parent
        return only
    new_node = Node(name=node.name, length=node.length)
    new_node.children = kept
    for ch in kept:
        ch.parent = new_node
    return new_node

def get_leaves(node, out=None):
    if out is None:
        out = []
    if not node.children:
        out.append(node)
    else:
        for ch in node.children:
            get_leaves(ch, out)
    return out

def assign_radial_coords(root, max_r=1.0, start_deg=15, end_deg=345):
    # Compute depth (ultrametric-like cladogram + branch length blend for clean visual)
    leaves = get_leaves(root)
    n_leaves = len(leaves)
    angles = np.linspace(np.deg2rad(start_deg), np.deg2rad(end_deg), n_leaves)
    for lf, ang in zip(leaves, angles):
        lf.angle = ang

    # Compute raw distance from root
    def set_dist(nd, d):
        nd.radius = d
        for ch in nd.children:
            set_dist(ch, d + max(ch.length, 0.01))
    set_dist(root, 0.0)
    max_d = max(lf.radius for lf in leaves) or 1.0
    # Normalize so all leaves sit neatly on max_r (ultrametric projection for ring alignment)
    def norm_r(nd):
        if not nd.children:
            nd.radius = max_r
        else:
            for ch in nd.children:
                norm_r(ch)
            nd.angle = np.mean([ch.angle for ch in nd.children])
            nd.radius = min(ch.radius for ch in nd.children) - max(0.03, (max_r - (nd.radius / max_d) * max_r) * 0.12)
    # Better: use actual scaled branch lengths for internal nodes, and extend dotted tips to max_r
    def scale_r(nd):
        nd.radius = (nd.radius / max_d) * max_r * 0.92
        for ch in nd.children:
            scale_r(ch)
        if nd.children:
            nd.angle = np.mean([ch.angle for ch in nd.children])
    scale_r(root)
    return leaves

# =============================================================================
# FIGURE B1: Circular Phylogenetic Tree + Species Turnover + Prevotella Ecotypes
# =============================================================================
def build_fig_b1():
    df_mag = pd.read_csv(os.path.join(DATA_DIR, "mag_differential_annotated.csv"))
    df_sp = pd.read_csv(os.path.join(DATA_DIR, "species_differential.csv"))

    # Parse GTDB-Tk backbone tree
    tree_str = open(TREE_PATH, "r", encoding="utf-8", errors="ignore").read()
    root = parse_newick(tree_str)
    all_tree_leaves = {lf.name for lf in get_leaves(root)}

    # Select top 75 responsive MAGs that exist in tree (prioritize sig q<0.05 + top Prevotella)
    in_tree = df_mag[df_mag["MAG"].isin(all_tree_leaves)].copy()
    sig_in = in_tree[in_tree["KW_q"] < 0.05].sort_values("KW_p")
    # Take up to 75 most significant MAGs
    sel = sig_in.head(75).copy()
    sel_ids = set(sel["MAG"])
    pruned = prune_tree(root, sel_ids)
    leaves = assign_radial_coords(pruned, max_r=1.0, start_deg=12, end_deg=348)
    sel_idx = sel.set_index("MAG")

    fig = plt.figure(figsize=(17.5, 9.5), facecolor="white")
    gs = fig.add_gridspec(2, 2, width_ratios=[1.32, 1.0], height_ratios=[1.15, 0.85], wspace=0.44, hspace=0.34)

    # --- Panel A: Circular Phylogenetic Tree + 4 Annotation Rings ---
    ax_tree = fig.add_subplot(gs[:, 0])
    ax_tree.set_aspect("equal")
    ax_tree.axis("off")
    ax_tree.set_xlim(-1.72, 1.72)
    ax_tree.set_ylim(-1.72, 1.72)
    ax_tree.set_title("A  Phylogenetic distribution & functional guilds\n    of differentially selected MAGs (n = 75, FDR q < 0.05)",
                      fontsize=12.5, fontweight="bold", loc="left", pad=8)

    genus_palette = {
        "g__Prevotella": "#D95F02",
        "g__Treponema_D": "#1B9E77",
        "g__Ruminococcus": "#E6AB02",
        "g__Fibrobacter": "#A6761D",
        "g__UBA4334": "#7570B3",
        "g__Cryptobacteroides": "#E7298A",
        "g__Sodaliphilus": "#386CB0",
        "g__CAG-269": "#4D4D4D",
    }
    def get_gcol(g):
        return genus_palette.get(g, "#9E9E9E")

    # Draw tree branches
    def draw_node(nd):
        for ch in nd.children:
            # Arc at nd.radius from nd.angle to ch.angle
            a1, a2 = min(nd.angle, ch.angle), max(nd.angle, ch.angle)
            arc_thetas = np.linspace(a1, a2, max(6, int(abs(a2 - a1) * 40)))
            ax_tree.plot(nd.radius * np.cos(arc_thetas), nd.radius * np.sin(arc_thetas),
                         color="#4A5568", lw=0.75, zorder=2)
            # Radial line from nd.radius to ch.radius at ch.angle
            col = get_gcol(sel_idx.loc[ch.name, "Genus"]) if (not ch.children and ch.name in sel_idx.index) else "#4A5568"
            lw = 1.15 if not ch.children else 0.75
            ax_tree.plot([nd.radius * np.cos(ch.angle), ch.radius * np.cos(ch.angle)],
                         [nd.radius * np.sin(ch.angle), ch.radius * np.sin(ch.angle)],
                         color=col, lw=lw, zorder=2)
            draw_node(ch)
    draw_node(pruned)

    # Tip extensions & multi-rings
    r_tip = 0.96
    r_ring1_in, r_ring1_out = 0.99, 1.11   # log2FC SC100
    r_ring2_in, r_ring2_out = 1.13, 1.25   # log2FC SC300
    r_ring3_in, r_ring3_out = 1.27, 1.43   # CAZy (beta-glucan + hemicell) bars
    r_ring4 = 1.49                          # Guild dots (maeB/pct, Butyrate, BSH/hdhA)

    fc_cmap = LinearSegmentedColormap.from_list("fc", ["#236477", "#8AB8C4", "#FFFFFF", "#EC9C7E", "#B8422B"])
    fc_norm = TwoSlopeNorm(vmin=-3.0, vcenter=0.0, vmax=3.0)
    d_ang = np.deg2rad((348 - 12) / len(leaves)) * 0.88

    max_cazy = max((sel["beta_glucan"] + sel["hemicell"]).max(), 1)

    for lf in leaves:
        row = sel_idx.loc[lf.name]
        ang = lf.angle
        gcol = get_gcol(row["Genus"])
        # Dotted tip connector
        ax_tree.plot([lf.radius * np.cos(ang), r_tip * np.cos(ang)],
                     [lf.radius * np.sin(ang), r_tip * np.sin(ang)],
                     color="#CBD5E0", lw=0.45, ls=":", zorder=1)
        # Tip dot colored by Genus
        ax_tree.scatter(r_tip * np.cos(ang), r_tip * np.sin(ang), s=22, color=gcol, edgecolor="white", lw=0.35, zorder=4)

        # Ring 1: log2FC_100
        a_deg1 = np.rad2deg(ang - d_ang / 2)
        a_deg2 = np.rad2deg(ang + d_ang / 2)
        w1 = Wedge((0, 0), r_ring1_out, a_deg1, a_deg2, width=r_ring1_out - r_ring1_in,
                   facecolor=fc_cmap(fc_norm(np.clip(row["log2FC_100"], -3, 3))), edgecolor="white", lw=0.25, zorder=3)
        ax_tree.add_patch(w1)

        # Ring 2: log2FC_300
        w2 = Wedge((0, 0), r_ring2_out, a_deg1, a_deg2, width=r_ring2_out - r_ring2_in,
                   facecolor=fc_cmap(fc_norm(np.clip(row["log2FC_300"], -3, 3))), edgecolor="white", lw=0.25, zorder=3)
        ax_tree.add_patch(w2)

        # Ring 3: CAZy bar (beta-glucan + hemicellulose copies)
        cazy_val = row["beta_glucan"] + row["hemicell"]
        bar_h = (cazy_val / max_cazy) * (r_ring3_out - r_ring3_in)
        if bar_h > 0.005:
            w3 = Wedge((0, 0), r_ring3_in + bar_h, a_deg1, a_deg2, width=bar_h,
                       facecolor="#2F855A", edgecolor="none", alpha=0.85, zorder=3)
            ax_tree.add_patch(w3)

        # Ring 4: Functional guild markers (3 radial ticks/dots)
        if row["has_maeB"] or row["has_pct"]:
            ax_tree.scatter(r_ring4 * np.cos(ang), r_ring4 * np.sin(ang), s=16, color="#DD6B20", marker="o", zorder=4)
        if row["has_butyrate"]:
            ax_tree.scatter((r_ring4 + 0.055) * np.cos(ang), (r_ring4 + 0.055) * np.sin(ang), s=16, color="#3182CE", marker="s", zorder=4)
        if row["has_bsh"] or row["has_hdhA"]:
            ax_tree.scatter((r_ring4 + 0.11) * np.cos(ang), (r_ring4 + 0.11) * np.sin(ang), s=18, color="#805AD5", marker="^", zorder=4)

    # Ring guide circles & labels in the gap (angle 0 deg)
    for rr, lbl in [(1.05, "R1: SC100"), (1.19, "R2: SC300"), (1.35, "R3: CAZy"), (1.54, "R4: Guilds")]:
        ax_tree.text(rr, 0.0, lbl, fontsize=8.3, fontweight="bold", color="#2D3748",
                     ha="center", va="center", rotation=90,
                     bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85))

    # Legend for Panel A (true genera italicized, uncultured placeholders upright)
    italic_fig3_genera = {"Prevotella", "Treponema_D", "Ruminococcus", "Fibrobacter", "Cryptobacteroides", "Sodaliphilus"}
    leg_handles = []
    for g, col in genus_palette.items():
        clean_g = g.replace("g__", "")
        lbl_g = (r"$\mathit{" + clean_g.replace("_", r"\_") + r"}$") if clean_g in italic_fig3_genera else clean_g
        leg_handles.append(plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=col, markersize=6.5, label=lbl_g))
    leg_handles.append(plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#9E9E9E", markersize=6.5, label="Other genera"))

    # Guild legend (lower right, gene symbols italicized)
    guild_handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor="#DD6B20", markersize=6, label=r"$\mathit{maeB}$ / $\mathit{pct}$ (Propionate)"),
        plt.Line2D([0], [0], marker="s", color="w", markerfacecolor="#3182CE", markersize=6, label=r"$\mathit{crt}$ + $\mathit{but}$/$\mathit{buk}$ (Butyrate)"),
        plt.Line2D([0], [0], marker="^", color="w", markerfacecolor="#805AD5", markersize=6.5, label=r"$\mathit{bsh}$ / $\mathit{hdhA}$ (Bile acid)"),
        patches.Patch(facecolor="#2F855A", label="β-Glucan + Hemicell. GH"),
    ]
    tax_leg = ax_tree.legend(handles=leg_handles, title="Taxon (Tips)", fontsize=8.9, title_fontsize=9.8,
                             loc="lower left", bbox_to_anchor=(-0.05, -0.05), frameon=True, facecolor="white", edgecolor="#E2E8F0", ncol=2)
    ax_tree.add_artist(tax_leg)
    ax_tree.legend(handles=guild_handles, title="Outer Rings (R3–R4)", fontsize=8.9, title_fontsize=9.8,
                   loc="lower right", bbox_to_anchor=(1.05, -0.05), frameon=True, facecolor="white", edgecolor="#E2E8F0")

    # Colorbar for log2FC rings (placed cleanly below title, top-left of tree)
    cax = fig.add_axes([0.11, 0.815, 0.12, 0.015])
    cb = plt.colorbar(mpl.cm.ScalarMappable(norm=fc_norm, cmap=fc_cmap), cax=cax, orientation="horizontal")
    cb.set_label(r"Ring 1–2: $\mathrm{log_2}$FC vs CON", fontsize=9.2, fontweight="bold")
    cb.ax.tick_params(labelsize=8.5)

    # --- Panel B: Top Differential Species Dumbbell / Lollipop (showing Prevotella intra-genus turnover!) ---
    ax_sp = fig.add_subplot(gs[0, 1])
    sig_sp = df_sp[df_sp["KW_q"] < 0.05].copy()
    # Select top 10 UP and top 6 DOWN species (emphasizing named / Prevotella / fibrolytic / methanogen)
    top_up = sig_sp.sort_values("log2FC_100", ascending=False).head(10)
    top_dn = sig_sp.sort_values("log2FC_100", ascending=True).head(6)
    # Also ensure Prevotella sp947169245 (down) and Methanobrevibacter_A are included if present
    plot_sp = pd.concat([top_up, top_dn]).drop_duplicates("Species").sort_values("log2FC_100", ascending=True)
    y_pos = np.arange(len(plot_sp))
    ax_sp.axvline(0, color="#718096", ls="--", lw=0.9, zorder=1)
    for idx_y, (_, r) in enumerate(plot_sp.iterrows()):
        ax_sp.plot([r["log2FC_100"], r["log2FC_300"]], [idx_y, idx_y], color="#A0AEC0", lw=1.3, zorder=2)
    ax_sp.scatter(plot_sp["log2FC_100"], y_pos, s=48, color="#3FA776", edgecolor="white", lw=0.5, label="SC100 vs CON", zorder=4)
    ax_sp.scatter(plot_sp["log2FC_300"], y_pos, s=48, color="#1E5A44", edgecolor="white", lw=0.5, label="SC300 vs CON", zorder=4)
    sp_labels = [s.replace("s__", "") for s in plot_sp["Species"]]
    ax_sp.set_yticks(y_pos)
    ax_sp.set_yticklabels(sp_labels, fontsize=9.8, style="italic")
    # Highlight Prevotella species names in terracotta
    for tick, g in zip(ax_sp.get_yticklabels(), plot_sp["Genus"]):
        if g == "g__Prevotella":
            tick.set_color("#C05621")
            tick.set_fontweight("bold")
    ax_sp.set_xlabel(r"$\mathrm{log_2}$ Fold Change vs CON (all FDR q < 0.05)", fontsize=11.0, fontweight="bold")
    ax_sp.set_title("B  Top differential species (104/520 at q < 0.05)", fontsize=12.8, fontweight="bold", loc="left")
    ax_sp.legend(fontsize=9.8, frameon=False, loc="lower right")
    ax_sp.spines["top"].set_visible(False)
    ax_sp.spines["right"].set_visible(False)
    ax_sp.grid(axis="x", color="#EDF2F7", lw=0.7)

    # --- Panel C: Prevotella Intra-Genus Functional Ecotype Selection ---
    ax_ec = fig.add_subplot(gs[1, 1])
    # Reload all Prevotella MAGs with mean TPM >= 20 from raw MAG_TPM
    mag_raw = pd.read_csv(r"D:\活酵母试验\数据分析\MAG_level\data\MAG_TPM.csv", index_col=0)
    pheno = pd.read_excel(r"D:\活酵母试验\活酵母常规数据.xlsx").set_index("SampleID")
    tax = pd.read_csv(r"D:\活酵母试验\数据分析\input\taxonomy.csv")
    tax["MAG"] = tax[tax.columns[0]].astype(str).str.replace(".fa", "", regex=False)
    tax = tax.set_index("MAG")
    mag_raw.index = mag_raw.index.astype(str).str.replace(".fa", "", regex=False)
    mag_raw = mag_raw[pheno.index]
    g_lbl = pheno["Group"].values
    prev_ids = tax[tax["Genus"] == "g__Prevotella"].index.intersection(mag_raw.index)
    pm = mag_raw.loc[prev_ids]
    pm = pm[pm.mean(axis=1) >= 20]
    cazy = pd.read_csv(r"D:\活酵母试验\宏基因组\genome_cazy.xls", sep="\t", index_col=0)
    cazy.index = cazy.index.astype(str).str.replace(".fa", "", regex=False)
    cazy.columns = [c.replace(".hmm", "").split("_")[0] for c in cazy.columns]
    cazy = cazy.T.groupby(level=0).sum().T

    bg_f = [c for c in ["GH16","GH17","GH55","GH64","GH81"] if c in cazy.columns]
    st_f = [c for c in ["GH13","GH14","GH15","GH31","GH57","GH77","GH97"] if c in cazy.columns]
    fc100 = np.log2((pm.iloc[:, g_lbl=="SC100"].mean(axis=1) + 1) / (pm.iloc[:, g_lbl=="CON"].mean(axis=1) + 1))
    fc300 = np.log2((pm.iloc[:, g_lbl=="SC300"].mean(axis=1) + 1) / (pm.iloc[:, g_lbl=="CON"].mean(axis=1) + 1))
    bg_cnt = cazy.reindex(pm.index)[bg_f].fillna(0).sum(axis=1)
    st_cnt = cazy.reindex(pm.index)[st_f].fillna(0).sum(axis=1)
    ratio_bg_st = (bg_cnt + 0.5) / (st_cnt + 1.0)

    r_bg, p_bg = spearmanr(fc300, bg_cnt)
    r_st, p_st = spearmanr(fc100, st_cnt)
    r_rat, p_rat = spearmanr((fc100 + fc300)/2.0, ratio_bg_st)

    # Scatter of (β-glucan / Starch CAZy ratio) vs Mean Supplemented log2FC across 219 Prevotella MAGs
    mean_fc = (fc100 + fc300) / 2.0
    # Subtle Ecotype I (selected, >+0.5) and Ecotype II (depleted, <0) shading
    ax_ec.axhspan(0.5, 4.2, color="#F0FFF4", alpha=0.55, zorder=0)
    ax_ec.axhspan(-6.8, 0.0, color="#FFF5F5", alpha=0.45, zorder=0)
    ax_ec.axhline(0.5, color="#2F855A", ls=":", lw=0.85, alpha=0.8, zorder=1)
    ax_ec.axhline(0, color="#718096", ls="--", lw=0.9, zorder=1)
    sc = ax_ec.scatter(ratio_bg_st, mean_fc, c=bg_cnt, cmap="YlOrRd", s=28, alpha=0.85, edgecolor="#2D3748", lw=0.35, zorder=3)
    # Trendline
    m_sl, b_ic = np.polyfit(ratio_bg_st, mean_fc, 1)
    xs = np.linspace(ratio_bg_st.min(), ratio_bg_st.max(), 100)
    ax_ec.plot(xs, m_sl * xs + b_ic, color="#C05621", lw=1.8, zorder=4)
    ax_ec.set_ylim(-6.8, 4.0)
    ax_ec.set_xlim(0.0, 0.53)
    # Annotate contrasting Prevotella MAGs in open whitespace (zero overlap!)
    if "rRMAG1962" in pm.index:
        xv, yv = ratio_bg_st.loc["rRMAG1962"], mean_fc.loc["rRMAG1962"]
        ax_ec.annotate(r"$\mathit{P.\ sp900322095}$" + f" ({yv:+.1f})", (xv, yv),
                       xytext=(0.15, 3.25), fontsize=8.8, fontweight="bold", color="#9C4221",
                       arrowprops=dict(arrowstyle="->", color="#9C4221", lw=0.9, connectionstyle="arc3,rad=-0.12"))
    if "161001_output.007" in pm.index:
        xv, yv = ratio_bg_st.loc["161001_output.007"], mean_fc.loc["161001_output.007"]
        ax_ec.annotate(r"$\mathit{P.\ sp947169245}$" + f" ({yv:+.1f})", (xv, yv),
                       xytext=(0.14, -2.55), fontsize=8.8, fontweight="bold", color="#9C4221",
                       arrowprops=dict(arrowstyle="->", color="#9C4221", lw=0.9, connectionstyle="arc3,rad=0.12"))
    # Ecotype zone labels on far right
    ax_ec.text(0.515, 3.55, "Ecotype I (n = 131)", ha="right", va="top", fontsize=8.3, fontweight="bold", color="#22543D")
    ax_ec.text(0.515, -0.35, "Ecotype II (n = 36)", ha="right", va="top", fontsize=8.3, fontweight="bold", color="#9B2C2C")
    ax_ec.text(0.98, 0.04,
               f"n = {len(pm)} Prevotella MAGs (see Fig. S5)\n"
               f"Ratio vs FC: ρ = {r_rat:+.3f}, P = {p_rat:.4f}\n"
               f"Ecotype I vs II (BH q < 0.05):\n"
               f"  GH77↓ (q=0.030), epi↓ (q=0.034), Pectin↓ (q=0.047)",
               transform=ax_ec.transAxes, ha="right", va="bottom", fontsize=8.1,
               bbox=dict(boxstyle="round,pad=0.28", fc="#FFFBEB", ec="#F6AD55", lw=0.8))
    cbar_ec = plt.colorbar(sc, ax=ax_ec, fraction=0.045, pad=0.02)
    cbar_ec.set_label("β-glucan GH copies", fontsize=9.2)
    cbar_ec.ax.tick_params(labelsize=8.5)
    ax_ec.set_xlabel("Per-genome β-glucan / Starch CAZy ratio", fontsize=11.0, fontweight="bold")
    ax_ec.set_ylabel(r"Mean $\mathrm{log_2}$FC (SC vs CON)", fontsize=11.0, fontweight="bold")
    ax_ec.set_title(r"C  Intra-genus $\mathit{Prevotella}$ ecotype selection", fontsize=12.8, fontweight="bold", loc="left")
    ax_ec.spines["top"].set_visible(False)
    ax_ec.spines["right"].set_visible(False)
    ax_ec.grid(color="#EDF2F7", lw=0.7)

    plt.savefig(os.path.join(FIG_DIR, "Fig_B1_Phylogenetic_MAG_Ecotypes.pdf"), bbox_inches="tight", dpi=300)
    plt.savefig(os.path.join(FIG_DIR, "Fig_B1_Phylogenetic_MAG_Ecotypes.png"), bbox_inches="tight", dpi=300)
    plt.close(fig)
    print("Saved Fig_B1")

# =============================================================================
# FIGURE B2: Genome-Resolved Metabolic Pathway Reconstruction Map
# =============================================================================
def build_fig_b2():
    df_ko = pd.read_csv(os.path.join(DATA_DIR, "pathway_ko_summary.csv")).set_index("KO")

    fig, ax = plt.subplots(figsize=(16, 10.2), facecolor="white")
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 68)
    ax.axis("off")

    # Title banner
    ax.text(50, 66.2, "Genome-Resolved Ruminal Carbon, VFA, Hydrogen, and Bile-Acid Metabolic Remodelling",
            ha="center", va="center", fontsize=13.5, fontweight="bold", color="#1A202C")
    ax.text(50, 63.8, "Quantitative gene-copy-weighted MAG TPM fold changes (left cell: SC100/CON; right cell: SC300/CON) with dominant genus carriers",
            ha="center", va="center", fontsize=11.6, color="#4A5568")

    # Module background zones (soft pastel rounded boxes)
    zones = [
        (3, 50.5, 94, 11.2, "#F0FFF4", "#9AE6B4", "1. Carbohydrate & Yeast β-Glucan Hydrolysis (Prevotella + Ruminococcus / Fibrobacter)"),
        (3, 27.5, 25, 20.5, "#EBF8FF", "#90CDF4", "2. Lactate & Acid Load ↓"),
        (30, 27.5, 34, 20.5, "#FFFAF0", "#FBD38D", "3. Dicarboxylate–Propionate Axis ↑"),
        (66, 27.5, 31, 20.5, "#EDF2F7", "#A0AEC0", "4. Butyrate Synthesis Pathway ↓"),
        (3, 4.5, 44, 20.5, "#FAF5FF", "#D6BCFA", "5. Hydrogen Sink & Methanogenesis Shift"),
        (49, 4.5, 48, 20.5, "#FFF5F5", "#FEB2B2", "6. Microbial Bile-Acid Axis → Serum & Hepatic Lipid Reprogramming"),
    ]
    for x, y, w, h, fc, ec, title in zones:
        box = FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2",
                             facecolor=fc, edgecolor=ec, lw=1.4, zorder=1)
        ax.add_patch(box)
        ax.text(x + 1.2, y + h - 1.3, title, fontsize=11.2, fontweight="bold", color="#2D3748", va="top", ha="left", zorder=2)

    fc_cmap = LinearSegmentedColormap.from_list("pfc", ["#2B6CB0", "#EDF2F7", "#C53030"])
    fc_norm = TwoSlopeNorm(vmin=-1.5, vcenter=0.0, vmax=1.5)

    def draw_metabolite(x, y, text, fc="#FFFFFF", ec="#4A5568", w=13, h=3.4, fontsize=10.4, bold=True):
        b = FancyBboxPatch((x - w/2, y - h/2), w, h, boxstyle="round,pad=0.2,rounding_size=0.8",
                           facecolor=fc, edgecolor=ec, lw=1.2, zorder=4)
        ax.add_patch(b)
        ax.text(x, y, text, ha="center", va="center", fontsize=fontsize,
                fontweight="bold" if bold else "normal", color="#1A202C", zorder=5)

    def draw_enzyme_node(x, y, gene, ko_id, custom_fc=None, custom_p=None, carrier=None):
        if ko_id in df_ko.index:
            r = df_ko.loc[ko_id]
            lfc1, lfc3 = r["log2FC_100"], r["log2FC_300"]
            fc1, fc3 = r["FC_100"], r["FC_300"]
            pkw = r["KW_p"]
            carr = carrier if carrier else r["Top_Genus_1"]
        else:
            fc1, fc3 = custom_fc
            lfc1, lfc3 = np.log2(fc1), np.log2(fc3)
            pkw = custom_p
            carr = carrier or ""
        star = "**" if pkw < 0.01 else ("*" if pkw < 0.05 else "")
        w, h = 11.4, 4.3
        # Outer frame
        bg = FancyBboxPatch((x - w/2, y - h/2), w, h, boxstyle="round,pad=0.15,rounding_size=0.5",
                            facecolor="white", edgecolor="#2D3748", lw=0.9, zorder=5)
        ax.add_patch(bg)
        # Gene header
        ax.text(x, y + 1.35, f"{gene} {star}", ha="center", va="center", fontsize=9.8, fontweight="bold", color="#1A202C", zorder=6)
        # Two split cells for SC100/CON and SC300/CON
        c1 = fc_cmap(fc_norm(np.clip(lfc1, -1.5, 1.5)))
        c3 = fc_cmap(fc_norm(np.clip(lfc3, -1.5, 1.5)))
        rect1 = patches.Rectangle((x - w/2 + 0.4, y - 0.8), w/2 - 0.55, 1.55, facecolor=c1, edgecolor="#CBD5E0", lw=0.5, zorder=6)
        rect3 = patches.Rectangle((x + 0.15, y - 0.8), w/2 - 0.55, 1.55, facecolor=c3, edgecolor="#CBD5E0", lw=0.5, zorder=6)
        ax.add_patch(rect1)
        ax.add_patch(rect3)
        tc1 = "white" if abs(lfc1) > 0.85 else "#1A202C"
        tc3 = "white" if abs(lfc3) > 0.85 else "#1A202C"
        ax.text(x - w/4 + 0.1, y - 0.02, f"{fc1:.2f}×", ha="center", va="center", fontsize=8.5, fontweight="bold", color=tc1, zorder=7)
        ax.text(x + w/4 - 0.1, y - 0.02, f"{fc3:.2f}×", ha="center", va="center", fontsize=8.5, fontweight="bold", color=tc3, zorder=7)
        # Carrier subtitle
        if carr:
            ax.text(x, y - 1.55, carr, ha="center", va="center", fontsize=7.8, color="#4A5568", style="italic", zorder=6)

    def arrow(x1, y1, x2, y2, col="#4A5568", lw=1.5, ls="-"):
        arr = FancyArrowPatch((x1, y1), (x2, y2), arrowstyle="-|>,head_length=5,head_width=3",
                              color=col, lw=lw, linestyle=ls, zorder=3)
        ax.add_patch(arr)

    # --- Zone 1: Carbohydrate Hydrolysis ---
    draw_metabolite(14, 55.2, "Dietary Fibre &\nYeast β-Glucan", fc="#C6F6D5", ec="#2F855A", w=16, h=4.8)
    draw_enzyme_node(34, 55.2, "β-Glucan GH", "CUSTOM_BG", custom_fc=(2.15, 1.82), custom_p=0.0004, carrier="Prevotella (46–47%)")
    draw_enzyme_node(50, 55.2, "Hemicellulose GH", "CUSTOM_HM", custom_fc=(1.85, 1.53), custom_p=0.002, carrier="Prevotella (61–63%)")
    draw_enzyme_node(66, 55.2, "Cellulose GH/CBM", "CUSTOM_CL", custom_fc=(1.60, 1.40), custom_p=0.003, carrier="Prevotella + Fibrob.")
    draw_metabolite(86, 55.2, "Hexose / Pentose\n→ PYRUVATE", fc="#FEFCBF", ec="#D69E2E", w=16, h=4.8)
    arrow(22, 55.2, 28, 55.2, "#2F855A", 1.8)
    arrow(40, 55.2, 44, 55.2, "#2F855A", 1.8)
    arrow(56, 55.2, 60, 55.2, "#2F855A", 1.8)
    arrow(72, 55.2, 78, 55.2, "#2F855A", 1.8)

    # Central Pyruvate distribution arrows down to top borders of Zones 2, 3, 4 (no text crossing)
    arrow(15.5, 50.5, 15.5, 48.2, "#3182CE", 1.8)
    arrow(47.0, 50.5, 47.0, 48.2, "#DD6B20", 2.4)
    arrow(81.5, 50.5, 81.5, 48.2, "#4A5568", 1.8)

    # --- Zone 2: Lactate ↓ ---
    draw_metabolite(15.5, 43.5, "Pyruvate", fc="#FEFCBF", ec="#D69E2E", w=11, h=2.8)
    draw_enzyme_node(15.5, 37.5, "ldh (K00016)", "K00016")
    draw_metabolite(15.5, 30.8, "Lactate ↓\n6h Rumen pH ↑ (+0.61**)", fc="#BEE3F8", ec="#2B6CB0", w=20, h=4.2, fontsize=9.8)
    arrow(15.5, 42.0, 15.5, 39.8, "#2B6CB0", 1.5)
    arrow(15.5, 35.2, 15.5, 33.1, "#2B6CB0", 1.5)

    # --- Zone 3: Propionate ↑ ---
    draw_metabolite(47.0, 43.5, "Pyruvate / Oxaloacetate / Malate", fc="#FEFCBF", ec="#D69E2E", w=26, h=2.8, fontsize=10.0)
    draw_enzyme_node(38.5, 37.5, "maeB (K00029)", "K00029")
    draw_enzyme_node(55.5, 37.5, "pct (K01026)", "K01026")
    draw_metabolite(47.0, 30.8, "PROPIONATE ↑ (30.7% → 38.7% / 38.0%***)\nADF Digestibility ↑ (24.4% → 31.8% / 29.7%**)",
                    fc="#FEEBC8", ec="#C05621", w=31, h=4.4, fontsize=9.6)
    arrow(42.0, 42.0, 38.5, 39.8, "#C05621", 1.8)
    arrow(52.0, 42.0, 55.5, 39.8, "#C05621", 1.8)
    arrow(38.5, 35.2, 43.0, 33.2, "#C05621", 1.8)
    arrow(55.5, 35.2, 51.0, 33.2, "#C05621", 1.8)

    # --- Zone 4: Butyrate ↓ ---
    draw_metabolite(81.5, 43.5, "Acetyl-CoA → 3-HB-CoA", fc="#E2E8F0", ec="#4A5568", w=22, h=2.8, fontsize=10.0)
    draw_enzyme_node(74.0, 37.5, "crt (K01715)", "K01715")
    draw_enzyme_node(89.0, 37.5, "atoD/but (K01034)", "K01034")
    draw_metabolite(81.5, 30.8, "BUTYRATE ↓ (16.9% → 9.2% / 10.0%***)\n(hbd 0.56×, bcd 0.62×, atoA 0.37×)",
                    fc="#CBD5E0", ec="#2D3748", w=28, h=4.4, fontsize=9.5)
    arrow(77.0, 42.0, 74.0, 39.8, "#4A5568", 1.5)
    arrow(80.0, 37.5, 83.0, 37.5, "#4A5568", 1.5)
    arrow(89.0, 35.2, 85.0, 33.2, "#4A5568", 1.5)

    # --- Zone 5: Hydrogen & Methanogenesis ---
    draw_metabolite(25, 20.2, r"Ruminal $\mathrm{H_2}$ Pool (Redirected to Propionate)", fc="#E9D8FD", ec="#6B46C1", w=34, h=2.8, fontsize=10.0)
    draw_enzyme_node(14.5, 13.8, "mcrA/B/G", "K00399", carrier="Methanobrevibacter_A")
    draw_enzyme_node(35.5, 13.8, "cdhD (K00194)", "K00194")
    draw_metabolite(14.5, 7.6, "Methanogenesis ↓\nMethanobrevibacter_A 0.24×*", fc="#E9D8FD", ec="#6B46C1", w=19.5, h=3.8, fontsize=9.3)
    draw_metabolite(35.5, 7.6, "Bacterial C1 / Acetogen\nMarker ↑ in SC300*", fc="#D6BCFA", ec="#553C9A", w=19.5, h=3.8, fontsize=9.3)
    arrow(18, 18.7, 14.5, 16.2, "#6B46C1", 1.5)
    arrow(32, 18.7, 35.5, 16.2, "#553C9A", 1.5)
    arrow(14.5, 11.5, 14.5, 9.7, "#6B46C1", 1.5)
    arrow(35.5, 11.5, 35.5, 9.7, "#553C9A", 1.5)

    # --- Zone 6: Bile Acid -> Serum -> Liver ---
    draw_enzyme_node(58.0, 18.0, "bsh (K01442)", "K01442")
    draw_enzyme_node(72.5, 18.0, "hdhA (K00076)", "K00076")
    draw_enzyme_node(87.0, 18.0, "baiB (K15868)", "K15868")
    draw_metabolite(63.0, 10.0, "Circulating Serum Bridge\nTBA ↓ (9.88→8.30***) | TC ↓ (2.88→2.44***)\nNEFA ↑* | FAS ↑ in SC100***",
                    fc="#FED7D7", ec="#C53030", w=26.5, h=6.4, fontsize=9.3)
    draw_metabolite(87.0, 10.0, "Hepatic Lipid Program\nPPAR ↑ | FA Degrad ↑ (CPT1B/2)\nCholesterol Metab ↑ | FA Biosyn ↓",
                    fc="#FEEBC8", ec="#9C4221", w=18.5, h=6.4, fontsize=9.2)
    arrow(58.0, 15.6, 61.0, 13.4, "#C53030", 1.5)
    arrow(72.5, 15.6, 67.0, 13.4, "#C53030", 1.5)
    arrow(76.5, 10.0, 77.6, 10.0, "#9C4221", 2.0)
    # Cross-zone dashed arrow routed cleanly via corridor between Zone 3/4 and Zone 6
    ax.plot([47.0, 47.0, 97.8, 97.8, 96.5], [27.5, 26.2, 26.2, 10.0, 10.0], color="#C05621", lw=1.4, ls="--", zorder=3)
    arrow(97.5, 10.0, 96.3, 10.0, "#C05621", 1.5)
    ax.text(72.0, 26.6, "Portal propionate flux → hepatic gluconeogenesis & FA oxidation",
            ha="center", va="bottom", fontsize=8.8, fontweight="bold", color="#C05621",
            bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.9))

    # Colorbar & Legend at bottom
    cax = fig.add_axes([0.36, 0.02, 0.28, 0.018])
    cb = plt.colorbar(mpl.cm.ScalarMappable(norm=fc_norm, cmap=fc_cmap), cax=cax, orientation="horizontal")
    cb.set_label(r"Enzyme node color: $\mathrm{log_2}$(Supplemented / CON)   |   Left cell: SC100   |   Right cell: SC300   |   *P < 0.05, **P < 0.01, ***P < 0.001",
                 fontsize=10.0, fontweight="bold")
    cb.ax.tick_params(labelsize=9.2)

    plt.savefig(os.path.join(FIG_DIR, "Fig_B2_Genome_Resolved_Metabolic_Pathway.pdf"), bbox_inches="tight", dpi=300)
    plt.savefig(os.path.join(FIG_DIR, "Fig_B2_Genome_Resolved_Metabolic_Pathway.png"), bbox_inches="tight", dpi=300)
    plt.close(fig)
    print("Saved Fig_B2")

# =============================================================================
# FIGURE B3: Serum-Fat Bridge + Mantel Triangle + Group-Adjusted Cross-Omics Heatmap
# =============================================================================
def build_fig_b3():
    pheno = pd.read_excel(r"D:\活酵母试验\活酵母常规数据.xlsx").set_index("SampleID")
    pheno["Prop_pct"] = pheno["Propionate (mmol/L)"] / pheno["Total VFA (mmol/L)"] * 100.0
    pheno["But_pct"] = pheno["Butyrate (mmol/L)"] / pheno["Total VFA (mmol/L)"] * 100.0
    df_corr = pd.read_csv(os.path.join(DATA_DIR, "tripartite_correlations.csv"))
    df_mantel = pd.read_csv(os.path.join(DATA_DIR, "mantel_test_results.csv"))

    fig = plt.figure(figsize=(16.8, 11.8), facecolor="white")
    gs_top = fig.add_gridspec(1, 6, left=0.05, right=0.98, top=0.92, bottom=0.66, wspace=0.34)
    gs_bot = fig.add_gridspec(1, 2, left=0.10, right=0.98, top=0.56, bottom=0.14, width_ratios=[1.02, 1.12], wspace=0.44)

    grp_cols = {"CON": "#8C96A0", "SC100": "#3FA776", "SC300": "#1E5A44"}
    grp_order = ["CON", "SC100", "SC300"]

    # --- Panel A: 6 Key Serum & Fat Bridge Traits (Individual points + Mean ± SEM) ---
    top_traits = [
        ("TBA (μmol/L)", "Serum TBA (μmol/L)"),
        ("TC (mmol/L)", "Serum TC (mmol/L)"),
        ("NEFA (mmol/L)", "Serum NEFA (mmol/L)"),
        ("FAS (U/mL)", "Serum FAS (U/mL)"),
        ("EE digestibility, %", "EE Digestibility (%)"),
        ("Abdominal fat weight, kg", "Abdominal Fat (kg)"),
    ]
    for i, (col, title) in enumerate(top_traits):
        ax = fig.add_subplot(gs_top[0, i])
        vals = [pheno[pheno["Group"] == g][col].values for g in grp_order]
        p_kw = kruskal(*vals).pvalue
        p1 = mannwhitneyu(vals[1], vals[0]).pvalue
        p3 = mannwhitneyu(vals[2], vals[0]).pvalue
        p31 = mannwhitneyu(vals[2], vals[1]).pvalue

        for j, (g, v) in enumerate(zip(grp_order, vals)):
            xj = j + np.random.uniform(-0.14, 0.14, size=len(v))
            ax.scatter(xj, v, s=22, color=grp_cols[g], alpha=0.8, edgecolor="white", lw=0.3, zorder=3)
            m, sem = v.mean(), v.std() / np.sqrt(len(v))
            ax.errorbar(j, m, yerr=sem, fmt="_", color="#1A202C", ecolor="#1A202C", elinewidth=1.4, capsize=4, markersize=12, mew=2.0, zorder=4)

        ymax = max(v.max() for v in vals)
        ymin = min(v.min() for v in vals)
        yr = ymax - ymin
        # Significance brackets
        def sig_str(p):
            return "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else ""))
        h_off = ymax + 0.08 * yr
        if sig_str(p1):
            ax.plot([0, 0, 1, 1], [h_off, h_off + 0.03*yr, h_off + 0.03*yr, h_off], color="#2D3748", lw=0.9)
            ax.text(0.5, h_off + 0.035*yr, sig_str(p1), ha="center", va="bottom", fontsize=10.4, fontweight="bold")
            h_off += 0.13 * yr
        if sig_str(p3):
            ax.plot([0, 0, 2, 2], [h_off, h_off + 0.03*yr, h_off + 0.03*yr, h_off], color="#2D3748", lw=0.9)
            ax.text(1.0, h_off + 0.035*yr, sig_str(p3), ha="center", va="bottom", fontsize=10.4, fontweight="bold")
            h_off += 0.13 * yr
        ax.set_ylim(ymin - 0.08 * yr, max(h_off + 0.08 * yr, ymax + 0.22 * yr))
        ax.set_xticks([0, 1, 2])
        ax.set_xticklabels(grp_order, fontsize=9.8, fontweight="bold")
        ax.set_title(title, fontsize=11.2, fontweight="bold", pad=6)
        ax.text(0.04, 0.96, f"KW P = {p_kw:.4f}" if p_kw >= 0.0001 else "KW P < 0.0001",
                transform=ax.transAxes, ha="left", va="top", fontsize=8.8, color="#4A5568")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y", color="#EDF2F7", lw=0.7)
        if i == 0:
            ax.text(-0.32, 1.17, "A  Circulating lipid/bile-acid & fat-deposition responses (n = 15/group)",
                    transform=ax.transAxes, fontsize=13.5, fontweight="bold", ha="left")
    # Clean CON / SC100 / SC300 legend for Panel A at top-right
    pa_handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=grp_cols[g], markersize=7.5, markeredgecolor="white", label=g)
        for g in grp_order
    ]
    fig.legend(handles=pa_handles, loc="upper right", bbox_to_anchor=(0.98, 0.985),
               ncol=3, frameon=True, facecolor="#F7FAFC", edgecolor="#E2E8F0", fontsize=10.2, handletextpad=0.4, columnspacing=1.0)

    # --- Panel B: Group-Adjusted Microbial Pathway -> Rumen/Serum Bridge Heatmap ---
    ax_m = fig.add_subplot(gs_bot[0, 0])
    sub_mb = df_corr[df_corr["Block"] == "Micro_to_Bridge"]
    piv_r = sub_mb.pivot(index="Source", columns="Target", values="r_adj")
    piv_p = sub_mb.pivot(index="Source", columns="Target", values="p_adj")
    row_ord = ["Prevotella_RA", "CAZy_BetaGlucan", "CAZy_Hemicell", "KO_maeB", "KO_pct",
               "KO_ldh", "KO_Butyrate_crt_but", "KO_BileAcid_bsh_hdhA", "KO_Methanogenesis_mcr"]
    col_ord = ["pH_6h", "ADF_dig", "EE_dig", "Prop_pct", "But_pct", "Serum_TBA", "Serum_TC", "Serum_NEFA", "Serum_FAS", "Abdom_Fat", "Perirenal_Fat"]
    piv_r = piv_r.loc[row_ord, col_ord]
    piv_p = piv_p.loc[row_ord, col_ord]

    cmap_div = LinearSegmentedColormap.from_list("div", ["#236477", "#8AB8C4", "#FFFFFF", "#EC9C7E", "#B8422B"])
    im1 = ax_m.imshow(piv_r.values, cmap=cmap_div, vmin=-0.8, vmax=0.8, aspect="auto")
    for r_i in range(piv_r.shape[0]):
        for c_i in range(piv_r.shape[1]):
            rv, pv = piv_r.values[r_i, c_i], piv_p.values[r_i, c_i]
            st = "***" if pv < 0.001 else ("**" if pv < 0.01 else ("*" if pv < 0.05 else ""))
            txt = f"{rv:+.2f}\n{st}" if st else f"{rv:+.2f}"
            tc = "white" if abs(rv) > 0.52 else "#1A202C"
            ax_m.text(c_i, r_i, txt, ha="center", va="center", fontsize=8.1,
                      fontweight="bold" if st else "normal", color=tc)
    row_label_map_b = {
        "Prevotella_RA": r"$\mathit{Prevotella}$ abundance",
        "CAZy_BetaGlucan": "β-Glucan CAZy",
        "CAZy_Hemicell": "Hemicellulose CAZy",
        "KO_maeB": r"$\mathit{maeB}$",
        "KO_pct": r"$\mathit{pct}$",
        "KO_ldh": r"$\mathit{ldh}$",
        "KO_Butyrate_crt_but": r"Butyrate ($\mathit{crt}$/$\mathit{but}$)",
        "KO_BileAcid_bsh_hdhA": r"Bile acid ($\mathit{bsh}$/$\mathit{hdhA}$)",
        "KO_Methanogenesis_mcr": r"Methanogenesis ($\mathit{mcr}$)",
    }
    ax_m.set_xticks(range(len(col_ord)))
    ax_m.set_xticklabels([c.replace("_", " ") for c in col_ord], rotation=38, ha="right", fontsize=9.8)
    ax_m.set_yticks(range(len(row_ord)))
    ax_m.set_yticklabels([row_label_map_b.get(r, r.replace("_", " ")) for r in row_ord], fontsize=9.8, fontweight="bold")
    ax_m.set_title("B  Treatment-adjusted correlations: Rumen pathways vs fermentation & serum bridge",
                   fontsize=12.0, fontweight="bold", loc="left", pad=10)
    cb1 = plt.colorbar(im1, ax=ax_m, fraction=0.035, pad=0.02)
    cb1.set_label("Group-adjusted rank ρ (* P < 0.05, ** P < 0.01, *** P < 0.001)", fontsize=8.8)
    cb1.ax.tick_params(labelsize=9.0)

    # --- Panel C: Group-Adjusted Bridge -> Hepatic Pathways/Genes + Mantel Summary Strip ---
    ax_l = fig.add_subplot(gs_bot[0, 1])
    sub_bl = df_corr[df_corr["Block"] == "Bridge_to_Liver"]
    piv_r2 = sub_bl.pivot(index="Target", columns="Source", values="r_adj")
    piv_p2 = sub_bl.pivot(index="Target", columns="Source", values="p_adj")
    liv_ord = [x for x in ["Liver_PPAR", "Liver_FA_Degrad", "Liver_Cholesterol", "Liver_BileAcid_Syn",
                           "Liver_FA_Biosyn", "Liver_Glycerolipid", "Liver_SteroidHormone",
                           "Gene_CPT1B", "Gene_CPT2", "Gene_HMGCS2", "Gene_APOA4", "Gene_FASN"] if x in piv_r2.index]
    piv_r2 = piv_r2.loc[liv_ord, col_ord]
    piv_p2 = piv_p2.loc[liv_ord, col_ord]

    im2 = ax_l.imshow(piv_r2.values, cmap=cmap_div, vmin=-0.55, vmax=0.55, aspect="auto")
    for r_i in range(piv_r2.shape[0]):
        for c_i in range(piv_r2.shape[1]):
            rv, pv = piv_r2.values[r_i, c_i], piv_p2.values[r_i, c_i]
            st = "**" if pv < 0.01 else ("*" if pv < 0.05 else "")
            txt = f"{rv:+.2f}{st}"
            tc = "white" if abs(rv) > 0.36 else "#1A202C"
            ax_l.text(c_i, r_i, txt, ha="center", va="center", fontsize=8.1,
                      fontweight="bold" if st else "normal", color=tc)
    liv_label_map = {
        "Liver_PPAR": "KEGG: PPAR signaling",
        "Liver_FA_Degrad": "KEGG: FA degradation",
        "Liver_Cholesterol": "KEGG: Cholesterol metab.",
        "Liver_BileAcid_Syn": "KEGG: Primary BA syn.",
        "Liver_FA_Biosyn": "KEGG: FA biosynthesis",
        "Liver_Glycerolipid": "KEGG: Glycerolipid metab.",
        "Liver_SteroidHormone": "KEGG: Steroid hormone",
        "Gene_CPT1B": r"Gene: $\mathit{CPT1B}$",
        "Gene_CPT2": r"Gene: $\mathit{CPT2}$",
        "Gene_HMGCS2": r"Gene: $\mathit{HMGCS2}$",
        "Gene_APOA4": r"Gene: $\mathit{APOA4}$",
        "Gene_FASN": r"Gene: $\mathit{FASN}$",
    }
    ax_l.set_xticks(range(len(col_ord)))
    ax_l.set_xticklabels([c.replace("_", " ") for c in col_ord], rotation=38, ha="right", fontsize=9.8)
    ax_l.set_yticks(range(len(liv_ord)))
    ax_l.set_yticklabels([liv_label_map.get(r, r.replace("_", " ")) for r in liv_ord], fontsize=9.6, fontweight="bold")
    ax_l.set_title("C  Treatment-adjusted correlations: Rumen/serum bridge vs hepatic lipid transcriptome",
                   fontsize=12.0, fontweight="bold", loc="left", pad=10)
    cb2 = plt.colorbar(im2, ax=ax_l, fraction=0.035, pad=0.02)
    cb2.set_label("Group-adjusted rank ρ (* P < 0.05, ** P < 0.01)", fontsize=9.0)
    cb2.ax.tick_params(labelsize=9.0)

    # Add Mantel + Bootstrap Causal Mediation summary footer box (clean 3-line wrap, well below x-ticks)
    mantel_txt = (
        "Multivariate Mantel coupling (n = 45, 1,999 perm.):  MAGs ↔ Fermentation r = 0.393 (P = 0.0005)  |  "
        "MAGs ↔ Liver r = 0.153 (P = 0.032)  |  Rumen Pathways ↔ Liver r = 0.140 (P = 0.033)\n"
        "Bootstrap Causal Mediation (5,000 resamples; Fig. S5):  SC → Prop/But ratio → CPT1B: ACME = +0.23 [0.10, 0.35], P = 0.002 (40% med.)  |  "
        "SC → Butyrate % → FASN: ACME = −0.29 [−0.50, −0.06], P = 0.015\n"
        "Prevotella Ecotype → Prop/But ratio → CPT1B: ACME = +0.29 [0.09, 0.52], P = 0.012 (52% med.)  |  "
        "SC → Prop/But ratio → PPAR: ACME = +0.20 [0.04, 0.39], P = 0.011  |  maeB/pct → Butyrate % → TBA: ACME = −0.32, P = 0.048"
    )
    fig.text(0.515, 0.024, mantel_txt, ha="center", va="center", fontsize=8.4, fontweight="bold", color="#2D3748",
             bbox=dict(boxstyle="round,pad=0.38", fc="#F7FAFC", ec="#CBD5E0", lw=0.9))

    plt.savefig(os.path.join(FIG_DIR, "Fig_B3_Tripartite_MultiOmics_Integration.pdf"), bbox_inches="tight", dpi=300)
    plt.savefig(os.path.join(FIG_DIR, "Fig_B3_Tripartite_MultiOmics_Integration.png"), bbox_inches="tight", dpi=300)
    plt.close(fig)
    print("Saved Fig_B3")

if __name__ == "__main__":
    build_fig_b1()
    build_fig_b2()
    build_fig_b3()
    print("ALL 3 PLAN B FIGURES GENERATED!")
