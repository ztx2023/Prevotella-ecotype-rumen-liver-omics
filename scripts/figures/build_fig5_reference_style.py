import os
import json
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Ellipse
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

mpl.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
mpl.rcParams["axes.unicode_minus"] = False
mpl.rcParams["xtick.labelsize"] = 10.2
mpl.rcParams["ytick.labelsize"] = 10.2
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42

OUT_SUITE = r"D:\活酵母试验\方案B_深度升级分析_20261207\Final_Figures_Upgraded"
STATS_JSON = r"D:\活酵母试验\方案B_深度升级分析_20261207\data\fig5_subunit_stats.json"

with open(STATS_JSON, "r", encoding="utf-8") as f:
    S = json.load(f)

def build_reference_style_fig5():
    fig, ax = plt.subplots(figsize=(16.2, 11.4), facecolor="white")
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 72)
    ax.axis("off")

    # Unified Master Diverging Palette: Deep Teal-Slate -> White -> Warm Terracotta-Coral
    cmap = LinearSegmentedColormap.from_list(
        "ref_lfc", ["#1D5668", "#4D8EA0", "#A8CED8", "#FFFFFF", "#F4C2B0", "#DF7B5B", "#B8422B"]
    )
    norm = TwoSlopeNorm(vmin=-1.8, vcenter=0.0, vmax=1.5)

    # =========================================================================
    # 1. UNIFIED DOUBLE-WALLED CELL MEMBRANE (aligned with internal zones!)
    # =========================================================================
    # Outer membrane wall (soft cool sage-slate matching master palette)
    ax.add_patch(FancyBboxPatch((3.2, 3.0), 85.8, 63.8, boxstyle="round,pad=0.2,rounding_size=2.6",
                                facecolor="#EBF2F4", edgecolor="#D0E0E5", lw=1.2, zorder=0))
    # Inner cytoplasm (pure white)
    ax.add_patch(FancyBboxPatch((4.6, 4.4), 83.0, 61.0, boxstyle="round,pad=0.2,rounding_size=2.0",
                                facecolor="#FFFFFF", edgecolor="#D8E6EA", lw=0.9, zorder=1))

    # =========================================================================
    # 2. SOFT BORDERLESS PASTEL PATHWAY ZONES ON A STRICT ALIGNED GRID
    # =========================================================================
    # Left column: x=5.6..47.4 (w=41.8) | Right column: x=48.6..86.6 (w=38.0)
    # Top row aligns cleanly at y=64.4 inside inner membrane!
    # Zone 1 (Top-Left): Polysaccharide & β-Glucan Hydrolysis (soft warm sand-peach)
    ax.add_patch(FancyBboxPatch((5.6, 50.8), 41.8, 13.6, boxstyle="round,pad=0.15,rounding_size=2.0",
                                facecolor="#FBF0E4", edgecolor="none", alpha=0.82, zorder=2))
    # Zone 2 (Middle-Left): Glycolysis, Lactate & Propionate Metabolism (soft sage-mint)
    ax.add_patch(FancyBboxPatch((5.6, 22.8), 41.8, 26.8, boxstyle="round,pad=0.15,rounding_size=2.0",
                                facecolor="#E9F5EE", edgecolor="none", alpha=0.80, zorder=2))
    # Zone 3 (Right): Acetyl-CoA, Butyrate, Lipid & Bile-Acid Remodelling (soft ice-teal)
    ax.add_patch(FancyBboxPatch((48.6, 22.8), 38.0, 41.6, boxstyle="round,pad=0.15,rounding_size=2.0",
                                facecolor="#E8F3F6", edgecolor="none", alpha=0.80, zorder=2))
    # Zone 4 (Full Bottom Strip): Hydrogenotrophic Methanogenesis (soft warm stone-grey)
    ax.add_patch(FancyBboxPatch((5.6, 5.4), 81.0, 16.2, boxstyle="round,pad=0.15,rounding_size=2.0",
                                facecolor="#F1F3F5", edgecolor="none", alpha=0.90, zorder=2))

    # =========================================================================
    # 3. TRANSMEMBRANE TRANSPORTER CYLINDERS (embedded right on cell wall!)
    # =========================================================================
    def draw_transporter(cx, cy, vertical=True, col="#4A90C2"):
        if vertical:
            ax.add_patch(FancyBboxPatch((cx - 1.5, cy - 2.4), 1.3, 4.8, boxstyle="round,pad=0.05,rounding_size=0.5",
                                        facecolor=col, edgecolor="#2C5E8A", lw=0.8, zorder=4))
            ax.add_patch(FancyBboxPatch((cx + 0.2, cy - 2.4), 1.3, 4.8, boxstyle="round,pad=0.05,rounding_size=0.5",
                                        facecolor=col, edgecolor="#2C5E8A", lw=0.8, zorder=4))
        else:
            ax.add_patch(FancyBboxPatch((cx - 2.4, cy + 0.2), 4.8, 1.25, boxstyle="round,pad=0.05,rounding_size=0.5",
                                        facecolor=col, edgecolor="#2C5E8A", lw=0.8, zorder=4))
            ax.add_patch(FancyBboxPatch((cx - 2.4, cy - 1.45), 4.8, 1.25, boxstyle="round,pad=0.05,rounding_size=0.5",
                                        facecolor=col, edgecolor="#2C5E8A", lw=0.8, zorder=4))

    # Top Sugar/Oligosaccharide transporter
    draw_transporter(31.5, 65.8, vertical=True, col="#3B8296")
    # Right VFA/Propionate exporter -> Portal Blood & Liver
    draw_transporter(88.3, 44.5, vertical=False, col="#C85A2B")
    # Right Bile-Acid / Lipid signaling exporter -> Serum & Liver
    draw_transporter(88.3, 29.0, vertical=False, col="#236B58")
    # Left H2/Acid exchange channel
    draw_transporter(3.9, 36.5, vertical=False, col="#3FA776")

    # =========================================================================
    # HELPERS: Clean black arrows, stacked subunit heatmap blocks, chemical mini-icons
    # =========================================================================
    def arrow(x1, y1, x2, y2, col="#1A202C", lw=1.35, ls="-", rad=0.0, both=False):
        style = "<|-|>,head_length=4.5,head_width=2.6" if both else "-|>,head_length=4.8,head_width=2.7"
        ax.add_patch(FancyArrowPatch((x1, y1), (x2, y2), arrowstyle=style,
                                     connectionstyle=f"arc3,rad={rad}", color=col, lw=lw, linestyle=ls, zorder=5))

    def gene_stack(x, y, genes, label_side="left", cw=1.85, ch=1.22, show_hdr=False):
        """Draw a vertical stack of compact 2-column [SC100|SC300] Log2FC strips (reference Panel D style)."""
        n = len(genes)
        top_y = y + (n * ch) / 2.0
        if show_hdr:
            ax.text(x - cw/2, top_y + 0.35, "100", ha="center", va="bottom", fontsize=6.1, color="#4A5568", fontweight="bold", zorder=8)
            ax.text(x + cw/2, top_y + 0.35, "300", ha="center", va="bottom", fontsize=6.1, color="#4A5568", fontweight="bold", zorder=8)
        for i, gname in enumerate(genes):
            d = S.get(gname, {"lfc100": 0.0, "lfc300": 0.0, "p": 1.0})
            l1, l3, pv = d["lfc100"], d["lfc300"], d["p"]
            yi = top_y - (i + 1) * ch
            c1 = cmap(norm(np.clip(l1, -1.8, 1.5)))
            c3 = cmap(norm(np.clip(l3, -1.8, 1.5)))
            ax.add_patch(patches.Rectangle((x - cw, yi), cw, ch, facecolor=c1, edgecolor="#1A202C", lw=0.65, zorder=6))
            ax.add_patch(patches.Rectangle((x, yi), cw, ch, facecolor=c3, edgecolor="#1A202C", lw=0.65, zorder=6))
            star = "**" if pv < 0.01 else ("*" if pv < 0.05 else "")
            mean_lfc = 0.5 * (l1 + l3)
            gcol = "#B8422B" if mean_lfc > 0.15 else ("#1D5668" if mean_lfc < -0.15 else "#2D3748")
            if label_side == "left":
                ax.text(x - cw - 0.35, yi + ch/2, gname, ha="right", va="center", fontsize=8.5, style="italic", fontweight="bold", color=gcol, zorder=7)
                if star:
                    ax.text(x + cw + 0.25, yi + ch/2, star, ha="left", va="center", fontsize=9.2, fontweight="bold", color="#1A202C", zorder=7)
            elif label_side == "right":
                ax.text(x + cw + 0.35, yi + ch/2, f"{gname}{star}", ha="left", va="center", fontsize=8.5, style="italic", fontweight="bold", color=gcol, zorder=7)
            elif label_side == "top":
                ax.text(x, yi + ch + 0.28, gname, ha="center", va="bottom", fontsize=8.5, style="italic", fontweight="bold", color=gcol, zorder=7)
                if star:
                    ax.text(x + cw + 0.25, yi + ch/2, star, ha="left", va="center", fontsize=9.2, fontweight="bold", color="#1A202C", zorder=7)

    def draw_ch4_icon(cx, cy):
        """Tetrahedral CH4 mini molecular icon (exact counterpart to reference Panel D)."""
        ax.add_patch(Circle((cx, cy), 0.72, facecolor="#4A5568", edgecolor="#1A202C", lw=0.7, zorder=7))
        ax.text(cx, cy, "C", ha="center", va="center", fontsize=6.8, fontweight="bold", color="white", zorder=8)
        for dx, dy in [(0, 1.7), (-1.5, -0.9), (1.5, -0.9), (0, -1.55)]:
            ax.plot([cx, cx + dx], [cy, cy + dy], color="#4A5568", lw=0.9, zorder=6)
            ax.add_patch(Circle((cx + dx, cy + dy), 0.45, facecolor="#E2E8F0", edgecolor="#4A5568", lw=0.6, zorder=7))
            ax.text(cx + dx, cy + dy, "H", ha="center", va="center", fontsize=5.4, fontweight="bold", color="#1A202C", zorder=8)

    def draw_h2_bubble(cx, cy, label="H₂"):
        ax.add_patch(Circle((cx, cy), 1.05, facecolor="#A67EB8", edgecolor="#6B46C1", lw=0.7, alpha=0.85, zorder=6))
        ax.text(cx, cy, r"$\mathrm{H_2}$" if label=="H₂" else label, ha="center", va="center", fontsize=7.7, fontweight="bold", color="white", zorder=7)

    # =========================================================================
    # SECTION 1 (TOP-LEFT PEACH): Polysaccharide & β-Glucan Hydrolysis
    # =========================================================================
    ax.text(6.6, 63.1, "Polysaccharide & β-glucan hydrolysis", fontsize=10.6, fontweight="bold", color="#8A4B16", ha="left", va="center", zorder=5)

    # Illustrated polysaccharide bead chain (harmonized palette!)
    beads = [(8.5, 58.6, "Glc", "#3B8296"), (11.4, 60.2, "β-Glc", "#C85A2B"), (14.4, 58.6, "Glc", "#3B8296"),
             (17.4, 57.1, "Xyl", "#3FA776"), (20.4, 58.6, "Ara", "#3FA776"), (23.4, 57.3, "Glc", "#3B8296")]
    for i in range(len(beads) - 1):
        ax.plot([beads[i][0], beads[i+1][0]], [beads[i][1], beads[i+1][1]], color="#4A5568", lw=1.5, zorder=4)
    for bx, by, bl, bc in beads:
        ax.add_patch(Circle((bx, by), 1.30, facecolor=bc, edgecolor="#1A202C", lw=0.75, zorder=6))
        ax.text(bx, by, bl, ha="center", va="center", fontsize=6.6, fontweight="bold", color="white", zorder=7)
    ax.add_patch(FancyArrowPatch((13.0, 55.8), (13.0, 59.0), arrowstyle="-|>,head_length=4,head_width=2.5", color="#B8422B", lw=1.3, zorder=7))
    ax.text(13.0, 55.1, "GH16", ha="center", va="top", fontsize=8.3, fontweight="bold", color="#B8422B", zorder=7)
    ax.add_patch(FancyArrowPatch((18.9, 54.4), (18.9, 57.6), arrowstyle="-|>,head_length=4,head_width=2.5", color="#236B58", lw=1.3, zorder=7))
    ax.text(18.9, 53.7, "GH10 / GH43", ha="center", va="top", fontsize=8.3, fontweight="bold", color="#236B58", zorder=7)

    ax.add_patch(Circle((17.4, 51.8), 1.0, facecolor="#3B8296", edgecolor="#1A202C", lw=0.7, zorder=6))
    ax.add_patch(Circle((19.5, 51.8), 1.0, facecolor="#C85A2B", edgecolor="#1A202C", lw=0.7, zorder=6))
    ax.text(17.4, 51.8, "Glc", ha="center", va="center", fontsize=5.9, fontweight="bold", color="white", zorder=7)
    ax.text(19.5, 51.8, "β-Glc", ha="center", va="center", fontsize=5.7, fontweight="bold", color="white", zorder=7)

    # Transport arrow through top membrane cylinder
    arrow(31.5, 68.4, 31.5, 59.0, "#1A202C", 1.5)
    ax.text(31.5, 57.2, "Oligosaccharides\n& Hexose / Pentose", ha="center", va="center", fontsize=9.3, fontweight="bold", color="#1A202C", zorder=6)

    # Stacked CAZy family heatmap block right next to transporter
    gene_stack(42.5, 58.6, ["GH16", "GH10", "GH43", "GH5", "GH28", "GH2"], label_side="left", ch=1.15, show_hdr=True)
    ax.text(42.5, 52.3, "Prevotella (46–66%)", ha="center", va="center", fontsize=8.5, style="italic", fontweight="bold", color="#B8422B", zorder=6)

    # Arrow from Oligosaccharides down into Glycolysis (Zone 2)
    arrow(31.5, 55.0, 31.5, 48.2, "#1A202C", 1.5)

    # =========================================================================
    # SECTION 2 (MIDDLE-LEFT MINT): Glycolysis, Lactate & Propionate Metabolism
    # =========================================================================
    ax.text(6.6, 48.6, "Glycolysis & propionate metabolism", fontsize=10.6, fontweight="bold", color="#22543D", ha="left", va="center", zorder=5)

    ax.text(31.5, 46.8, "PEP", ha="center", va="center", fontsize=10.4, fontweight="bold", color="#1A202C", zorder=6)
    arrow(31.5, 45.6, 31.5, 40.4, "#1A202C", 1.4)
    gene_stack(26.8, 43.2, ["pyk", "ppdK"], label_side="left")

    ax.text(31.5, 39.0, "Pyruvate", ha="center", va="center", fontsize=10.9, fontweight="bold", color="#1A202C", zorder=6)

    # Left branch: Pyruvate -> Lactate (and out through left membrane / acid load)
    arrow(27.5, 39.0, 14.5, 39.0, "#1A202C", 1.4)
    gene_stack(20.5, 41.0, ["ldh", "lldD"], label_side="left")
    ax.text(10.5, 39.0, "Lactate ↓", ha="center", va="center", fontsize=10.4, fontweight="bold", color="#2B6CB0", zorder=6)
    ax.text(10.5, 36.8, "(6h pH +0.61**)", ha="center", va="center", fontsize=8.5, fontweight="bold", color="#2B6CB0", zorder=6)
    arrow(6.8, 36.5, 1.5, 36.5, "#2B6CB0", 1.3, ls="--")

    # Downward branch: Pyruvate -> Malate / OAA -> Fumarate -> Succinate -> Propionyl-CoA -> Propionate
    arrow(31.5, 37.6, 31.5, 32.8, "#1A202C", 1.5, both=True)
    gene_stack(36.5, 35.4, ["maeB", "mdh"], label_side="right")
    ax.text(31.5, 31.4, "Malate / OAA", ha="center", va="center", fontsize=10.1, fontweight="bold", color="#1A202C", zorder=6)

    arrow(26.2, 31.4, 17.0, 31.4, "#1A202C", 1.4)
    gene_stack(21.5, 33.4, ["fumC"], label_side="left")
    ax.text(11.5, 31.4, "Fumarate →\nSuccinate", ha="center", va="center", fontsize=9.7, fontweight="bold", color="#1A202C", zorder=6)
    gene_stack(11.5, 27.6, ["dcuB"], label_side="left")

    arrow(16.5, 29.8, 22.8, 25.5, "#1A202C", 1.4)
    ax.text(26.8, 25.0, "Propionyl-CoA", ha="center", va="center", fontsize=9.8, fontweight="bold", color="#1A202C", zorder=6)
    gene_stack(26.8, 28.0, ["mcmA", "epi"], label_side="left")

    # Propionyl-CoA -> Propionate (crossing right toward VFA exporter!)
    arrow(32.5, 25.0, 41.5, 25.0, "#B83A28", 1.7)
    gene_stack(37.5, 27.2, ["pct"], label_side="left")
    ax.text(44.2, 25.0, "Propionate ↑\n(30.7→38.7%)", ha="center", va="center", fontsize=9.7, fontweight="bold", color="#B83A28", zorder=7)

    # =========================================================================
    # SECTION 3 (MIDDLE-RIGHT SKY BLUE): Acetyl-CoA, Butyrate, Lipid & Bile Acid
    # =========================================================================
    ax.text(49.8, 63.1, "Acetyl-CoA, butyrate, lipid & bile-acid metabolism", fontsize=10.6, fontweight="bold", color="#1D5668", ha="left", va="center", zorder=5)

    # Pyruvate (x=31.5, y=39.0) -> Acetyl-CoA (x=56.0, y=54.5) via pdhA/porA
    arrow(35.2, 39.8, 51.0, 53.5, "#1A202C", 1.5)
    gene_stack(51.8, 47.0, ["pdhA", "porA", "pflD"], label_side="right")

    ax.text(56.0, 54.5, "Acetyl-CoA", ha="center", va="center", fontsize=10.9, fontweight="bold", color="#1A202C", zorder=6)

    # Acetate arm (up-right from Acetyl-CoA)
    arrow(61.2, 54.5, 73.5, 54.5, "#1A202C", 1.4)
    gene_stack(67.2, 56.6, ["pta", "ackA"], label_side="left")
    ax.text(78.5, 54.5, "Acetate", ha="center", va="center", fontsize=10.4, fontweight="bold", color="#1A202C", zorder=6)

    # Butyrate synthesis cascade (downward from Acetyl-CoA)
    arrow(59.8, 53.2, 66.2, 48.0, "#1A202C", 1.4)
    gene_stack(60.0, 50.2, ["atoB", "hbd"], label_side="left")
    ax.text(70.0, 47.0, "3-HB-CoA", ha="center", va="center", fontsize=9.9, fontweight="bold", color="#1A202C", zorder=6)

    arrow(70.0, 45.6, 70.0, 40.2, "#1A202C", 1.4)
    gene_stack(75.2, 43.0, ["crt", "bcd"], label_side="right")
    ax.text(70.0, 38.8, "Butyryl-CoA", ha="center", va="center", fontsize=9.9, fontweight="bold", color="#1A202C", zorder=6)

    arrow(70.0, 37.4, 70.0, 32.0, "#1A202C", 1.4)
    gene_stack(75.2, 34.8, ["atoD", "atoA", "buk"], label_side="right")
    ax.text(70.0, 30.2, "Butyrate ↓\n(16.9→9.2%)", ha="center", va="center", fontsize=9.9, fontweight="bold", color="#32297A", zorder=6)

    # Lipid & Bile-Acid remodeling sub-block (bottom-left of blue zone)
    ax.text(55.5, 41.2, "Microbial lipid &\nbile-acid genes", ha="center", va="center", fontsize=9.2, fontweight="bold", color="#2C5E8A", zorder=6)
    gene_stack(56.0, 35.2, ["fabD", "fabZ", "ohyA", "pldA"], label_side="left")

    ax.text(54.8, 24.4, "Conjugated BA", ha="center", va="center", fontsize=9.0, fontweight="bold", color="#744210", zorder=6)
    arrow(60.8, 24.4, 74.5, 24.4, "#1A202C", 1.4)
    gene_stack(67.6, 26.8, ["bsh", "hdhA", "baiB"], label_side="left")
    ax.text(79.8, 24.4, "Sec. BA ↓", ha="center", va="center", fontsize=9.4, fontweight="bold", color="#32297A", zorder=6)

    # Export arrows through right membrane cylinders to Portal Blood / Host Liver
    arrow(83.5, 44.5, 90.8, 44.5, "#B83A28", 1.8)
    arrow(83.5, 29.0, 90.8, 29.0, "#32297A", 1.6)

    # =========================================================================
    # SECTION 4 (FULL BOTTOM GREY STRIP): Methanogenesis (exact reference Panel D!)
    # =========================================================================
    ax.text(6.6, 20.2, r"Hydrogenotrophic methanogenesis ($\mathit{Methanobrevibacter\_A}$ 0.24×*)", fontsize=10.4, fontweight="bold", color="#2D3748", ha="left", va="center", zorder=5)

    # F420 + H2 -> F420H2 (left side, extra horizontal spacing so * never touches arrow)
    ax.text(9.0, 17.6, "F420", ha="center", va="center", fontsize=9.4, fontweight="bold", color="#1A202C", zorder=6)
    draw_h2_bubble(15.2, 17.6)
    arrow(12.6, 17.6, 12.6, 12.6, "#1A202C", 1.35)
    gene_stack(8.9, 15.1, ["frhA", "frhB", "frhG"], label_side="left")
    ax.text(12.6, 11.4, r"$\mathrm{F420H_2}$", ha="center", va="center", fontsize=9.4, fontweight="bold", color="#1A202C", zorder=6)

    # Upper methanogenesis horizontal chain (RIGHT -> LEFT, exact reference Panel D!)
    ax.text(83.5, 16.5, r"$\mathrm{CO_2}$", ha="center", va="center", fontsize=10.6, fontweight="bold", color="#1A202C", zorder=6)
    arrow(81.5, 16.5, 72.5, 16.5, "#1A202C", 1.35)
    gene_stack(77.5, 13.5, ["fwdA", "fwdB", "fwdC", "fwdD"], label_side="left")

    ax.text(66.5, 16.5, "Formyl-MFR", ha="center", va="center", fontsize=9.4, fontweight="bold", color="#1A202C", zorder=6)
    arrow(61.5, 16.5, 53.5, 16.5, "#1A202C", 1.35)
    gene_stack(57.5, 14.8, ["ftr"], label_side="left")

    ax.text(47.2, 16.5, "5-Formyl-H4MPT", ha="center", va="center", fontsize=9.2, fontweight="bold", color="#1A202C", zorder=6)
    arrow(41.0, 16.5, 34.5, 16.5, "#1A202C", 1.35)
    gene_stack(37.8, 14.8, ["mch"], label_side="left")

    ax.text(26.5, 16.5, "5,10-Methylene-H4MPT", ha="center", va="center", fontsize=9.2, fontweight="bold", color="#1A202C", zorder=6)
    gene_stack(26.5, 14.3, ["mtd"], label_side="left")

    # Turn down via mer (left) -> bottom chain LEFT -> RIGHT to CH4!
    arrow(20.5, 15.6, 20.5, 9.0, "#1A202C", 1.35)
    gene_stack(17.2, 12.6, ["mer"], label_side="left")

    ax.text(19.0, 7.6, "5-Methyl-H4MPT + CoM", ha="center", va="center", fontsize=9.2, fontweight="bold", color="#1A202C", zorder=6)
    arrow(28.5, 7.6, 41.5, 7.6, "#1A202C", 1.35)
    gene_stack(35.0, 11.2, ["mtrA", "mtrB", "mtrC", "mtrD"], label_side="left")

    ax.text(47.2, 7.6, "Methyl-CoM + CoB", ha="center", va="center", fontsize=9.2, fontweight="bold", color="#1A202C", zorder=6)
    arrow(54.2, 7.6, 66.5, 7.6, "#1A202C", 1.45)
    gene_stack(60.5, 10.6, ["mcrA", "mcrB", "mcrG"], label_side="left")

    ax.text(74.0, 7.6, r"$\mathrm{CH_4}$ ↓ + CoM-S-S-CoB", ha="center", va="center", fontsize=9.7, fontweight="bold", color="#32297A", zorder=6)
    draw_ch4_icon(82.8, 8.2)

    # Bacterial C1 / acetogen contrast badge (cdhD up!)
    gene_stack(83.2, 19.6, ["cdhD"], label_side="left")

    # =========================================================================
    # 5. RIGHT MARGIN: HOST PORTAL-LIVER RESPONSE SUMMARY + LOG2FC COLORBAR
    # =========================================================================
    # Colorbar at top-right (EXACT reference position!)
    cax = fig.add_axes([0.905, 0.72, 0.016, 0.16])
    cb = plt.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="vertical")
    cb.ax.set_title(r"$\mathrm{log_2}$ FC", fontsize=10.0, fontweight="bold", pad=6)
    cb.ax.tick_params(labelsize=8.8)
    ax.text(94.8, 54.5, "Left: SC100\nRight: SC300\n*P < 0.05\n**P < 0.01", ha="center", va="top", fontsize=8.5, color="#4A5568")

    # Compact Host Portal-Liver Box on right margin (harmonized with master palette!)
    ax.add_patch(FancyBboxPatch((90.8, 22.8), 8.4, 24.5, boxstyle="round,pad=0.2,rounding_size=1.2",
                                facecolor="#FBF4F0", edgecolor="#E6B8A8", lw=1.2, zorder=2))
    ax.text(95.0, 45.6, "Portal → Liver", ha="center", va="center", fontsize=9.4, fontweight="bold", color="#9C3A24", zorder=4)
    host_lines = [
        ("Prop. ↑", "#B8422B"),
        ("Butyrate ↓", "#1D5668"),
        ("TBA ↓***", "#9C3A24"),
        ("TC ↓***", "#9C3A24"),
        ("NEFA ↑*", "#236B58"),
        ("────────", "#CBD5E0"),
        ("PPAR ↑***", "#1D5668"),
        ("FAO ↑**", "#1D5668"),
        ("Chol. ↑**", "#1D5668"),
        (r"$\mathit{CPT1B}$/$\mathit{CPT2}$ ↑", "#236B58"),
        (r"$\mathit{FASN}$ ↓**", "#B8422B"),
    ]
    for li, (ht, hc) in enumerate(host_lines):
        ax.text(95.0, 43.2 - li * 1.85, ht, ha="center", va="center", fontsize=8.3, fontweight="bold", color=hc, zorder=4)

    # Top Figure Title
    ax.text(46.2, 69.8, "Genome-Resolved Ruminal Metabolic Pathway Remodelling",
            ha="center", va="center", fontsize=14.5, fontweight="bold", color="#1A202C")

    plt.savefig(os.path.join(OUT_SUITE, "Figure_5_Metabolic_Pathway_Map.pdf"), bbox_inches="tight", dpi=300)
    plt.savefig(os.path.join(OUT_SUITE, "Figure_5_Metabolic_Pathway_Map.png"), bbox_inches="tight", dpi=300)
    plt.close(fig)
    print("Saved Reference-Style Figure_5_Metabolic_Pathway_Map!")

if __name__ == "__main__":
    build_reference_style_fig5()
