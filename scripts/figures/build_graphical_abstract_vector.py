import os
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle, Ellipse, RegularPolygon, PathPatch
from matplotlib.path import Path
from matplotlib.transforms import Affine2D

mpl.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
mpl.rcParams["axes.unicode_minus"] = False
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42

OUT_SUB = r"D:\活酵母试验\iMetaOmics_投稿材料_20261207_方案B升级版\05_Submission_Documents"
OUT_SUITE = r"D:\活酵母试验\方案B_深度升级分析_20261207\Final_Figures_Upgraded"

# Master Paper 1 Palette (Flat Vector, Zero AI Gradients)
EMERALD = "#1E5A44"
MINT = "#3FA776"
TEAL = "#1D5668"
TERRA = "#B8422B"
SLATE = "#8C96A0"
INK = "#1F2937"
BG_MINT = "#F3F8F5"
BG_TEAL = "#F4F7F9"
BG_TERRA = "#FDF5F3"
OCHRE = "#D99B26"

def draw_rod(ax, cx, cy, length=3.8, width=1.15, angle=25, face=MINT, edge=EMERALD, alpha=1.0, zorder=5):
    """Crisp flat-vector bacterial rod (capsule) with inner nucleoid line."""
    t = Affine2D().rotate_deg_around(cx, cy, angle) + ax.transData
    patch = FancyBboxPatch(
        (cx - length / 2, cy - width / 2), length, width,
        boxstyle=f"round,pad=0.0,rounding_size={width / 2}",
        facecolor=face, edgecolor=edge, lw=1.0, alpha=alpha, transform=t, zorder=zorder
    )
    ax.add_patch(patch)
    # Minimal flat inner nucleoid stroke
    ax.plot([cx - length * 0.25, cx + length * 0.25], [cy, cy],
            color="white", lw=0.85, alpha=0.55 * alpha, solid_capstyle="round", transform=t, zorder=zorder + 0.1)

def draw_coccobacillus(ax, cx, cy, r=0.85, face="#CBD5E0", edge=SLATE, alpha=0.85, zorder=5):
    """Crisp flat-vector methanogen coccobacillus pair."""
    ax.add_patch(Circle((cx - r * 0.55, cy), r, facecolor=face, edgecolor=edge, lw=0.95, alpha=alpha, zorder=zorder))
    ax.add_patch(Circle((cx + r * 0.55, cy + r * 0.15), r * 0.92, facecolor=face, edgecolor=edge, lw=0.95, alpha=alpha, zorder=zorder))

def draw_pill_badge(ax, cx, cy, w, h, text, face, edge, text_col="white", fontsize=8.8, zorder=7):
    ax.add_patch(FancyBboxPatch(
        (cx - w / 2, cy - h / 2), w, h,
        boxstyle="round,pad=0.0,rounding_size=1.1",
        facecolor=face, edgecolor=edge, lw=1.0, zorder=zorder
    ))
    ax.text(cx, cy, text, ha="center", va="center", fontsize=fontsize, fontweight="bold", color=text_col, zorder=zorder + 1)

def draw_gene_tile(ax, x, y, w, h, gene_text, face, edge=INK, text_col="white", fontsize=8.2, zorder=7):
    """Figure_7-style flat-vector mini gene tile."""
    ax.add_patch(FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.0,rounding_size=0.45",
        facecolor=face, edgecolor=edge, lw=0.85, zorder=zorder
    ))
    ax.text(x + w / 2, y + h / 2, gene_text, ha="center", va="center",
            fontsize=fontsize, fontweight="bold", color=text_col, zorder=zorder + 1)

def draw_arrow(ax, x1, y1, x2, y2, col=INK, lw=1.4, ls="-", rad=0.0, head=5.5, zorder=6):
    ax.add_patch(FancyArrowPatch(
        (x1, y1), (x2, y2),
        arrowstyle=f"-|>,head_length={head},head_width={head * 0.55}",
        connectionstyle=f"arc3,rad={rad}",
        color=col, lw=lw, linestyle=ls, zorder=zorder
    ))

def draw_erythrocyte(ax, cx, cy, rx=1.45, ry=0.72, angle=8, zorder=5):
    """Flat-vector biconcave red blood cell."""
    ax.add_patch(Ellipse((cx, cy), rx * 2, ry * 2, angle=angle,
                         facecolor="#D9534F", edgecolor="#8F2824", lw=0.9, zorder=zorder))
    ax.add_patch(Ellipse((cx, cy), rx * 1.05, ry * 0.85, angle=angle,
                         facecolor="#F2A39E", edgecolor="none", zorder=zorder + 0.1))

def build_graphical_abstract():
    # 16:9 widescreen (14 x 7.5 in), pure white background, NO top banner title, NO outer border
    fig, ax = plt.subplots(figsize=(14.0, 7.5), facecolor="white")
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 53.57)
    ax.set_aspect("equal")
    ax.axis("off")

    # =========================================================================
    # ZONE 1 (LEFT, x=2..36): RUMEN MICROBIOME & METABOLIC CARBON FORK
    # =========================================================================
    ax.text(18.5, 51.2, "Rumen Microbiome", ha="center", va="center",
            fontsize=12.0, fontweight="bold", color=EMERALD)

    # Double-line flat-vector Rumen Lumen circle
    rx, ry, r_out, r_in = 18.5, 33.0, 15.6, 14.3
    ax.add_patch(Circle((rx, ry), r_out, facecolor="#E6F2EC", edgecolor=EMERALD, lw=1.35, zorder=1))
    ax.add_patch(Circle((rx, ry), r_in, facecolor="#FFFFFF", edgecolor=MINT, lw=0.9, zorder=2))

    # Subtle internal horizontal divider separating selected top niche vs depleted bottom niche
    ax.plot([rx - 13.0, rx + 13.0], [ry - 1.2, ry - 1.2], color="#CBD5E0", lw=0.9, ls="--", zorder=3)

    # --- Top half of Lumen: Prevotella Ecotype I ↑ + Hexagonal Polysaccharide Chain ---
    # Polysaccharide chain (5 flat hexagons with glycosidic bonds)
    hex_pts = [(10.2, 41.2), (12.8, 42.4), (15.4, 41.2), (18.0, 42.4), (21.6, 41.0)]
    for i in range(3):
        ax.plot([hex_pts[i][0], hex_pts[i + 1][0]], [hex_pts[i][1], hex_pts[i + 1][1]],
                color=INK, lw=1.2, zorder=4)
    # Dashed cleaved link between hex 3 and 4
    ax.plot([hex_pts[3][0] + 0.8, hex_pts[4][0] - 0.8], [hex_pts[3][1] - 0.3, hex_pts[4][1] + 0.3],
            color=TERRA, lw=1.1, ls=":", zorder=4)
    hex_cols = [TEAL, TERRA, TEAL, MINT, TERRA]
    for (hx, hy), hc in zip(hex_pts, hex_cols):
        ax.add_patch(RegularPolygon((hx, hy), numVertices=6, radius=1.12, orientation=np.pi / 6,
                                    facecolor=hc, edgecolor=INK, lw=0.85, zorder=5))
    # Cleavage arrow + GH16/10/43 tag
    draw_arrow(ax, 19.6, 38.6, 19.8, 41.5, col=TERRA, lw=1.3, head=4.5, zorder=6)
    ax.text(24.6, 39.2, "GH16 / 10 / 43", ha="center", va="center",
            fontsize=7.6, fontweight="bold", color=TERRA,
            bbox=dict(boxstyle="round,pad=0.2", fc=BG_TERRA, ec=TERRA, lw=0.7), zorder=6)

    # Emerald rod bacteria (Prevotella Ecotype I ↑)
    draw_rod(ax, 10.6, 35.8, length=3.9, width=1.15, angle=16, face=MINT, edge=EMERALD)
    draw_rod(ax, 15.2, 34.4, length=4.1, width=1.2, angle=-14, face=EMERALD, edge=INK)
    draw_rod(ax, 22.8, 35.4, length=3.8, width=1.15, angle=22, face=MINT, edge=EMERALD)
    draw_rod(ax, 27.6, 34.5, length=3.6, width=1.1, angle=-20, face=EMERALD, edge=INK)
    ax.text(18.5, 45.2, r"$\mathit{Prevotella}$ Ecotype I ↑", ha="center", va="center",
            fontsize=9.3, fontweight="bold", color=EMERALD, zorder=6)

    # --- Bottom half of Lumen: Depleted Ecotype II ↓ (left) & Methanobrevibacter_A ↓ (right) ---
    draw_rod(ax, 11.4, 28.6, length=3.2, width=0.98, angle=-18, face="#CBD5E0", edge=SLATE, alpha=0.85)
    draw_rod(ax, 14.8, 27.0, length=3.0, width=0.92, angle=14, face="#E2E8F0", edge=SLATE, alpha=0.85)
    ax.text(13.2, 23.6, "Ecotype II ↓\n" + r"($\mathit{epi}$ / GH77 ↓)", ha="center", va="center",
            fontsize=7.3, fontweight="bold", color="#4A5568", zorder=6)

    draw_coccobacillus(ax, 23.0, 28.7, r=0.76, face="#CBD5E0", edge=SLATE)
    draw_coccobacillus(ax, 26.0, 27.3, r=0.70, face="#E2E8F0", edge=SLATE)
    ax.text(23.8, 23.6, r"$\mathit{Methanobrevibacter\_A}$ ↓" + "\n" + r"($\mathrm{CH_4}$ ↓)", ha="center", va="center",
            fontsize=7.0, fontweight="bold", color="#4A5568", zorder=6)

    # --- Below Rumen Ring: Metabolic Carbon Switch Fork ---
    # Downward arrow from Rumen Lumen to Switch Box
    draw_arrow(ax, 18.5, 17.3, 18.5, 13.8, col=EMERALD, lw=1.6, head=5.5)
    ax.add_patch(FancyBboxPatch((3.0, 2.2), 31.0, 11.2, boxstyle="round,pad=0.0,rounding_size=1.4",
                                facecolor=BG_MINT, edgecolor=EMERALD, lw=1.15, zorder=2))
    ax.text(18.5, 11.6, "Fermentation & Bile-Acid Remodelling", ha="center", va="center",
            fontsize=8.6, fontweight="bold", color=EMERALD, zorder=4)

    # 2x2 crisp directional badges inside Switch Box
    draw_pill_badge(ax, 10.8, 8.2, 13.6, 2.7, "Propionate ↑", TERRA, INK, "white", fontsize=8.4)
    draw_pill_badge(ax, 26.2, 8.2, 13.6, 2.7, "Butyrate ↓", TEAL, INK, "white", fontsize=8.4)
    draw_pill_badge(ax, 10.8, 4.5, 13.6, 2.7, "Rumen pH ↑", MINT, EMERALD, "white", fontsize=8.4)
    draw_pill_badge(ax, 26.2, 4.5, 13.6, 2.7, r"$\mathit{bsh}$ / $\mathit{hdhA}$ ↓", SLATE, INK, "white", fontsize=8.4)

    # =========================================================================
    # ZONE 2 (CENTER, x=36..62): PORTAL CIRCULATION & CAUSAL MEDIATION
    # =========================================================================
    ax.text(49.2, 51.2, "Portal Circulation", ha="center", va="center",
            fontsize=12.0, fontweight="bold", color=TERRA)

    # Horizontal Portal Blood Vessel (flat parallel endothelial walls)
    vx1, vx2, vy_bot, vy_top = 36.2, 62.2, 27.6, 38.4
    wall_t = 1.35
    # Bloodstream interior
    ax.add_patch(patches.Rectangle((vx1, vy_bot + wall_t), vx2 - vx1, (vy_top - vy_bot) - 2 * wall_t,
                                   facecolor="#FFF7F5", edgecolor="none", zorder=1))
    # Top & bottom endothelial walls
    ax.add_patch(patches.Rectangle((vx1, vy_top - wall_t), vx2 - vx1, wall_t,
                                   facecolor="#F5CFC7", edgecolor=TERRA, lw=1.0, zorder=2))
    ax.add_patch(patches.Rectangle((vx1, vy_bot), vx2 - vx1, wall_t,
                                   facecolor="#F5CFC7", edgecolor=TERRA, lw=1.0, zorder=2))
    # Endothelial cell junction ticks
    for ex in np.linspace(vx1 + 3.2, vx2 - 3.2, 6):
        ax.plot([ex, ex], [vy_top - wall_t, vy_top], color=TERRA, lw=0.75, zorder=3)
        ax.plot([ex, ex], [vy_bot, vy_bot + wall_t], color=TERRA, lw=0.75, zorder=3)

    # Flat-vector erythrocytes inside vessel
    for ecx, ecy, ang in [(40.2, 34.4, 10), (44.8, 31.2, -8), (49.6, 34.8, 5), (54.4, 31.4, 12), (58.6, 34.2, -6)]:
        draw_erythrocyte(ax, ecx, ecy, rx=1.4, ry=0.68, angle=ang, zorder=4)

    # Sleek directional flow arrows inside vessel
    draw_arrow(ax, 37.0, 33.0, 42.6, 33.0, col=TERRA, lw=1.5, head=5.0, zorder=5)
    draw_arrow(ax, 46.5, 33.0, 52.3, 33.0, col=TERRA, lw=1.5, head=5.0, zorder=5)
    draw_arrow(ax, 56.0, 33.0, 61.6, 33.0, col=TERRA, lw=1.5, head=5.0, zorder=5)

    # Metabolite badges ABOVE vessel (VFAs)
    draw_pill_badge(ax, 42.8, 43.2, 11.4, 2.9, "Propionate ↑", TERRA, INK, "white", fontsize=8.4)
    draw_pill_badge(ax, 55.6, 43.2, 11.4, 2.9, "Butyrate ↓", TEAL, INK, "white", fontsize=8.4)
    ax.plot([42.8, 42.8], [38.5, 41.6], color=TERRA, lw=1.0, ls=":", zorder=3)
    ax.plot([55.6, 55.6], [38.5, 41.6], color=TEAL, lw=1.0, ls=":", zorder=3)

    # Metabolite badges BELOW vessel (Circulating lipids/bile acids)
    draw_pill_badge(ax, 42.8, 22.8, 11.4, 2.9, "Serum TBA ↓", TEAL, INK, "white", fontsize=8.4)
    draw_pill_badge(ax, 55.6, 22.8, 11.4, 2.9, "Serum TC ↓", TEAL, INK, "white", fontsize=8.4)
    ax.plot([42.8, 42.8], [24.4, 27.5], color=TEAL, lw=1.0, ls=":", zorder=3)
    ax.plot([55.6, 55.6], [24.4, 27.5], color=TEAL, lw=1.0, ls=":", zorder=3)

    # Connection arrows from Rumen to Vessel & Vessel to Hepatocyte
    draw_arrow(ax, 34.2, 33.0, 36.2, 33.0, col=EMERALD, lw=1.8, head=5.5, zorder=6)

    # Causal Mediation Pill Badge (bottom center)
    ax.add_patch(FancyBboxPatch((37.4, 4.2), 23.6, 9.2, boxstyle="round,pad=0.0,rounding_size=1.8",
                                facecolor=EMERALD, edgecolor=INK, lw=1.2, zorder=5))
    ax.text(49.2, 10.6, "Bootstrap Causal Mediation", ha="center", va="center",
            fontsize=8.8, fontweight="bold", color="#D1FAE5", zorder=6)
    ax.text(49.2, 7.6, r"51.6% → $\mathit{CPT1B}$ (P = 0.012)", ha="center", va="center",
            fontsize=9.4, fontweight="bold", color="white", zorder=6)
    ax.text(49.2, 5.4, r"61.3% → $\mathit{FASN}$ (P = 0.049)", ha="center", va="center",
            fontsize=8.2, fontweight="bold", color="#A7F3D0", zorder=6)
    # Subtle dashed arrows linking Switch -> Mediation -> Hepatocyte
    draw_arrow(ax, 34.2, 8.2, 37.2, 8.2, col=EMERALD, lw=1.3, ls="--", head=4.5, zorder=5)
    draw_arrow(ax, 61.2, 8.2, 64.2, 8.2, col=EMERALD, lw=1.3, ls="--", head=4.5, zorder=5)

    # =========================================================================
    # ZONE 3 (RIGHT, x=64..98): HEPATOCYTE ORGANELLES & LIPID REPROGRAMMING
    # =========================================================================
    ax.text(81.0, 51.2, "Hepatocyte Reprogramming", ha="center", va="center",
            fontsize=12.0, fontweight="bold", color=TEAL)

    # Double-line flat-vector Hepatocyte Plasma Membrane
    ax.add_patch(FancyBboxPatch((64.4, 2.2), 33.4, 46.2, boxstyle="round,pad=0.0,rounding_size=3.2",
                                facecolor="#EBF2F4", edgecolor=TEAL, lw=1.35, zorder=1))
    ax.add_patch(FancyBboxPatch((65.6, 3.4), 31.0, 43.8, boxstyle="round,pad=0.0,rounding_size=2.4",
                                facecolor="#FFFFFF", edgecolor="#A8CED8", lw=0.95, zorder=2))

    # Membrane transporter cylinder on left wall of hepatocyte (centered symmetrically around y=33.0!)
    ax.add_patch(FancyBboxPatch((63.2, 33.65), 3.4, 1.05, boxstyle="round,pad=0.0,rounding_size=0.4",
                                facecolor=TERRA, edgecolor=INK, lw=0.85, zorder=6))
    ax.add_patch(FancyBboxPatch((63.2, 31.30), 3.4, 1.05, boxstyle="round,pad=0.0,rounding_size=0.4",
                                facecolor=TERRA, edgecolor=INK, lw=0.85, zorder=6))
    draw_arrow(ax, 62.2, 33.0, 68.0, 33.0, col=TERRA, lw=1.6, head=5.2, zorder=7)

    # --- Organelle 1 (Top): Mitochondrion (β-Oxidation ↑) ---
    ax.add_patch(FancyBboxPatch((67.2, 34.8), 27.8, 11.2, boxstyle="round,pad=0.0,rounding_size=1.4",
                                facecolor=BG_TERRA, edgecolor="#E6B8A8", lw=0.9, zorder=3))
    # Flat-vector Mitochondrion (double oval + geometric cristae wave)
    mx, my = 73.6, 40.4
    ax.add_patch(Ellipse((mx, my), 10.2, 5.8, facecolor="#F5CFC7", edgecolor=TERRA, lw=1.25, zorder=4))
    ax.add_patch(Ellipse((mx, my), 8.6, 4.4, facecolor="#FFF7F5", edgecolor=TERRA, lw=0.85, zorder=5))
    # Geometric cristae wave inside mitochondrion
    cx_w = np.linspace(mx - 3.6, mx + 3.6, 60)
    cy_w = my + 1.35 * np.sin((cx_w - mx) * 2.55)
    ax.plot(cx_w, cy_w, color=TERRA, lw=1.15, zorder=6)
    ax.text(mx, 36.1, "Mitochondrion", ha="center", va="center", fontsize=7.8, fontweight="bold", color=TERRA, zorder=6)

    # Right side of Mitochondrion box: β-Oxidation ↑ + mini gene tiles
    ax.text(87.0, 43.8, "β-Oxidation ↑", ha="center", va="center", fontsize=9.2, fontweight="bold", color=TERRA, zorder=6)
    draw_gene_tile(ax, 80.6, 39.8, 6.0, 2.5, r"$\mathit{CPT1B}$", TERRA, INK, "white", fontsize=8.0)
    draw_gene_tile(ax, 87.3, 39.8, 6.0, 2.5, r"$\mathit{CPT2}$", TERRA, INK, "white", fontsize=8.0)
    draw_gene_tile(ax, 82.8, 36.4, 8.2, 2.5, r"$\mathit{HMGCS2}$", "#D97559", INK, "white", fontsize=8.0)

    # --- Organelle 2 (Middle): Nucleus + DNA Double Helix (PPAR ↑ & Cholesterol ↑) ---
    ax.add_patch(FancyBboxPatch((67.2, 19.8), 27.8, 13.4, boxstyle="round,pad=0.0,rounding_size=1.4",
                                facecolor=BG_TEAL, edgecolor="#B8D4DC", lw=0.9, zorder=3))
    nx, ny = 73.6, 26.8
    ax.add_patch(Circle((nx, ny), 4.7, facecolor="#E1EFF3", edgecolor=TEAL, lw=1.25, ls="--", zorder=4))
    ax.add_patch(Circle((nx, ny), 3.9, facecolor="#FFFFFF", edgecolor="#7FAEC0", lw=0.8, zorder=5))
    # Geometric sine-wave DNA double helix inside nucleus
    dx_h = np.linspace(nx - 2.8, nx + 2.8, 50)
    dy1 = ny + 1.15 * np.sin((dx_h - nx) * 1.45)
    dy2 = ny - 1.15 * np.sin((dx_h - nx) * 1.45)
    for rx_i in np.linspace(nx - 2.3, nx + 2.3, 9):
        ry1 = ny + 1.15 * np.sin((rx_i - nx) * 1.45)
        ry2 = ny - 1.15 * np.sin((rx_i - nx) * 1.45)
        ax.plot([rx_i, rx_i], [ry1, ry2], color="#94A3B8", lw=0.8, zorder=5.5)
    ax.plot(dx_h, dy1, color=TEAL, lw=1.4, zorder=6)
    ax.plot(dx_h, dy2, color=MINT, lw=1.4, zorder=6)
    ax.text(nx, 20.9, "Nucleus", ha="center", va="center", fontsize=7.8, fontweight="bold", color=TEAL, zorder=6)

    # Right side of Nucleus box: PPAR ↑ & Cholesterol ↑
    ax.text(87.0, 30.8, "Nuclear Signaling", ha="center", va="center", fontsize=8.6, fontweight="bold", color=TEAL, zorder=6)
    draw_pill_badge(ax, 87.0, 27.3, 12.6, 2.9, "PPAR Signaling ↑", EMERALD, INK, "white", fontsize=8.2)
    draw_pill_badge(ax, 87.0, 23.0, 12.6, 2.9, "Cholesterol ↑", TEAL, INK, "white", fontsize=8.2)

    # --- Organelle 3 (Bottom): Lipid Droplet Cluster (Lipogenesis ↓ & APOA4 ↑) ---
    ax.add_patch(FancyBboxPatch((67.2, 4.8), 27.8, 13.4, boxstyle="round,pad=0.0,rounding_size=1.4",
                                facecolor="#FCF8F0", edgecolor="#E6D2A8", lw=0.9, zorder=3))
    # Flat-vector Lipid Droplet Cluster
    droplets = [
        (72.0, 11.4, 2.7, "#F2C97D"),
        (75.5, 13.0, 1.9, "#E6AB02"),
        (75.8, 9.6, 2.1, "#E8B968"),
        (71.2, 14.2, 1.25, "#F7DC9F"),
    ]
    for dcx, dcy, dr, dcol in droplets:
        ax.add_patch(Circle((dcx, dcy), dr, facecolor=dcol, edgecolor=INK, lw=0.95, zorder=5))
        # Crisp flat specular dot
        ax.add_patch(Circle((dcx - dr * 0.35, dcy + dr * 0.35), dr * 0.22,
                            facecolor="white", edgecolor="none", alpha=0.7, zorder=6))
    ax.text(73.6, 6.2, "Lipid Droplets", ha="center", va="center", fontsize=7.8, fontweight="bold", color="#9C6B14", zorder=6)

    # Right side of Lipid Droplet box: Lipogenesis ↓ (FASN, ELOVL6) & APOA4 ↑
    ax.text(87.0, 15.8, "Lipogenesis ↓", ha="center", va="center", fontsize=9.2, fontweight="bold", color=TEAL, zorder=6)
    draw_gene_tile(ax, 80.5, 11.7, 6.0, 2.5, r"$\mathit{FASN}$", TEAL, INK, "white", fontsize=8.0)
    draw_gene_tile(ax, 87.2, 11.7, 6.3, 2.5, r"$\mathit{ELOVL6}$", TEAL, INK, "white", fontsize=7.8)
    draw_gene_tile(ax, 82.6, 7.2, 8.8, 2.7, r"$\mathit{APOA4}$ ↑", MINT, EMERALD, "white", fontsize=8.4)

    # Clean internal signaling arrows inside hepatocyte from membrane entry (68.0, 33.0)
    draw_arrow(ax, 66.8, 34.0, 68.5, 38.5, col=TERRA, lw=1.2, rad=-0.2, head=4.2, zorder=7)
    draw_arrow(ax, 66.8, 31.8, 68.7, 28.0, col=TEAL, lw=1.2, rad=0.18, head=4.2, zorder=7)

    # Save 300 DPI PNG + True Vector PDF to both locations
    for out_dir in (OUT_SUB, OUT_SUITE):
        os.makedirs(out_dir, exist_ok=True)
        plt.savefig(os.path.join(out_dir, "Graphical_Abstract.pdf"), bbox_inches="tight", dpi=300, facecolor="white")
        plt.savefig(os.path.join(out_dir, "Graphical_Abstract.png"), bbox_inches="tight", dpi=300, facecolor="white")
    plt.close(fig)
    print("Saved pure-vector Graphical_Abstract.png and Graphical_Abstract.pdf!")

if __name__ == "__main__":
    build_graphical_abstract()
