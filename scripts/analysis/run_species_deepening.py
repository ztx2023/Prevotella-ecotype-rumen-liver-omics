import os
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from scipy.stats import kruskal, spearmanr
from statsmodels.stats.multitest import multipletests

mpl.rcParams["font.sans-serif"] = ["Arial", "DejaVu Sans"]
mpl.rcParams["axes.unicode_minus"] = False
mpl.rcParams["xtick.labelsize"] = 10.2
mpl.rcParams["ytick.labelsize"] = 10.2
mpl.rcParams["pdf.fonttype"] = 42
mpl.rcParams["ps.fonttype"] = 42

OUT_DIR = r"D:\活酵母试验\方案B_深度升级分析_20261207"
DATA_DIR = os.path.join(OUT_DIR, "data")
FIG_DIR = os.path.join(OUT_DIR, "Final_Figures_Upgraded")

np.random.seed(20261207)

# =============================================================================
# 1. Load matched datasets (45 lambs)
# =============================================================================
pheno = pd.read_excel(r"D:\活酵母试验\活酵母常规数据.xlsx").set_index("SampleID")
pheno["Prop_pct"] = pheno["Propionate (mmol/L)"] / pheno["Total VFA (mmol/L)"] * 100.0
pheno["But_pct"] = pheno["Butyrate (mmol/L)"] / pheno["Total VFA (mmol/L)"] * 100.0
samples = list(pheno.index)
groups = pheno["Group"]
idx_c, idx_1, idx_3 = (groups == "CON").values, (groups == "SC100").values, (groups == "SC300").values

mag = pd.read_csv(r"D:\活酵母试验\数据分析\MAG_level\data\MAG_TPM.csv", index_col=0)[samples]
mag.index = mag.index.astype(str).str.replace(".fa", "", regex=False)

tax = pd.read_csv(r"D:\活酵母试验\数据分析\input\taxonomy.csv")
tax["MAG"] = tax[tax.columns[0]].astype(str).str.replace(".fa", "", regex=False)
tax = tax.set_index("MAG")
sp_map = tax["Species"].reindex(mag.index).fillna("Unclassified").replace({"s__": "Unclassified"})
sp_clean = sp_map.str.replace("s__", "", regex=False)

cazy = pd.read_csv(r"D:\活酵母试验\宏基因组\genome_cazy.xls", sep="\t", index_col=0)
cazy.index = cazy.index.astype(str).str.replace(".fa", "", regex=False)
cazy.columns = [c.replace(".hmm", "").split("_")[0] for c in cazy.columns]
cazy = cazy.T.groupby(level=0).sum().T

target_kos = ["K00029", "K01026", "K00016", "K01715", "K01034", "K01442", "K00076", "K00399"]
kegg_hdr = pd.read_csv(r"D:\活酵母试验\宏基因组\genome_kegg.xls", sep="\t", nrows=0).columns.tolist()
use_kos = [kegg_hdr[0]] + [k for k in target_kos if k in kegg_hdr]
kegg = pd.read_csv(r"D:\活酵母试验\宏基因组\genome_kegg.xls", sep="\t", usecols=use_kos, index_col=0)
kegg.index = kegg.index.astype(str).str.replace(".fa", "", regex=False)

# =============================================================================
# 2. Species-level Functional Carrier Attribution across 9 Key Pathways
# =============================================================================
beta_fams = [c for c in ["GH16", "GH17", "GH55", "GH64", "GH81"] if c in cazy.columns]
hemi_fams = [c for c in ["GH10", "GH11", "GH26", "GH28", "GH30", "GH31", "GH35", "GH36", "GH39", "GH43", "GH51", "GH53", "GH67", "GH74", "GH78", "GH95", "GH115", "GH120"] if c in cazy.columns]

common_cz = cazy.index.intersection(mag.index)
common_kg = kegg.index.intersection(mag.index)

pathway_defs = {
    "Beta-glucan GH": (cazy.loc[common_cz, beta_fams].sum(axis=1), common_cz),
    "Hemicellulose GH": (cazy.loc[common_cz, hemi_fams].sum(axis=1), common_cz),
    "maeB (Prop.)": (kegg.loc[common_kg, "K00029"], common_kg),
    "pct (Prop.)": (kegg.loc[common_kg, "K01026"], common_kg),
    "ldh (Lactate)": (kegg.loc[common_kg, "K00016"], common_kg),
    "crt (Butyrate)": (kegg.loc[common_kg, "K01715"], common_kg),
    "atoD (Butyrate)": (kegg.loc[common_kg, "K01034"], common_kg),
    "bsh (Bile acid)": (kegg.loc[common_kg, "K01442"], common_kg),
    "hdhA (Bile acid)": (kegg.loc[common_kg, "K00076"], common_kg),
    "mcrA (Methane)": (kegg.loc[common_kg, "K00399"], common_kg),
}

# Species TPM matrix (named species only for clean interpretation)
sp_tpm = mag.groupby(sp_clean).sum()
sp_diff = pd.read_csv(os.path.join(DATA_DIR, "species_differential.csv"))
sp_diff["Species_clean"] = sp_diff["Species"].str.replace("s__", "", regex=False)
sp_diff_idx = sp_diff.set_index("Species_clean")

carrier_rows = []
share_matrix = {}  # pathway -> Series(species -> % share in SC100+SC300)
for pname, (copy_ser, idx_m) in pathway_defs.items():
    # Mean MAG TPM in CON vs Supplemented (SC100+SC300)
    m_con = mag.loc[idx_m].iloc[:, idx_c].mean(axis=1)
    m_sup = mag.loc[idx_m].iloc[:, idx_1 | idx_3].mean(axis=1)
    c_con = (copy_ser * m_con).groupby(sp_clean.loc[idx_m]).sum()
    c_sup = (copy_ser * m_sup).groupby(sp_clean.loc[idx_m]).sum()
    tot_con = c_con.sum() + 1e-12
    tot_sup = c_sup.sum() + 1e-12
    pct_sup = (c_sup / tot_sup * 100.0).sort_values(ascending=False)
    pct_con = (c_con / tot_con * 100.0)
    share_matrix[pname] = pct_sup
    # Record top 8 named species per pathway
    named_top = pct_sup[pct_sup.index != "Unclassified"].head(8)
    for sp_name, sh_sup in named_top.items():
        sh_con = float(pct_con.get(sp_name, 0.0))
        lfc1 = float(sp_diff_idx.loc[sp_name, "log2FC_100"]) if sp_name in sp_diff_idx.index else np.nan
        lfc3 = float(sp_diff_idx.loc[sp_name, "log2FC_300"]) if sp_name in sp_diff_idx.index else np.nan
        kwq = float(sp_diff_idx.loc[sp_name, "KW_q"]) if sp_name in sp_diff_idx.index else np.nan
        carrier_rows.append((pname, sp_name, sh_con, float(sh_sup), lfc1, lfc3, kwq))

df_carriers = pd.DataFrame(carrier_rows, columns=["Pathway", "Species", "Share_CON_pct", "Share_Sup_pct", "log2FC_100", "log2FC_300", "Species_KW_q"])
df_carriers.to_csv(os.path.join(DATA_DIR, "species_functional_carriers.csv"), index=False)

# =============================================================================
# 3. Treatment-Adjusted Species <-> Rumen / Serum / Liver Correlations
# =============================================================================
# Pick 16 focal species: top carrier species + top differential Prevotella/Methanobrevibacter/Sodaliphilus
top_carrier_sp = (
    df_carriers.groupby("Species")["Share_Sup_pct"].max().sort_values(ascending=False).head(12).index.tolist()
)
extra_focal = [
    "Prevotella sp900322095", "Prevotella ruminicola", "Prevotella sp902789415", "Prevotella sp900314365",
    "Prevotella sp017623155", "Prevotella sp947169245", "Methanobrevibacter_A sp017434555"
]
focal_species = []
for s in extra_focal + top_carrier_sp:
    if s in sp_tpm.index and s not in focal_species:
        focal_species.append(s)
focal_species = focal_species[:16]

# Load liver features
liver_df = pd.read_csv(os.path.join(DATA_DIR, "liver_pathway_gene_features.csv"), index_col=0).loc[samples]
host_df = pd.DataFrame(index=samples)
host_df["pH 6h"] = pheno["pH-6h"]
host_df["ADF dig"] = pheno["ADF digestibility, %"]
host_df["EE dig"] = pheno["EE digestibility, %"]
host_df["Prop %"] = pheno["Prop_pct"]
host_df["But %"] = pheno["But_pct"]
host_df["Serum TBA"] = pheno["TBA (μmol/L)"]
host_df["Serum TC"] = pheno["TC (mmol/L)"]
host_df["Serum NEFA"] = pheno["NEFA (mmol/L)"]
host_df["Serum FAS"] = pheno["FAS (U/mL)"]
host_df["Liver PPAR"] = liver_df["Liver_PPAR"]
host_df["Liver FA Deg"] = liver_df["Liver_FA_Degrad"]
host_df["Liver FA Syn"] = liver_df["Liver_FA_Biosyn"]
host_df["Liver Chol"] = liver_df["Liver_Cholesterol"]
host_df["Liver Glycerol"] = liver_df["Liver_Glycerolipid"]
if "Gene_CPT1B" in liver_df.columns:
    host_df["Liver CPT1B"] = liver_df["Gene_CPT1B"]
if "Gene_FASN" in liver_df.columns:
    host_df["Liver FASN"] = liver_df["Gene_FASN"]

g_dummies = pd.get_dummies(groups, drop_first=True, dtype=float)
X_des = np.column_stack([np.ones(len(samples)), g_dummies.values])
P_proj = X_des @ np.linalg.pinv(X_des)
grp_indices = [np.where(groups.values == g)[0] for g in ["CON", "SC100", "SC300"]]

def adj_spearman_perm(a, b, n_perm=999):
    ra = pd.Series(a).rank().values
    rb = pd.Series(b).rank().values
    ea = ra - P_proj @ ra
    eb = rb - P_proj @ rb
    denom = np.linalg.norm(ea) * np.linalg.norm(eb)
    if denom == 0:
        return 0.0, 1.0
    r_obs = float(np.dot(ea, eb) / denom)
    cnt = 0
    for _ in range(n_perm):
        rb_p = rb.copy()
        for gi in grp_indices:
            rb_p[gi] = np.random.permutation(rb_p[gi])
        eb_p = rb_p - P_proj @ rb_p
        rp = float(np.dot(ea, eb_p) / (np.linalg.norm(ea) * np.linalg.norm(eb_p)))
        if abs(rp) >= abs(r_obs):
            cnt += 1
    return r_obs, (cnt + 1) / (n_perm + 1)

corr_rows = []
for sp_name in focal_species:
    sv = sp_tpm.loc[sp_name].values
    for hcol in host_df.columns:
        hv = host_df[hcol].values
        r_raw, p_raw = spearmanr(sv, hv)
        r_adj, p_adj = adj_spearman_perm(sv, hv, n_perm=999)
        corr_rows.append((sp_name, hcol, r_raw, p_raw, r_adj, p_adj))
df_sp_corr = pd.DataFrame(corr_rows, columns=["Species", "Host_Trait", "r_raw", "p_raw", "r_adj", "p_adj"])
df_sp_corr["q_adj"] = multipletests(df_sp_corr["p_adj"], method="fdr_bh")[1]
df_sp_corr.to_csv(os.path.join(DATA_DIR, "species_host_correlations.csv"), index=False)

# =============================================================================
# 4. Render Publication-Grade Species-Level Carrier + Host Association Figure
# =============================================================================
fig = plt.figure(figsize=(17.2, 8.8), facecolor="white")
gs = fig.add_gridspec(1, 2, width_ratios=[0.85, 1.35], wspace=0.38)

# --- Panel A: Species-level Pathway Carrier Bubble Matrix ---
ax_a = fig.add_subplot(gs[0, 0])
p_names = list(pathway_defs.keys())
mat_sh = np.zeros((len(focal_species), len(p_names)))
sp_lfc = []
for i, sp_name in enumerate(focal_species):
    if sp_name in sp_diff_idx.index:
        sp_lfc.append(0.5 * (sp_diff_idx.loc[sp_name, "log2FC_100"] + sp_diff_idx.loc[sp_name, "log2FC_300"]))
    else:
        v = sp_tpm.loc[sp_name].values
        sp_lfc.append(np.log2((v[idx_1 | idx_3].mean() + 1) / (v[idx_c].mean() + 1)))
    for j, pn in enumerate(p_names):
        mat_sh[i, j] = float(share_matrix[pn].get(sp_name, 0.0))

fc_cmap = LinearSegmentedColormap.from_list("spfc", ["#236477", "#8AB8C4", "#FFFFFF", "#EC9C7E", "#B8422B"])
fc_norm = TwoSlopeNorm(vmin=-3.0, vcenter=0.0, vmax=3.0)

for i in range(len(focal_species)):
    col = fc_cmap(fc_norm(np.clip(sp_lfc[i], -3.0, 3.0)))
    for j in range(len(p_names)):
        sh = mat_sh[i, j]
        if sh >= 0.5:
            sz = np.clip(sh, 0.5, 45.0) * 9.5 + 18
            ax_a.scatter(j, i, s=sz, color=col, edgecolor="#2D3748", lw=0.6, zorder=3)
            if sh >= 4.0:
                tc = "white" if abs(sp_lfc[i]) > 1.7 else "#1A202C"
                ax_a.text(j, i, f"{sh:.0f}", ha="center", va="center", fontsize=7.3, fontweight="bold", color=tc, zorder=4)

ax_a.set_xticks(range(len(p_names)))
ax_a.set_xticklabels(p_names, rotation=40, ha="right", fontsize=9.8, fontweight="bold")
ax_a.set_yticks(range(len(focal_species)))
ax_a.set_yticklabels(focal_species, fontsize=9.8, style="italic", fontweight="bold")
ax_a.invert_yaxis()
ax_a.set_xlim(-0.6, len(p_names) - 0.4)
ax_a.set_ylim(len(focal_species) - 0.4, -0.6)
ax_a.set_title("A  Species-level contribution (%) to key pathways\n    (bubble size = % share in SC; color = species log2FC)",
               fontsize=12.0, fontweight="bold", loc="left", pad=10)
ax_a.spines["top"].set_visible(False); ax_a.spines["right"].set_visible(False)
ax_a.grid(color="#EDF2F7", lw=0.6, zorder=0)

cb_a = plt.colorbar(mpl.cm.ScalarMappable(norm=fc_norm, cmap=fc_cmap), ax=ax_a, orientation="horizontal", fraction=0.04, pad=0.22)
cb_a.set_label(r"Species mean $\mathrm{log_2}$FC (SC vs CON)", fontsize=9.5, fontweight="bold")
cb_a.ax.tick_params(labelsize=8.9)

# --- Panel B: Treatment-Adjusted Species <-> Rumen/Serum/Liver Heatmap ---
ax_b = fig.add_subplot(gs[0, 1])
piv_r = df_sp_corr.pivot(index="Species", columns="Host_Trait", values="r_adj").loc[focal_species, host_df.columns]
piv_p = df_sp_corr.pivot(index="Species", columns="Host_Trait", values="p_adj").loc[focal_species, host_df.columns]

div_cmap = LinearSegmentedColormap.from_list("spdiv", ["#236477", "#8AB8C4", "#FFFFFF", "#EC9C7E", "#B8422B"])
im = ax_b.imshow(piv_r.values, cmap=div_cmap, vmin=-0.65, vmax=0.65, aspect="auto")

# Subtle vertical dividers separating Rumen | Serum | Liver blocks
ax_b.axvline(4.5, color="#1A202C", lw=1.4, ls="--")
ax_b.axvline(8.5, color="#1A202C", lw=1.4, ls="--")
ax_b.text(2.0, -0.95, "Rumen", ha="center", va="center", fontsize=10.4, fontweight="bold", color="#2F855A")
ax_b.text(6.5, -0.95, "Serum", ha="center", va="center", fontsize=10.4, fontweight="bold", color="#C53030")
ax_b.text(12.0, -0.95, "Hepatic Transcriptome", ha="center", va="center", fontsize=10.4, fontweight="bold", color="#2B6CB0")

for i in range(piv_r.shape[0]):
    for j in range(piv_r.shape[1]):
        rv, pv = piv_r.values[i, j], piv_p.values[i, j]
        st = "**" if pv < 0.01 else ("*" if pv < 0.05 else "")
        if st:
            tc = "white" if abs(rv) > 0.42 else "#1A202C"
            ax_b.text(j, i, f"{rv:+.2f}\n{st}", ha="center", va="center", fontsize=7.3, fontweight="bold", color=tc)
        else:
            ax_b.text(j, i, f"{rv:+.2f}", ha="center", va="center", fontsize=7.1, color="#718096")

ax_b.set_xticks(range(len(host_df.columns)))
ax_b.set_xticklabels(host_df.columns, rotation=40, ha="right", fontsize=9.8, fontweight="bold")
ax_b.set_yticks(range(len(focal_species)))
ax_b.set_yticklabels(focal_species, fontsize=9.8, style="italic")
ax_b.set_title("B  Treatment-adjusted correlations: Key functional species vs rumen, serum & liver traits",
               fontsize=12.0, fontweight="bold", loc="left", pad=22)

cb_b = plt.colorbar(im, ax=ax_b, fraction=0.028, pad=0.02)
cb_b.set_label("Group-adjusted rank ρ (*P < 0.05, **P < 0.01)", fontsize=9.8, fontweight="bold")
cb_b.ax.tick_params(labelsize=9.2)

plt.savefig(os.path.join(FIG_DIR, "Figure_S6_Species_Carriers_Host_Links.pdf"), bbox_inches="tight", dpi=300)
plt.savefig(os.path.join(FIG_DIR, "Figure_S6_Species_Carriers_Host_Links.png"), bbox_inches="tight", dpi=300)
plt.close(fig)

# Print key highlights
print("=== TOP SPECIES FUNCTIONAL CARRIERS ===")
for pn in ["Beta-glucan GH", "Hemicellulose GH", "maeB (Prop.)", "crt (Butyrate)", "atoD (Butyrate)", "hdhA (Bile acid)", "mcrA (Methane)"]:
    sub = df_carriers[df_carriers["Pathway"] == pn].head(3)
    top_str = ", ".join(f"{r.Species} ({r.Share_Sup_pct:.1f}%)" for r in sub.itertuples())
    print(f"  {pn:<18}: {top_str}")

print("\n=== TOP GROUP-ADJUSTED SPECIES -> SERUM/LIVER CORRELATIONS (p_adj < 0.05) ===")
sl = df_sp_corr[(df_sp_corr["Host_Trait"].str.startswith(("Serum", "Liver"))) & (df_sp_corr["p_adj"] < 0.05)].sort_values("p_adj")
print(sl[["Species", "Host_Trait", "r_raw", "r_adj", "p_adj"]].head(18).to_string(index=False))
