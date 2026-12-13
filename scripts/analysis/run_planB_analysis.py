import os
import json
import numpy as np
import pandas as pd
from scipy.stats import kruskal, mannwhitneyu, spearmanr
from scipy.spatial.distance import pdist, squareform
from statsmodels.stats.multitest import multipletests

OUT_DIR = r"D:\活酵母试验\方案B_深度升级分析_20261207"
DATA_DIR = os.path.join(OUT_DIR, "data")
FIG_DIR = os.path.join(OUT_DIR, "figures")
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

np.random.seed(20261207)

# =============================================================================
# 1. Load & harmonize matched data (45 lambs)
# =============================================================================
pheno = pd.read_excel(r"D:\活酵母试验\活酵母常规数据.xlsx").set_index("SampleID")
pheno["Prop_pct"] = pheno["Propionate (mmol/L)"] / pheno["Total VFA (mmol/L)"] * 100.0
pheno["But_pct"] = pheno["Butyrate (mmol/L)"] / pheno["Total VFA (mmol/L)"] * 100.0
pheno["Acet_pct"] = pheno["Acetate (mmol/L)"] / pheno["Total VFA (mmol/L)"] * 100.0
pheno["A_P_ratio"] = pheno["Acetate (mmol/L)"] / pheno["Propionate (mmol/L)"]

samples = list(pheno.index)
groups = pheno["Group"]
idx_c = (groups == "CON").values
idx_1 = (groups == "SC100").values
idx_3 = (groups == "SC300").values

mag = pd.read_csv(r"D:\活酵母试验\数据分析\MAG_level\data\MAG_TPM.csv", index_col=0)[samples]
mag.index = mag.index.astype(str).str.replace(".fa", "", regex=False)

tax = pd.read_csv(r"D:\活酵母试验\数据分析\input\taxonomy.csv")
tax["MAG"] = tax[tax.columns[0]].astype(str).str.replace(".fa", "", regex=False)
tax = tax.set_index("MAG")

cazy = pd.read_csv(r"D:\活酵母试验\宏基因组\genome_cazy.xls", sep="\t", index_col=0)
cazy.index = cazy.index.astype(str).str.replace(".fa", "", regex=False)
cazy.columns = [c.replace(".hmm", "").split("_")[0] for c in cazy.columns]
cazy = cazy.T.groupby(level=0).sum().T

ssgsea = pd.read_csv(r"D:\活酵母试验\转录组分析\data\ssgsea_kegg_scores.csv", index_col=0).loc[samples]
norm_counts = pd.read_csv(r"D:\活酵母试验\转录组分析\input\normalized_counts.csv", index_col=0)
if set(samples).issubset(set(norm_counts.columns)):
    norm_counts = norm_counts[samples]
else:
    norm_counts = norm_counts.loc[samples].T

# Helper: group-adjusted rank-residual Spearman + within-group permutation
g_dummies = pd.get_dummies(groups, drop_first=True, dtype=float)
X_design = np.column_stack([np.ones(len(samples)), g_dummies.values])
P_proj = X_design @ np.linalg.pinv(X_design)

def adj_spearman_perm(a, b, n_perm=1999):
    ra = pd.Series(a).rank().values
    rb = pd.Series(b).rank().values
    ea = ra - P_proj @ ra
    eb = rb - P_proj @ rb
    denom = np.linalg.norm(ea) * np.linalg.norm(eb)
    if denom == 0:
        return 0.0, 1.0
    r_obs = float(np.dot(ea, eb) / denom)
    # Within-group permutation
    grp_indices = [np.where(groups.values == g)[0] for g in ["CON", "SC100", "SC300"]]
    cnt = 0
    for _ in range(n_perm):
        rb_perm = rb.copy()
        for gi in grp_indices:
            rb_perm[gi] = np.random.permutation(rb_perm[gi])
        eb_p = rb_perm - P_proj @ rb_perm
        r_p = float(np.dot(ea, eb_p) / (np.linalg.norm(ea) * np.linalg.norm(eb_p)))
        if abs(r_p) >= abs(r_obs):
            cnt += 1
    p_perm = (cnt + 1) / (n_perm + 1)
    return r_obs, p_perm

# =============================================================================
# 2. Species-level & MAG-level Differential Analysis + Prevotella Ecotypes
# =============================================================================
sp_map = tax["Species"].reindex(mag.index).fillna("Unclassified").replace({"s__": "Unclassified"})
sp_mat = mag.groupby(sp_map).sum()
sp_active = sp_mat[(sp_mat.mean(axis=1) >= 100) & (sp_mat.index != "Unclassified")]

sp_rows = []
for sp, row in sp_active.iterrows():
    v = row.values
    p_kw = kruskal(v[idx_c], v[idx_1], v[idx_3]).pvalue
    p_1 = mannwhitneyu(v[idx_1], v[idx_c]).pvalue
    p_3 = mannwhitneyu(v[idx_3], v[idx_c]).pvalue
    m0, m1, m3 = v[idx_c].mean(), v[idx_1].mean(), v[idx_3].mean()
    # Find dominant genus/phylum for this species
    sub_tax = tax[tax["Species"] == sp]
    phylum = sub_tax["Phylum"].iloc[0] if len(sub_tax) else "Unknown"
    genus = sub_tax["Genus"].iloc[0] if len(sub_tax) else "Unknown"
    sp_rows.append((sp, phylum, genus, m0, m1, m3, np.log2((m1+1)/(m0+1)), np.log2((m3+1)/(m0+1)), p_kw, p_1, p_3))
df_sp = pd.DataFrame(sp_rows, columns=["Species","Phylum","Genus","CON","SC100","SC300","log2FC_100","log2FC_300","KW_p","p_100vC","p_300vC"])
df_sp["KW_q"] = multipletests(df_sp["KW_p"], method="fdr_bh")[1]
df_sp.sort_values("KW_p").to_csv(os.path.join(DATA_DIR, "species_differential.csv"), index=False)

# MAG-level differential (mean TPM >= 50)
mag_active = mag[mag.mean(axis=1) >= 50]
beta_fams = [c for c in ["GH16","GH17","GH55","GH64","GH81"] if c in cazy.columns]
hemi_fams = [c for c in ["GH10","GH11","GH26","GH28","GH30","GH31","GH35","GH36","GH39","GH43","GH51","GH53","GH67","GH74","GH78","GH95","GH115","GH120"] if c in cazy.columns]
cell_fams = [c for c in ["GH5","GH6","GH7","GH8","GH9","GH12","GH44","GH45","GH48","GH51","GH74","GH124"] if c in cazy.columns]
starch_fams = [c for c in ["GH13","GH14","GH15","GH31","GH57","GH77","GH97"] if c in cazy.columns]
all_gh = [c for c in cazy.columns if c.startswith("GH")]

# Read key KEGG columns for all MAGs
pathway_kos = {
    # Lactate
    "K00016": ("Lactate", "ldh"),
    "K00101": ("Lactate", "lldD"),
    # Dicarboxylate / Propionate
    "K00024": ("Propionate/Dicarboxylate", "mdh"),
    "K01679": ("Propionate/Dicarboxylate", "fumC"),
    "K00029": ("Propionate/Dicarboxylate", "maeB"),
    "K01026": ("Propionate/Acrylate", "pct"),
    "K01847": ("Propionate/Succinate", "mcmA"),
    "K05606": ("Propionate/Succinate", "epi"),
    # Butyrate
    "K00626": ("Butyrate", "atoB"),
    "K00074": ("Butyrate", "hbd"),
    "K01715": ("Butyrate", "crt"),
    "K00248": ("Butyrate", "bcd"),
    "K01034": ("Butyrate", "atoD(but)"),
    "K01035": ("Butyrate", "atoA"),
    "K00634": ("Butyrate", "ptb"),
    "K00929": ("Butyrate", "buk"),
    # Hydrogen / Methanogenesis / Acetogenesis
    "K00399": ("Methanogenesis", "mcrA"),
    "K00401": ("Methanogenesis", "mcrB"),
    "K00402": ("Methanogenesis", "mcrG"),
    "K00194": ("Acetogenesis/CODH", "cdhD(K00194)"),
    # Bile acid
    "K01442": ("Bile acid", "bsh(cbh)"),
    "K00076": ("Bile acid", "hdhA(7a-HSDH)"),
    "K15868": ("Bile acid", "baiB"),
    # Lipid
    "K10254": ("Lipid hydration", "ohyA"),
}
kegg_hdr = pd.read_csv(r"D:\活酵母试验\宏基因组\genome_kegg.xls", sep="\t", nrows=0).columns.tolist()
use_kos = [kegg_hdr[0]] + [k for k in pathway_kos if k in kegg_hdr]
kegg = pd.read_csv(r"D:\活酵母试验\宏基因组\genome_kegg.xls", sep="\t", usecols=use_kos, index_col=0)
kegg.index = kegg.index.astype(str).str.replace(".fa", "", regex=False)

mag_rows = []
for m, row in mag_active.iterrows():
    v = row.values
    p_kw = kruskal(v[idx_c], v[idx_1], v[idx_3]).pvalue
    m0, m1, m3 = v[idx_c].mean(), v[idx_1].mean(), v[idx_3].mean()
    ph = tax.loc[m, "Phylum"] if m in tax.index else "Unknown"
    gn = tax.loc[m, "Genus"] if m in tax.index else "Unknown"
    sp = tax.loc[m, "Species"] if m in tax.index else "Unknown"
    bg = cazy.loc[m, beta_fams].sum() if m in cazy.index else 0
    hm = cazy.loc[m, hemi_fams].sum() if m in cazy.index else 0
    cl = cazy.loc[m, cell_fams].sum() if m in cazy.index else 0
    st = cazy.loc[m, starch_fams].sum() if m in cazy.index else 0
    tgh = cazy.loc[m, all_gh].sum() if m in cazy.index else 0
    has_maeb = int(kegg.loc[m, "K00029"] > 0) if m in kegg.index and "K00029" in kegg.columns else 0
    has_pct = int(kegg.loc[m, "K01026"] > 0) if m in kegg.index and "K01026" in kegg.columns else 0
    has_but = int((kegg.loc[m, "K01715"] > 0) and (kegg.loc[m, "K01034"] > 0 or kegg.loc[m, "K00929"] > 0)) if m in kegg.index else 0
    has_bsh = int(kegg.loc[m, "K01442"] > 0) if m in kegg.index and "K01442" in kegg.columns else 0
    has_hdha = int(kegg.loc[m, "K00076"] > 0) if m in kegg.index and "K00076" in kegg.columns else 0
    mag_rows.append((m, ph, gn, sp, m0, m1, m3, np.log2((m1+1)/(m0+1)), np.log2((m3+1)/(m0+1)), p_kw, bg, hm, cl, st, tgh, has_maeb, has_pct, has_but, has_bsh, has_hdha))

df_mag = pd.DataFrame(mag_rows, columns=["MAG","Phylum","Genus","Species","CON","SC100","SC300","log2FC_100","log2FC_300","KW_p","beta_glucan","hemicell","cellul","starch","total_GH","has_maeB","has_pct","has_butyrate","has_bsh","has_hdhA"])
df_mag["KW_q"] = multipletests(df_mag["KW_p"], method="fdr_bh")[1]
df_mag.sort_values("KW_p").to_csv(os.path.join(DATA_DIR, "mag_differential_annotated.csv"), index=False)

# =============================================================================
# 3. Pathway KO Abundance & Top Taxonomic Carriers
# =============================================================================
common_mags = kegg.index.intersection(mag.index)
ko_mat = kegg.loc[common_mags].T.dot(mag.loc[common_mags])  # KO x 45 samples
ko_mat.to_csv(os.path.join(DATA_DIR, "pathway_ko_sample_matrix.csv"))

ko_rows = []
for ko in ko_mat.index:
    v = ko_mat.loc[ko].values
    p_kw = kruskal(v[idx_c], v[idx_1], v[idx_3]).pvalue
    p_1 = mannwhitneyu(v[idx_1], v[idx_c]).pvalue
    p_3 = mannwhitneyu(v[idx_3], v[idx_c]).pvalue
    m0, m1, m3 = v[idx_c].mean(), v[idx_1].mean(), v[idx_3].mean()
    # Top contributing genus in supplemented groups
    contrib_per_mag = kegg.loc[common_mags, ko] * mag.loc[common_mags].iloc[:, idx_1 | idx_3].mean(axis=1)
    gen_ser = tax["Genus"].reindex(common_mags).fillna("Unclassified")
    gen_sum = contrib_per_mag.groupby(gen_ser).sum().sort_values(ascending=False)
    tot = gen_sum.sum()
    top1 = f"{gen_sum.index[0].replace('g__','')} ({gen_sum.iloc[0]/tot*100:.1f}%)" if tot > 0 else "None"
    top2 = f"{gen_sum.index[1].replace('g__','')} ({gen_sum.iloc[1]/tot*100:.1f}%)" if tot > 0 and len(gen_sum) > 1 else ""
    cat, gene = pathway_kos[ko]
    ko_rows.append((ko, cat, gene, m0, m1, m3, m1/(m0+1e-9), m3/(m0+1e-9), np.log2((m1+1)/(m0+1)), np.log2((m3+1)/(m0+1)), p_kw, p_1, p_3, top1, top2))

df_ko = pd.DataFrame(ko_rows, columns=["KO","Category","Gene","CON","SC100","SC300","FC_100","FC_300","log2FC_100","log2FC_300","KW_p","p_100vC","p_300vC","Top_Genus_1","Top_Genus_2"])
df_ko["KW_q"] = multipletests(df_ko["KW_p"], method="fdr_bh")[1]
df_ko["q_100vC"] = multipletests(df_ko["p_100vC"], method="fdr_bh")[1]
df_ko["q_300vC"] = multipletests(df_ko["p_300vC"], method="fdr_bh")[1]
df_ko.to_csv(os.path.join(DATA_DIR, "pathway_ko_summary.csv"), index=False)

# =============================================================================
# 4. Serum / Phenotype Summary + Rumen-Serum-Liver Tripartite Integration
# =============================================================================
serum_cols = ["TBA (μmol/L)", "TC (mmol/L)", "TG (mmol/L)", "NEFA (mmol/L)", "FAS (U/mL)", "BHBA (mmol/L)",
              "Abdominal fat weight, kg", "Perirenal fat weight, kg", "Tail fat weight, kg", "Intramuscular Fat, %",
              "ADF digestibility, %", "EE digestibility, %", "Prop_pct", "But_pct", "pH-6h", "post-slaughter rumen pH"]
ph_rows = []
for col in serum_cols:
    v = pheno[col].values
    p_kw = kruskal(v[idx_c], v[idx_1], v[idx_3]).pvalue
    p_1 = mannwhitneyu(v[idx_1], v[idx_c]).pvalue
    p_3 = mannwhitneyu(v[idx_3], v[idx_c]).pvalue
    p_31 = mannwhitneyu(v[idx_3], v[idx_1]).pvalue
    ph_rows.append((col, v[idx_c].mean(), v[idx_c].std()/np.sqrt(15), v[idx_1].mean(), v[idx_1].std()/np.sqrt(15),
                    v[idx_3].mean(), v[idx_3].std()/np.sqrt(15), p_kw, p_1, p_3, p_31))
df_ph = pd.DataFrame(ph_rows, columns=["Trait","CON_mean","CON_sem","SC100_mean","SC100_sem","SC300_mean","SC300_sem","KW_p","p_100vC","p_300vC","p_300v100"])
df_ph["KW_q"] = multipletests(df_ph["KW_p"], method="fdr_bh")[1]
df_ph.to_csv(os.path.join(DATA_DIR, "serum_fat_phenotype_summary.csv"), index=False)

# Build compact multi-omics feature matrix (45 x features)
# Microbial pathway features
def zscore(s):
    return (s - s.mean()) / (s.std() + 1e-12)

micro_feats = pd.DataFrame(index=samples)
# Beta-glucan & Fibre CAZy totals
common_cz = cazy.index.intersection(mag.index)
micro_feats["CAZy_BetaGlucan"] = cazy.loc[common_cz, beta_fams].sum(axis=1).dot(mag.loc[common_cz])
micro_feats["CAZy_Hemicell"] = cazy.loc[common_cz, hemi_fams].sum(axis=1).dot(mag.loc[common_cz])
micro_feats["KO_maeB"] = ko_mat.loc["K00029"]
micro_feats["KO_pct"] = ko_mat.loc["K01026"]
micro_feats["KO_ldh"] = ko_mat.loc["K00016"]
micro_feats["KO_Butyrate_crt_but"] = zscore(np.log10(ko_mat.loc["K01715"]+1)) + zscore(np.log10(ko_mat.loc["K01034"]+1))
micro_feats["KO_BileAcid_bsh_hdhA"] = zscore(np.log10(ko_mat.loc["K01442"]+1)) + zscore(np.log10(ko_mat.loc["K00076"]+1))
micro_feats["KO_Methanogenesis_mcr"] = ko_mat.loc[["K00399","K00401","K00402"]].sum(axis=0)
# Prevotella RA
prev_mags_all = tax[tax["Genus"]=="g__Prevotella"].index.intersection(mag.index)
micro_feats["Prevotella_RA"] = mag.loc[prev_mags_all].sum(axis=0) / mag.sum(axis=0) * 100.0
micro_feats.to_csv(os.path.join(DATA_DIR, "microbial_pathway_features.csv"))

# Liver pathway ssGSEA + key genes
liver_feats = pd.DataFrame(index=samples)
lipid_map = {
    "oas03320": "Liver_PPAR",
    "oas00071": "Liver_FA_Degrad",
    "oas04979": "Liver_Cholesterol",
    "oas00120": "Liver_BileAcid_Syn",
    "oas00061": "Liver_FA_Biosyn",
    "oas00561": "Liver_Glycerolipid",
    "oas00140": "Liver_SteroidHormone",
}
for pid, nm in lipid_map.items():
    if pid in ssgsea.columns:
        liver_feats[nm] = ssgsea[pid]
# Add key liver genes (log2(norm+1))
for gname in ["CPT1B", "CPT2", "HMGCS2", "APOA4", "PLIN2", "FASN", "CYP7A1"]:
    if gname in norm_counts.index:
        liver_feats[f"Gene_{gname}"] = np.log2(norm_counts.loc[gname] + 1.0)
liver_feats.to_csv(os.path.join(DATA_DIR, "liver_pathway_gene_features.csv"))

# Tripartite correlation matrix (raw & group-adjusted)
bridge_cols = ["pH-6h", "ADF digestibility, %", "EE digestibility, %", "Prop_pct", "But_pct",
               "TBA (μmol/L)", "TC (mmol/L)", "NEFA (mmol/L)", "FAS (U/mL)", "Abdominal fat weight, kg", "Perirenal fat weight, kg"]
bridge_df = pheno[bridge_cols].copy()
bridge_df.columns = ["pH_6h", "ADF_dig", "EE_dig", "Prop_pct", "But_pct", "Serum_TBA", "Serum_TC", "Serum_NEFA", "Serum_FAS", "Abdom_Fat", "Perirenal_Fat"]

corr_rows = []
# 1) Micro vs Bridge
for mf in micro_feats.columns:
    for bf in bridge_df.columns:
        r_raw, p_raw = spearmanr(micro_feats[mf], bridge_df[bf])
        r_adj, p_adj = adj_spearman_perm(micro_feats[mf].values, bridge_df[bf].values, n_perm=999)
        corr_rows.append(("Micro_to_Bridge", mf, bf, r_raw, p_raw, r_adj, p_adj))
# 2) Bridge vs Liver
for bf in bridge_df.columns:
    for lf in liver_feats.columns:
        r_raw, p_raw = spearmanr(bridge_df[bf], liver_feats[lf])
        r_adj, p_adj = adj_spearman_perm(bridge_df[bf].values, liver_feats[lf].values, n_perm=999)
        corr_rows.append(("Bridge_to_Liver", bf, lf, r_raw, p_raw, r_adj, p_adj))
# 3) Micro vs Liver
for mf in micro_feats.columns:
    for lf in liver_feats.columns:
        r_raw, p_raw = spearmanr(micro_feats[mf], liver_feats[lf])
        r_adj, p_adj = adj_spearman_perm(micro_feats[mf].values, liver_feats[lf].values, n_perm=999)
        corr_rows.append(("Micro_to_Liver", mf, lf, r_raw, p_raw, r_adj, p_adj))

df_corr = pd.DataFrame(corr_rows, columns=["Block","Source","Target","r_raw","p_raw","r_adj","p_adj"])
for blk in df_corr["Block"].unique():
    mask = df_corr["Block"] == blk
    df_corr.loc[mask, "q_raw"] = multipletests(df_corr.loc[mask, "p_raw"], method="fdr_bh")[1]
    df_corr.loc[mask, "q_adj"] = multipletests(df_corr.loc[mask, "p_adj"], method="fdr_bh")[1]
df_corr.to_csv(os.path.join(DATA_DIR, "tripartite_correlations.csv"), index=False)

# =============================================================================
# 5. Mantel Tests (Rumen Microbiome / Functional Profile vs Phenotype Blocks)
# =============================================================================
def mantel_test(D1, D2, n_perm=1999):
    iu = np.triu_indices(D1.shape[0], k=1)
    v1, v2 = D1[iu], D2[iu]
    r_obs = spearmanr(v1, v2).statistic
    n = D1.shape[0]
    cnt = 0
    for _ in range(n_perm):
        perm = np.random.permutation(n)
        D2p = D2[np.ix_(perm, perm)]
        rp = spearmanr(v1, D2p[iu]).statistic
        if rp >= r_obs:
            cnt += 1
    return float(r_obs), float((cnt + 1) / (n_perm + 1))

# Distance matrices (45 x 45)
D_mag_bc = squareform(pdist(mag_active.T.values, metric="braycurtis"))
D_micro_func = squareform(pdist(micro_feats.apply(zscore).values, metric="euclidean"))
D_rumen_vfa = squareform(pdist(bridge_df[["pH_6h","ADF_dig","EE_dig","Prop_pct","But_pct"]].apply(zscore).values, metric="euclidean"))
D_serum_lip = squareform(pdist(bridge_df[["Serum_TBA","Serum_TC","Serum_NEFA","Serum_FAS"]].apply(zscore).values, metric="euclidean"))
D_fat_depot = squareform(pdist(bridge_df[["Abdom_Fat","Perirenal_Fat"]].apply(zscore).values, metric="euclidean"))
D_liver_lip = squareform(pdist(liver_feats.apply(zscore).values, metric="euclidean"))

mantel_pairs = [
    ("Rumen MAG Composition (Bray-Curtis)", D_mag_bc, "Rumen Fermentation & Digestibility", D_rumen_vfa),
    ("Rumen MAG Composition (Bray-Curtis)", D_mag_bc, "Serum Lipid & Bile Acid Profile", D_serum_lip),
    ("Rumen MAG Composition (Bray-Curtis)", D_mag_bc, "Carcass Fat Deposition", D_fat_depot),
    ("Rumen MAG Composition (Bray-Curtis)", D_mag_bc, "Hepatic Lipid Transcriptome", D_liver_lip),
    ("Rumen Functional Pathways", D_micro_func, "Rumen Fermentation & Digestibility", D_rumen_vfa),
    ("Rumen Functional Pathways", D_micro_func, "Serum Lipid & Bile Acid Profile", D_serum_lip),
    ("Rumen Functional Pathways", D_micro_func, "Hepatic Lipid Transcriptome", D_liver_lip),
    ("Rumen Fermentation & Digestibility", D_rumen_vfa, "Serum Lipid & Bile Acid Profile", D_serum_lip),
    ("Rumen Fermentation & Digestibility", D_rumen_vfa, "Hepatic Lipid Transcriptome", D_liver_lip),
    ("Serum Lipid & Bile Acid Profile", D_serum_lip, "Hepatic Lipid Transcriptome", D_liver_lip),
]
m_rows = []
for n1, d1, n2, d2 in mantel_pairs:
    r, p = mantel_test(d1, d2, n_perm=1999)
    m_rows.append((n1, n2, r, p))
df_mantel = pd.DataFrame(m_rows, columns=["Block_1","Block_2","Mantel_r","Mantel_p"])
df_mantel.to_csv(os.path.join(DATA_DIR, "mantel_test_results.csv"), index=False)

print("=== PLAN B COMPUTATION COMPLETE ===")
print(f"Species sig (KW q<0.05): {(df_sp['KW_q']<0.05).sum()} / {len(df_sp)}")
print(f"MAGs sig (KW q<0.05): {(df_mag['KW_q']<0.05).sum()} / {len(df_mag)}")
print("\n--- Mantel Test Results ---")
print(df_mantel.to_string(index=False))
print("\n--- Top Group-Adjusted Bridge -> Liver Correlations (p_adj < 0.05) ---")
print(df_corr[(df_corr["Block"]=="Bridge_to_Liver") & (df_corr["p_adj"]<0.05)].sort_values("p_adj")[["Source","Target","r_raw","r_adj","p_adj"]].head(15).to_string(index=False))
print("\n--- Top Group-Adjusted Micro -> Bridge Correlations (p_adj < 0.05) ---")
print(df_corr[(df_corr["Block"]=="Micro_to_Bridge") & (df_corr["p_adj"]<0.05)].sort_values("p_adj")[["Source","Target","r_raw","r_adj","p_adj"]].head(15).to_string(index=False))
