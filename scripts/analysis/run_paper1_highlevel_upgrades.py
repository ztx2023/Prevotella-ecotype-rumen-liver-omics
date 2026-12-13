import os
import numpy as np
import pandas as pd
from scipy.stats import kruskal, mannwhitneyu, spearmanr, fisher_exact
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm

OUT_BASE = r"D:\活酵母试验\方案B_深度升级分析_20261207"
RES_DIR = os.path.join(OUT_BASE, "results_highlevel")
DATA_DIR = os.path.join(OUT_BASE, "data")
os.makedirs(RES_DIR, exist_ok=True)

np.random.seed(20261207)

# =============================================================================
# Load common datasets (READ-ONLY)
# =============================================================================
pheno = pd.read_excel(r"D:\活酵母试验\活酵母常规数据.xlsx").set_index("SampleID")
pheno["Prop_pct"] = pheno["Propionate (mmol/L)"] / pheno["Total VFA (mmol/L)"] * 100.0
pheno["But_pct"] = pheno["Butyrate (mmol/L)"] / pheno["Total VFA (mmol/L)"] * 100.0
pheno["Acet_pct"] = pheno["Acetate (mmol/L)"] / pheno["Total VFA (mmol/L)"] * 100.0
pheno["Prop_But_ratio"] = pheno["Propionate (mmol/L)"] / (pheno["Butyrate (mmol/L)"] + 1e-9)

samples = list(pheno.index)
groups = pheno["Group"].values
idx_c = groups == "CON"
idx_1 = groups == "SC100"
idx_3 = groups == "SC300"

mag = pd.read_csv(r"D:\活酵母试验\数据分析\MAG_level\data\MAG_TPM.csv", index_col=0)[samples]
mag.index = mag.index.astype(str).str.replace(".fa", "", regex=False)

tax = pd.read_csv(r"D:\活酵母试验\数据分析\input\taxonomy.csv")
tax["MAG"] = tax[tax.columns[0]].astype(str).str.replace(".fa", "", regex=False)
tax = tax.set_index("MAG")

cazy = pd.read_csv(r"D:\活酵母试验\宏基因组\genome_cazy.xls", sep="\t", index_col=0)
cazy.index = cazy.index.astype(str).str.replace(".fa", "", regex=False)
cazy.columns = [c.replace(".hmm", "").split("_")[0] for c in cazy.columns]
cazy = cazy.T.groupby(level=0).sum().T

# =============================================================================
# PART A1: 219 Prevotella MAG Intra-Genus Ecotype Functional Partitioning
# =============================================================================
print("=== PART A1: 219 Prevotella MAG Ecotype Pangenomics ===")
prev_ids = tax[tax["Genus"] == "g__Prevotella"].index.intersection(mag.index)
pm = mag.loc[prev_ids]
pm = pm[pm.mean(axis=1) >= 20.0]
print(f"Active Prevotella MAGs (mean TPM >= 20): n = {len(pm)}")

# KEGG columns needed
ko_defs = {
    "maeB": ["K00029"],
    "pct": ["K01026"],
    "dcuB": ["K07792"],
    "dcuA": ["K03326"],
    "mdh": ["K00024"],
    "fumC": ["K01679"],
    "ldh": ["K00016"],
    "crt": ["K01715"],
    "but_buk": ["K01034", "K00929"],
    "bsh": ["K01442"],
    "hdhA": ["K00076"],
    "mcmA": ["K01847"],
    "epi": ["K05606"],
}
kegg_hdr = pd.read_csv(r"D:\活酵母试验\宏基因组\genome_kegg.xls", sep="\t", nrows=0).columns.tolist()
needed_kos = sorted({k for ks in ko_defs.values() for k in ks if k in kegg_hdr})
kegg = pd.read_csv(r"D:\活酵母试验\宏基因组\genome_kegg.xls", sep="\t", usecols=[kegg_hdr[0]] + needed_kos, index_col=0)
kegg.index = kegg.index.astype(str).str.replace(".fa", "", regex=False)

# CAZy guilds & key families
cazy_guilds = {
    "BetaGlucan_GH": [c for c in ["GH16", "GH17", "GH55", "GH64", "GH81"] if c in cazy.columns],
    "Hemicellulose_GH": [c for c in ["GH10", "GH11", "GH26", "GH28", "GH30", "GH31", "GH35", "GH36", "GH39", "GH43", "GH51", "GH53", "GH67", "GH74", "GH78", "GH95", "GH115", "GH120"] if c in cazy.columns],
    "Pectin_CAZy": [c for c in ["GH28", "GH78", "GH88", "GH105", "PL1", "PL9", "PL11", "CE8", "CE12"] if c in cazy.columns],
    "Cellulose_GH": [c for c in ["GH5", "GH6", "GH7", "GH8", "GH9", "GH12", "GH44", "GH45", "GH48", "GH51", "GH74", "GH124"] if c in cazy.columns],
    "Starch_Glycogen_GH": [c for c in ["GH13", "GH14", "GH15", "GH31", "GH57", "GH77", "GH97"] if c in cazy.columns],
    "Total_GH": [c for c in cazy.columns if c.startswith("GH")],
}
key_cazy_fams = [f for f in ["GH16", "GH10", "GH43", "GH28", "GH2", "GH5", "GH13", "GH77", "GH31", "GH97", "GH51", "GH78", "GH3", "GH30", "GH26"] if f in cazy.columns]

rows = []
for m in pm.index:
    v = pm.loc[m].values
    m0, m1, m3 = v[idx_c].mean(), v[idx_1].mean(), v[idx_3].mean()
    fc100 = np.log2((m1 + 1.0) / (m0 + 1.0))
    fc300 = np.log2((m3 + 1.0) / (m0 + 1.0))
    mfc = 0.5 * (fc100 + fc300)
    p_kw = kruskal(v[idx_c], v[idx_1], v[idx_3]).pvalue
    p_1 = mannwhitneyu(v[idx_1], v[idx_c]).pvalue
    p_3 = mannwhitneyu(v[idx_3], v[idx_c]).pvalue
    sp = tax.loc[m, "Species"] if m in tax.index else "Unclassified"
    rec = {
        "MAG": m,
        "Species": sp,
        "CON_TPM": m0,
        "SC100_TPM": m1,
        "SC300_TPM": m3,
        "log2FC_100": fc100,
        "log2FC_300": fc300,
        "mean_log2FC": mfc,
        "KW_p": p_kw,
        "p_100vC": p_1,
        "p_300vC": p_3,
    }
    for gname, fams in cazy_guilds.items():
        rec[gname] = float(cazy.loc[m, fams].sum()) if m in cazy.index else 0.0
    rec["BetaGlucan_to_Starch_ratio"] = (rec["BetaGlucan_GH"] + 0.5) / (rec["Starch_Glycogen_GH"] + 1.0)
    rec["Hemicell_to_Starch_ratio"] = (rec["Hemicellulose_GH"] + 0.5) / (rec["Starch_Glycogen_GH"] + 1.0)
    for fam in key_cazy_fams:
        rec[f"CAZy_{fam}"] = float(cazy.loc[m, fam]) if m in cazy.index else 0.0
    for kname, klist in ko_defs.items():
        present_k = [k for k in klist if k in kegg.columns]
        rec[f"KO_{kname}"] = float(kegg.loc[m, present_k].sum()) if (m in kegg.index and present_k) else 0.0
    rows.append(rec)

df_prev = pd.DataFrame(rows)
df_prev["KW_q"] = multipletests(df_prev["KW_p"], method="fdr_bh")[1]

# Ecotype classification:
# Ecotype I (Positively Selected): mean_log2FC > +0.5 OR (KW_q < 0.05 & mean_log2FC > 0)
# Ecotype II (Depleted/Static): mean_log2FC < 0
# Intermediate: 0 <= mean_log2FC <= 0.5 and KW_q >= 0.05
def classify_ecotype(r):
    if (r["mean_log2FC"] > 0.5) or (r["KW_q"] < 0.05 and r["mean_log2FC"] > 0):
        return "Ecotype_I_Selected"
    elif r["mean_log2FC"] < 0:
        return "Ecotype_II_Depleted"
    else:
        return "Intermediate_Static"

df_prev["Ecotype"] = df_prev.apply(classify_ecotype, axis=1)
df_prev.sort_values("mean_log2FC", ascending=False).to_csv(
    os.path.join(RES_DIR, "prevotella_ecotype_pangenome.csv"), index=False
)

print("Ecotype counts:")
print(df_prev["Ecotype"].value_counts())

# Compare Ecotype I vs Ecotype II across all CAZy guilds, key families, and KOs
eco1 = df_prev[df_prev["Ecotype"] == "Ecotype_I_Selected"]
eco2 = df_prev[df_prev["Ecotype"] == "Ecotype_II_Depleted"]

feature_cols = (
    list(cazy_guilds.keys())
    + ["BetaGlucan_to_Starch_ratio", "Hemicell_to_Starch_ratio"]
    + [f"CAZy_{f}" for f in key_cazy_fams]
    + [f"KO_{k}" for k in ko_defs.keys()]
)

enrich_rows = []
for feat in feature_cols:
    v1 = eco1[feat].values
    v2 = eco2[feat].values
    vall = df_prev[feat].values
    mfc_all = df_prev["mean_log2FC"].values
    fc100_all = df_prev["log2FC_100"].values
    fc300_all = df_prev["log2FC_300"].values

    mean1, med1 = float(np.mean(v1)), float(np.median(v1))
    mean2, med2 = float(np.mean(v2)), float(np.median(v2))
    prev1 = float((v1 > 0).mean() * 100.0)
    prev2 = float((v2 > 0).mean() * 100.0)

    if np.std(np.concatenate([v1, v2])) == 0:
        p_mwu = 1.0
    else:
        p_mwu = float(mannwhitneyu(v1, v2, alternative="two-sided").pvalue)

    # Fisher exact for prevalence (>0 vs ==0)
    a1, b1 = int((v1 > 0).sum()), int((v1 == 0).sum())
    a2, b2 = int((v2 > 0).sum()), int((v2 == 0).sum())
    _, p_fish = fisher_exact([[a1, b1], [a2, b2]])

    if np.std(vall) == 0:
        rho_m, p_m = 0.0, 1.0
        rho_1, p_1 = 0.0, 1.0
        rho_3, p_3 = 0.0, 1.0
    else:
        rho_m, p_m = spearmanr(vall, mfc_all)
        rho_1, p_1 = spearmanr(vall, fc100_all)
        rho_3, p_3 = spearmanr(vall, fc300_all)

    cat = "CAZy_Guild" if feat in list(cazy_guilds.keys()) + ["BetaGlucan_to_Starch_ratio", "Hemicell_to_Starch_ratio"] else ("CAZy_Family" if feat.startswith("CAZy_") else "KEGG_KO")
    enrich_rows.append({
        "Feature": feat,
        "Category": cat,
        "n_EcotypeI": len(eco1),
        "n_EcotypeII": len(eco2),
        "EcotypeI_mean": mean1,
        "EcotypeI_median": med1,
        "EcotypeI_prev_pct": prev1,
        "EcotypeII_mean": mean2,
        "EcotypeII_median": med2,
        "EcotypeII_prev_pct": prev2,
        "Fold_Ratio_I_vs_II": (mean1 + 1e-4) / (mean2 + 1e-4),
        "Diff_I_minus_II": mean1 - mean2,
        "MWU_p": p_mwu,
        "Fisher_prev_p": float(p_fish),
        "Spearman_rho_meanFC": float(rho_m),
        "Spearman_p_meanFC": float(p_m),
        "Spearman_rho_SC100": float(rho_1),
        "Spearman_p_SC100": float(p_1),
        "Spearman_rho_SC300": float(rho_3),
        "Spearman_p_SC300": float(p_3),
    })

df_enr = pd.DataFrame(enrich_rows)
df_enr["MWU_q"] = multipletests(df_enr["MWU_p"], method="fdr_bh")[1]
df_enr["Fisher_prev_q"] = multipletests(df_enr["Fisher_prev_p"], method="fdr_bh")[1]
df_enr["Spearman_q_meanFC"] = multipletests(df_enr["Spearman_p_meanFC"], method="fdr_bh")[1]
df_enr = df_enr.sort_values("MWU_p")
df_enr.to_csv(os.path.join(RES_DIR, "prevotella_ecotype_enrichment.csv"), index=False)

print("\nTop Prevotella Ecotype I vs II functional differences (MWU_p < 0.1 or |rho| > 0.15):")
print(df_enr[(df_enr["MWU_p"] < 0.1) | (df_enr["Spearman_p_meanFC"] < 0.05)][
    ["Feature", "EcotypeI_mean", "EcotypeII_mean", "EcotypeI_prev_pct", "EcotypeII_prev_pct", "MWU_p", "MWU_q", "Spearman_rho_meanFC", "Spearman_p_meanFC", "Spearman_q_meanFC"]
].to_string(index=False))

# =============================================================================
# PART A2: Bootstrap Causal Mediation Analysis (5,000 resamples)
# =============================================================================
print("\n=== PART A2: Bootstrap Causal Mediation Analysis (5,000 resamples) ===")
micro_feats = pd.read_csv(os.path.join(DATA_DIR, "microbial_pathway_features.csv"), index_col=0).loc[samples]
liver_feats = pd.read_csv(os.path.join(DATA_DIR, "liver_pathway_gene_features.csv"), index_col=0).loc[samples]

# Compute sample-level Prevotella Ecotype I abundance, Ecotype II abundance, and Ecotype I/II log-ratio score
eco1_mags = df_prev[df_prev["Ecotype"] == "Ecotype_I_Selected"]["MAG"].values
eco2_mags = df_prev[df_prev["Ecotype"] == "Ecotype_II_Depleted"]["MAG"].values
eco1_sum = pm.loc[eco1_mags].sum(axis=0)
eco2_sum = pm.loc[eco2_mags].sum(axis=0)

med_df = pd.DataFrame(index=samples)
med_df["SC_vs_CON"] = (pheno["Group"] != "CON").astype(float)
med_df["Dose_g_t"] = pheno["Group"].map({"CON": 0.0, "SC100": 100.0, "SC300": 300.0}).astype(float)
med_df["SC100_dummy"] = (pheno["Group"] == "SC100").astype(float)
med_df["SC300_dummy"] = (pheno["Group"] == "SC300").astype(float)

med_df["Prevotella_Ecotype_Score"] = np.log2((eco1_sum + 1.0) / (eco2_sum + 1.0))
med_df["Prevotella_RA"] = micro_feats["Prevotella_RA"]
med_df["KO_maeB_pct"] = (
    (np.log10(micro_feats["KO_maeB"] + 1) - np.log10(micro_feats["KO_maeB"] + 1).mean()) / np.log10(micro_feats["KO_maeB"] + 1).std()
    + (np.log10(micro_feats["KO_pct"] + 1) - np.log10(micro_feats["KO_pct"] + 1).mean()) / np.log10(micro_feats["KO_pct"] + 1).std()
)
med_df["KO_BileAcid_bsh_hdhA"] = micro_feats["KO_BileAcid_bsh_hdhA"]
med_df["CAZy_BetaGlucan"] = micro_feats["CAZy_BetaGlucan"]

med_df["Prop_But_ratio"] = pheno["Prop_But_ratio"]
med_df["Prop_pct"] = pheno["Prop_pct"]
med_df["But_pct"] = pheno["But_pct"]
med_df["Serum_TBA"] = pheno["TBA (μmol/L)"]
med_df["Serum_TC"] = pheno["TC (mmol/L)"]

for col in liver_feats.columns:
    med_df[col] = liver_feats[col]

# Load normalized counts and map key hepatic genes via lipid_marker_genes.csv
mk_map = pd.read_csv(r"D:\活酵母试验\转录组分析\data\lipid_marker_genes.csv").set_index("Gene")
norm_c = pd.read_csv(r"D:\活酵母试验\转录组分析\input\normalized_counts.csv", index_col=0)
if set(samples).issubset(set(norm_c.columns)):
    norm_c = norm_c[samples]
else:
    norm_c = norm_c.loc[samples].T
for gn in ["CPT1B", "CPT2", "HMGCS2", "APOA4", "PLIN2", "FASN", "CYP7A1"]:
    gid = str(mk_map.loc[gn, "GeneID"]) if gn in mk_map.index else gn
    lookup = gn if gn in norm_c.index else (gid if gid in norm_c.index else None)
    if lookup is not None:
        med_df[f"Gene_{gn}"] = np.log2(norm_c.loc[lookup, samples].values.astype(float) + 1.0)

def zscore_arr(x):
    x = np.asarray(x, dtype=float)
    return (x - np.mean(x)) / (np.std(x, ddof=1) + 1e-12)

def run_mediation(df_in, x_col, m_col, y_col, cov_cols=None, n_boot=5000, seed=20261207):
    rng = np.random.default_rng(seed)
    cols = [x_col, m_col, y_col] + (cov_cols if cov_cols else [])
    sub = df_in[cols].dropna()
    n = len(sub)
    x = zscore_arr(sub[x_col].values)
    m = zscore_arr(sub[m_col].values)
    y = zscore_arr(sub[y_col].values)
    C = sub[cov_cols].values if cov_cols else None

    def fit_ab(xi, mi, yi, Ci):
        # M ~ 1 + X (+ C)
        Xm = np.column_stack([np.ones(len(xi)), xi] + ([Ci] if Ci is not None else []))
        beta_m = np.linalg.lstsq(Xm, mi, rcond=None)[0]
        a = beta_m[1]
        # Y ~ 1 + X + M (+ C)
        Xy = np.column_stack([np.ones(len(xi)), xi, mi] + ([Ci] if Ci is not None else []))
        beta_y = np.linalg.lstsq(Xy, yi, rcond=None)[0]
        c_prime = beta_y[1]
        b = beta_y[2]
        return a, b, c_prime, a * b, c_prime + a * b

    # Point estimates + OLS p-values for a, b, c'
    Xm_ols = sm.add_constant(np.column_stack([x] + ([C] if C is not None else [])))
    res_m = sm.OLS(m, Xm_ols).fit()
    a_hat, a_p = float(res_m.params[1]), float(res_m.pvalues[1])

    Xy_ols = sm.add_constant(np.column_stack([x, m] + ([C] if C is not None else [])))
    res_y = sm.OLS(y, Xy_ols).fit()
    ade_hat, ade_p = float(res_y.params[1]), float(res_y.pvalues[1])
    b_hat, b_p = float(res_y.params[2]), float(res_y.pvalues[2])

    acme_hat = a_hat * b_hat
    tot_hat = ade_hat + acme_hat
    prop_med = (acme_hat / tot_hat * 100.0) if abs(tot_hat) > 1e-6 else np.nan

    # Nonparametric bootstrap (5,000 resamples)
    acmes = np.empty(n_boot)
    ades = np.empty(n_boot)
    tots = np.empty(n_boot)
    idx_boot = rng.integers(0, n, size=(n_boot, n))
    for i in range(n_boot):
        ii = idx_boot[i]
        Ci = C[ii] if C is not None else None
        _, _, cp_i, acme_i, tot_i = fit_ab(x[ii], m[ii], y[ii], Ci)
        acmes[i] = acme_i
        ades[i] = cp_i
        tots[i] = tot_i

    ci_lo, ci_hi = float(np.percentile(acmes, 2.5)), float(np.percentile(acmes, 97.5))
    ade_lo, ade_hi = float(np.percentile(ades, 2.5)), float(np.percentile(ades, 97.5))
    tot_lo, tot_hi = float(np.percentile(tots, 2.5)), float(np.percentile(tots, 97.5))
    # Two-sided bootstrap P for ACME
    p_pos = np.mean(acmes >= 0)
    p_neg = np.mean(acmes <= 0)
    acme_p = float(min(1.0, 2.0 * min(p_pos, p_neg)))
    if acme_p == 0.0:
        acme_p = 1.0 / n_boot

    return {
        "n": n,
        "a_path": a_hat,
        "a_p": a_p,
        "b_path": b_hat,
        "b_p": b_p,
        "ACME": acme_hat,
        "ACME_CI_lo": ci_lo,
        "ACME_CI_hi": ci_hi,
        "ACME_boot_P": acme_p,
        "ADE": ade_hat,
        "ADE_CI_lo": ade_lo,
        "ADE_CI_hi": ade_hi,
        "ADE_ols_P": ade_p,
        "Total_Effect": tot_hat,
        "Total_CI_lo": tot_lo,
        "Total_CI_hi": tot_hi,
        "Prop_Mediated_pct": prop_med,
    }

# Define biologically grounded mediation chains
chains = [
    # Chain 1: Treatment / Prevotella Ecotype -> VFA (Prop/But ratio or But_pct) -> Hepatic PPAR / FAO / CPT1B / FASN
    ("Chain1_SC_PropBut_PPAR", "SC_vs_CON", "Prop_But_ratio", "Liver_PPAR", None),
    ("Chain1_SC_PropBut_FADegrad", "SC_vs_CON", "Prop_But_ratio", "Liver_FA_Degrad", None),
    ("Chain1_SC_PropBut_CPT1B", "SC_vs_CON", "Prop_But_ratio", "Gene_CPT1B", None),
    ("Chain1_SC_PropBut_FASN", "SC_vs_CON", "Prop_But_ratio", "Gene_FASN", None),
    ("Chain1_SC_ButPct_PPAR", "SC_vs_CON", "But_pct", "Liver_PPAR", None),
    ("Chain1_SC_ButPct_CPT1B", "SC_vs_CON", "But_pct", "Gene_CPT1B", None),
    ("Chain1_SC_ButPct_FASN", "SC_vs_CON", "But_pct", "Gene_FASN", None),
    ("Chain1_EcoScore_PropBut_PPAR", "Prevotella_Ecotype_Score", "Prop_But_ratio", "Liver_PPAR", None),
    ("Chain1_EcoScore_PropBut_CPT1B", "Prevotella_Ecotype_Score", "Prop_But_ratio", "Gene_CPT1B", None),
    ("Chain1_EcoScore_ButPct_PPAR", "Prevotella_Ecotype_Score", "But_pct", "Liver_PPAR", None),
    ("Chain1_EcoScore_ButPct_FASN", "Prevotella_Ecotype_Score", "But_pct", "Gene_FASN", None),
    ("Chain1_EcoScore_ButPct_PPAR_withinGrp", "Prevotella_Ecotype_Score", "But_pct", "Liver_PPAR", ["SC100_dummy", "SC300_dummy"]),

    # Chain 2: SC / Prevotella maeB+pct / Ecotype -> Butyrate % -> Serum TBA / TC -> Hepatic Cholesterol / PPAR / HMGCS2 / APOA4
    ("Chain2a_SC_ButPct_SerumTBA", "SC_vs_CON", "But_pct", "Serum_TBA", None),
    ("Chain2a_SC_ButPct_SerumTC", "SC_vs_CON", "But_pct", "Serum_TC", None),
    ("Chain2a_maeBpct_ButPct_SerumTBA", "KO_maeB_pct", "But_pct", "Serum_TBA", None),
    ("Chain2a_maeBpct_ButPct_SerumTC", "KO_maeB_pct", "But_pct", "Serum_TC", None),
    ("Chain2a_EcoScore_ButPct_SerumTBA", "Prevotella_Ecotype_Score", "But_pct", "Serum_TBA", None),
    ("Chain2a_EcoScore_ButPct_SerumTC", "Prevotella_Ecotype_Score", "But_pct", "Serum_TC", None),
    ("Chain2b_SC_SerumTBA_LiverChol", "SC_vs_CON", "Serum_TBA", "Liver_Cholesterol", None),
    ("Chain2b_SC_SerumTBA_PPAR", "SC_vs_CON", "Serum_TBA", "Liver_PPAR", None),
    ("Chain2b_SC_SerumTBA_HMGCS2", "SC_vs_CON", "Serum_TBA", "Gene_HMGCS2", None),
    ("Chain2b_SC_SerumTBA_APOA4", "SC_vs_CON", "Serum_TBA", "Gene_APOA4", None),
    ("Chain2b_SC_SerumTC_LiverChol", "SC_vs_CON", "Serum_TC", "Liver_Cholesterol", None),
    ("Chain2b_SC_SerumTC_HMGCS2", "SC_vs_CON", "Serum_TC", "Gene_HMGCS2", None),
    ("Chain2b_ButPct_SerumTBA_PPAR", "But_pct", "Serum_TBA", "Liver_PPAR", None),
    ("Chain2b_ButPct_SerumTBA_HMGCS2", "But_pct", "Serum_TBA", "Gene_HMGCS2", None),
    ("Chain2b_ButPct_SerumTC_LiverChol", "But_pct", "Serum_TC", "Liver_Cholesterol", None),

    # Chain 3: Microbial bile-acid potential (bsh/hdhA) -> Serum TBA -> Hepatic Glycerolipid / PPAR / Cholesterol
    ("Chain3_BileAcidKO_SerumTBA_Glycerolipid", "KO_BileAcid_bsh_hdhA", "Serum_TBA", "Liver_Glycerolipid", None),
    ("Chain3_BileAcidKO_SerumTBA_PPAR", "KO_BileAcid_bsh_hdhA", "Serum_TBA", "Liver_PPAR", None),
    ("Chain3_BileAcidKO_SerumTBA_LiverChol", "KO_BileAcid_bsh_hdhA", "Serum_TBA", "Liver_Cholesterol", None),
    ("Chain3_BileAcidKO_SerumTBA_HMGCS2", "KO_BileAcid_bsh_hdhA", "Serum_TBA", "Gene_HMGCS2", None),
    ("Chain3_BileAcidKO_SerumTBA_Glycerolipid_withinGrp", "KO_BileAcid_bsh_hdhA", "Serum_TBA", "Liver_Glycerolipid", ["SC100_dummy", "SC300_dummy"]),
    ("Chain3_BileAcidKO_SerumTBA_PPAR_withinGrp", "KO_BileAcid_bsh_hdhA", "Serum_TBA", "Liver_PPAR", ["SC100_dummy", "SC300_dummy"]),
]

med_rows = []
for idx_c_i, (cname, xc, mc, yc, covs) in enumerate(chains):
    res = run_mediation(med_df, xc, mc, yc, cov_cols=covs, n_boot=5000, seed=20261207 + idx_c_i)
    res["Chain_ID"] = cname
    res["X_Exposure"] = xc
    res["M_Mediator"] = mc
    res["Y_Outcome"] = yc
    res["Covariates"] = ",".join(covs) if covs else "None"
    med_rows.append(res)

df_med = pd.DataFrame(med_rows)[
    ["Chain_ID", "X_Exposure", "M_Mediator", "Y_Outcome", "Covariates", "n",
     "a_path", "a_p", "b_path", "b_p", "ACME", "ACME_CI_lo", "ACME_CI_hi", "ACME_boot_P",
     "ADE", "ADE_CI_lo", "ADE_CI_hi", "ADE_ols_P", "Total_Effect", "Total_CI_lo", "Total_CI_hi", "Prop_Mediated_pct"]
]
df_med.to_csv(os.path.join(RES_DIR, "causal_mediation_results.csv"), index=False)

print("\nSignificant / Trend Mediation Chains (ACME_boot_P < 0.15):")
print(df_med[df_med["ACME_boot_P"] < 0.15][
    ["Chain_ID", "ACME", "ACME_CI_lo", "ACME_CI_hi", "ACME_boot_P", "Total_Effect", "Prop_Mediated_pct"]
].to_string(index=False))

# =============================================================================
# PART A3: Targeted 33-Gene Local BH-FDR q Values
# =============================================================================
print("\n=== PART A3: Targeted 33-Gene Local BH-FDR q Values ===")
mk = pd.read_csv(r"D:\活酵母试验\转录组分析\data\lipid_marker_genes.csv")
for col_p, col_q in [
    ("pvalue_SC100_vs_CON", "q_targeted_SC100_vs_CON"),
    ("pvalue_SC300_vs_CON", "q_targeted_SC300_vs_CON"),
    ("pvalue_SC300_vs_SC100", "q_targeted_SC300_vs_SC100"),
]:
    pvals = mk[col_p].fillna(1.0).values
    mk[col_q] = multipletests(pvals, method="fdr_bh")[1]

# Also 33x3 pooled BH-FDR across all 99 tests in the targeted panel
all99_p = mk[["pvalue_SC100_vs_CON", "pvalue_SC300_vs_CON", "pvalue_SC300_vs_SC100"]].fillna(1.0).values.ravel()
all99_q = multipletests(all99_p, method="fdr_bh")[1].reshape(-1, 3)
mk["q_panel99_SC100_vs_CON"] = all99_q[:, 0]
mk["q_panel99_SC300_vs_CON"] = all99_q[:, 1]
mk["q_panel99_SC300_vs_SC100"] = all99_q[:, 2]

mk.to_csv(os.path.join(RES_DIR, "hepatic_33genes_targeted_fdr.csv"), index=False)

for comp in ["SC100_vs_CON", "SC300_vs_CON", "SC300_vs_SC100"]:
    n_nom = (mk[f"pvalue_{comp}"] < 0.05).sum()
    n_q05 = (mk[f"q_targeted_{comp}"] < 0.05).sum()
    n_q10 = (mk[f"q_targeted_{comp}"] < 0.10).sum()
    print(f"  {comp}: nominal P<0.05 = {n_nom}, targeted q<0.05 = {n_q05}, targeted q<0.10 = {n_q10}")

print("\nKey genes targeted q-values:")
key_g = ["CPT1B", "CPT2", "APOA4", "HMGCS2", "PLIN2", "FASN", "CYP7A1", "ACACA", "SCD", "PPARA"]
print(mk[mk["Gene"].isin(key_g)][
    ["Gene", "log2FC_SC100_vs_CON", "pvalue_SC100_vs_CON", "q_targeted_SC100_vs_CON",
     "log2FC_SC300_vs_CON", "pvalue_SC300_vs_CON", "q_targeted_SC300_vs_CON"]
].to_string(index=False))

print("\nALL PART A ANALYSES COMPLETE!")
