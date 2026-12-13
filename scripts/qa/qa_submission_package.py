"""Strict Automated QA for Paper 1 (iMetaOmics) Phase 3 & 4 Upgraded Submission Package."""
import re
from pathlib import Path
import openpyxl
from docx import Document

OUT_PKG = Path(r"D:\活酵母试验\iMetaOmics_投稿材料_20261207_方案B升级版")
BAK_SCRIPT = Path(r"D:\活酵母试验\方案B_深度升级分析_20261207\scripts\build_full_submission_package.py.pre_phase3.bak")

def read_docx_paras(path):
    doc = Document(path)
    return [p.text for p in doc.paragraphs]

def expand_citations(text):
    cited = set()
    for grp in re.findall(r"\[([0-9,\s–\-]+)\]", text):
        for part in re.split(r",\s*", grp.strip()):
            if not part:
                continue
            m = re.match(r"^(\d+)[–\-](\d+)$", part.strip())
            if m:
                a, b = int(m.group(1)), int(m.group(2))
                for k in range(a, b + 1):
                    cited.add(k)
            elif part.strip().isdigit():
                cited.add(int(part.strip()))
    return cited

def main():
    ms_path = OUT_PKG / "01_Manuscript" / "Manuscript.docx"
    doc = Document(ms_path)
    paras = [p.text for p in doc.paragraphs]

    # Locate sections
    idx_disc = next(i for i, t in enumerate(paras) if t.strip() == "3 DISCUSSION")
    idx_conc = next(i for i, t in enumerate(paras) if t.strip() == "4 CONCLUSION")
    idx_refs = next(i for i, t in enumerate(paras) if t.strip() == "REFERENCES")
    idx_legs = next(i for i, t in enumerate(paras) if t.strip() == "FIGURE LEGENDS")

    disc_text = "\n".join(paras[idx_disc + 1 : idx_conc])
    disc_words = len(disc_text.split())

    # 1. Zero repeated stats in 3 DISCUSSION
    stat_patterns = {
        "P_stat": r"\bP\s*[=<>≤≥]",
        "q_stat": r"\bq\s*[=<>≤≥]",
        "r_stat": r"\br(?:_adj)?\s*[=<>≤≥]",
        "rho_stat": r"ρ\s*[=<>≤≥]",
        "NES": r"\bNES\b",
        "ACME": r"\bACME\b",
        "log2FC": r"log[₂2]FC",
        "mult_x": r"\d+(?:\.\d+)?×",
        "percent": r"%",
        "fold_num": r"\b\d+(?:\.\d+)?-?fold\b",
    }
    disc_hits = {}
    for name, pat in stat_patterns.items():
        m = re.findall(pat, disc_text)
        if m:
            disc_hits[name] = m

    print("=== 1. DISCUSSION STATS & WORD COUNT ===")
    print(f"Discussion word count: {disc_words}")
    print(f"Repeated stat hits in 3 DISCUSSION: {disc_hits if disc_hits else 'NONE (0 hits - PASS)'}")

    # 2. 100% Citation match
    body_text = "\n".join(paras[:idx_refs])
    ref_paras = [t for t in paras[idx_refs + 1 : idx_legs] if t.strip()]
    n_refs = len(ref_paras)
    cited = expand_citations(body_text)
    expected = set(range(1, n_refs + 1))
    uncited = sorted(expected - cited)
    out_of_range = sorted(cited - expected)
    print("\n=== 2. CITATION INTEGRITY ===")
    print(f"Total verified references: {n_refs}")
    print(f"Cited references count: {len(cited)}")
    print(f"Uncited: {uncited}")
    print(f"Out-of-range: {out_of_range}")

    # 3. Zero occurrences of 'axis' / 'axes' across all DOCX files
    docx_files = [
        OUT_PKG / "01_Manuscript" / "Manuscript.docx",
        OUT_PKG / "01_Manuscript" / "Manuscript_Updated.docx",
        OUT_PKG / "03_Supporting_Information" / "Supporting_Information_S1.docx",
        OUT_PKG / "03_Supporting_Information" / "Supporting_Information_S1_Updated.docx",
        OUT_PKG / "05_Submission_Documents" / "Cover_Letter_iMetaOmics.docx",
        OUT_PKG / "05_Submission_Documents" / "Graphical_TOC_iMetaOmics.docx",
        OUT_PKG / "06_Figures_and_Legends" / "Figures.docx",
    ]
    print("\n=== 3. ZERO 'AXIS' / 'AXES' CHECK ===")
    for f in docx_files:
        txt = "\n".join(read_docx_paras(f))
        hits = re.findall(r"\bax(?:is|es)\b", txt, flags=re.IGNORECASE)
        print(f"  {f.name}: {len(hits)} hits {hits if hits else '(PASS)'}")

    # 4. Yeast / Saccharomyces mentions (body excluding References, and total)
    non_ref_text = "\n".join(paras[:idx_refs] + paras[idx_legs:])
    yeast_non_ref = re.findall(r"\b(?:yeast|Saccharomyces|S\.\s*cerevisiae)\b", non_ref_text, flags=re.IGNORECASE)
    yeast_by_sec = {}
    sec_bounds = [
        ("Title/Abstract/Highlights", 0, next(i for i, t in enumerate(paras) if t.strip() == "1 INTRODUCTION")),
        ("Introduction", next(i for i, t in enumerate(paras) if t.strip() == "1 INTRODUCTION"), next(i for i, t in enumerate(paras) if t.strip() == "2 RESULTS")),
        ("Results", next(i for i, t in enumerate(paras) if t.strip() == "2 RESULTS"), idx_disc),
        ("Discussion", idx_disc, idx_conc),
        ("Conclusion", idx_conc, next(i for i, t in enumerate(paras) if t.strip() == "5 MATERIALS AND METHODS")),
        ("Methods", next(i for i, t in enumerate(paras) if t.strip() == "5 MATERIALS AND METHODS"), idx_refs),
        ("Legends", idx_legs, len(paras)),
    ]
    for sname, a, b in sec_bounds:
        stxt = "\n".join(paras[a:b])
        yeast_by_sec[sname] = len(re.findall(r"\b(?:yeast|Saccharomyces|S\.\s*cerevisiae)\b", stxt, flags=re.IGNORECASE))

    # Compare with backup script's manuscript body (approximate before count)
    bak_txt = BAK_SCRIPT.read_text(encoding="utf-8")
    bak_ms = bak_txt[bak_txt.find("def build_manuscript"):bak_txt.find("refs = [")]
    bak_yeast = len(re.findall(r"\b(?:yeast|Saccharomyces|S\.\s*cerevisiae)\b", bak_ms, flags=re.IGNORECASE))
    print("\n=== 4. YEAST / SACCHAROMYCES MENTION REDUCTION ===")
    print(f"Before (pre-Phase 3 Manuscript body): {bak_yeast} mentions")
    print(f"After (Manuscript excluding References): {len(yeast_non_ref)} mentions -> {yeast_by_sec}")

    # 5. XML Italics check (taxa/genes italicized; English 'but' upright)
    italic_runs = 0
    bad_but_italic = 0
    good_gene_but_italic = 0
    for p in doc.paragraphs[:idx_refs]:
        for r in p.runs:
            if r.italic:
                italic_runs += 1
                if r.text.strip() == "but":
                    # check context: should only be italic if adjacent to '/'
                    bad_but_italic += 1
    # More accurate check: check each paragraph's runs for 'but'
    bad_but_contexts = []
    good_but_contexts = []
    for p in doc.paragraphs[:idx_refs]:
        runs = p.runs
        for idx_r, r in enumerate(runs):
            if r.text == "but" and r.italic:
                prev_t = runs[idx_r - 1].text if idx_r > 0 else ""
                next_t = runs[idx_r + 1].text if idx_r + 1 < len(runs) else ""
                if prev_t.endswith("/") or next_t.startswith("/"):
                    good_but_contexts.append(prev_t[-6:] + "[but]" + next_t[:6])
                else:
                    bad_but_contexts.append(prev_t[-10:] + "[but]" + next_t[:10])
    print("\n=== 5. XML ITALICS CHECK ===")
    print(f"Total italicized runs in Manuscript body: {italic_runs}")
    print(f"Gene 'but' properly italicized (atoD/but, but/buk): {len(good_but_contexts)} -> {good_but_contexts}")
    print(f"English 'but' wrongly italicized: {len(bad_but_contexts)} -> {bad_but_contexts}")

    # 6. Supporting Information S2 Excel sheets & Table Placement Check
    xlsx_path = OUT_PKG / "03_Supporting_Information" / "Supporting_Information_S2_Tables.xlsx"
    wb = openpyxl.load_workbook(xlsx_path, read_only=True)
    print("\n=== 6. SUPPORTING INFORMATION S2 EXCEL ===")
    for s in ["Table S18_Prevotella_Ecotypes", "Table S19_Causal_Mediation", "Table S20_Targeted_33Gene_FDR"]:
        if s in wb.sheetnames:
            ws = wb[s]
            rows = sum(1 for _ in ws.iter_rows())
            cols = ws.max_column
            print(f"  {s}: PRESENT ({rows} rows x {cols} cols)")
        else:
            print(f"  {s}: MISSING!")

    print("\n=== 7. TABLE PLACEMENT & FIGURE S5 LEGEND CHECK ===")
    ms_tables = len(doc.tables)
    si_doc = Document(OUT_PKG / "03_Supporting_Information" / "Supporting_Information_S1.docx")
    si_text = "\n".join(p.text for p in si_doc.paragraphs)
    print(f"  Tables in Manuscript.docx: {ms_tables} {'(PASS - 0 tables)' if ms_tables == 0 else '(FAIL)'}")
    print(f"  'Table 1' mentions in Manuscript.docx: {len(re.findall(r'Table 1\\b', '\\n'.join(paras), flags=re.IGNORECASE))}")
    print(f"  'Table S21' mentions in Manuscript.docx: {len(re.findall(r'Table S21\\b', '\\n'.join(paras)))}")
    print(f"  Tables in Supporting_Information_S1.docx: {len(si_doc.tables)} {'(PASS - Table S21 present)' if len(si_doc.tables) == 1 else '(CHECK)'}")
    print(f"  'Table S21.' heading in SI S1: {'PASS' if 'Table S21. Dietary ingredients and nutrient composition' in si_text else 'FAIL'}")
    print(f"  'across the rumen–serum–liver cascade' in SI S1 Fig S5 legend: {'PASS' if 'across the rumen–serum–liver cascade' in si_text else 'FAIL'}")

    print("\n=== 8. FINAL TITLE CONSISTENCY CHECK ===")
    expected_title = "Genome-resolved Prevotella ecotype partitioning reprograms ruminal fermentation and hepatic lipid metabolism"
    for f in docx_files:
        d = Document(f)
        full_t = "\n".join(p.text for p in d.paragraphs)
        has_title = expected_title in full_t
        # Check Prevotella in title paragraph is italicized
        italic_ok = False
        for p in d.paragraphs:
            if expected_title in p.text:
                italic_ok = any(r.italic and "Prevotella" in r.text for r in p.runs)
                break
        print(f"  {f.name}: title={'PASS' if has_title else 'FAIL'}, Prevotella_italic={'PASS' if italic_ok else 'FAIL'}")

if __name__ == "__main__":
    main()
