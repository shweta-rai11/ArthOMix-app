#!/usr/bin/env python3
"""Rebuild the app's three cross-omics eQTL/mQTL tables in the thesis version.

    data/preloaded/cross_omics/tables/cross_omics_eQTL_mQTL_{female,male,combined}.csv

They start from the tables written by
reproduce/original_pipelines/CROSSOMICS_thesis_Dropbox_Research_Q4_COPY/cross_Omics_Sexstratified_COPY/
scripts/01_cross_omics_eqtl_mqtl_biomarkers.R (as bundled in the app before 5 Dec 2026, commit
2d545f2), which used the pooled MR FDR and the earlier DMRcate regions. The thesis (Chapter 4)
counts MR genes with the within-sex FDR and uses the dmrff methylation evidence, so two edits are
applied, nothing else is recomputed:

  1. eQTL_MR_FDR / eQTL_MR_significant  <- FDR_stratum, sheet 2b_MR_primary of
     data/preloaded/transcriptomics/results/tables/MR_{sex}_all_tables.xlsx (bundled with the app).
  2. DMP_* / DMR_* columns              <- the thesis evidence table
     INTEGRATED_OMICS 03_overlap_network_and_direction_tests/tables/script_output/
     MASTER_cross_omics_gene_by_sex.csv (columns M_DMP_best_*, M_DMR_*); CpG chromosome/position
     from the Illumina 450k annotation (R package IlluminaHumanMethylation450kanno.ilmn12.hg19);
     DMR_ncpgs from the region tables 05_DIFFERENTIALLY_METHYLATED_REGIONS/TABLE/dmr_{sex}_full.csv
     (METHYLOMICS); the cross-layer flags are recomputed from the new columns.

Every input is downloaded from the public GitHub repositories at fixed commits. Run from the app
root (the folder with global.R):

    python3 reproduce/crossomics/02_thesis_eqtl_mqtl_tables.py            # writes to reproduce/crossomics/output/
    python3 reproduce/crossomics/02_thesis_eqtl_mqtl_tables.py --check    # also compares with the bundled files

Needs Python 3 with pandas and openpyxl, and R with data.table and
IlluminaHumanMethylation450kanno.ilmn12.hg19 (both in renv.lock).
"""
import argparse, csv, hashlib, io, math, os, subprocess, sys, tempfile, urllib.request

import pandas as pd

APP_REPO, APP_BASE_COMMIT = "shweta-rai11/ArthOMix-app", "2d545f2287b9b763e5a0c2cdceaf5945fd5c8330"
INTEGRATED, INTEGRATED_COMMIT = "shweta-rai11/INTEGRATED_OMICS", "766b1bae0e111cc7f91e3bdfdb33606cd41282e1"
METHYL, METHYL_COMMIT = "shweta-rai11/METHYLOMICS", "bf59448c7a54b8815969d35a6a4725af5cc25da2"
MASTER_PATH = "03_overlap_network_and_direction_tests/tables/script_output/MASTER_cross_omics_gene_by_sex.csv"
TABLES = "data/preloaded/cross_omics/tables"
# Gene symbols renamed by HGNC since the app tables were built: app symbol -> thesis symbol.
ALIAS = {"HIST1H4C": "H4C3", "HEATR2": "DNAAF5", "C12orf45": "NOPCHAP1", "C19orf54": "ACTMAP", "C5orf44": "TRAPPC13"}


def fetch(repo, commit, path, cache):
    """Download one file from a public GitHub repository (Git LFS files included)."""
    dest = os.path.join(cache, repo.replace("/", "_"), commit[:7], path)
    if not os.path.exists(dest):
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        data = urllib.request.urlopen(f"https://raw.githubusercontent.com/{repo}/{commit}/{path}").read()
        if data.startswith(b"version https://git-lfs.github.com/spec/v1"):
            data = urllib.request.urlopen(f"https://media.githubusercontent.com/media/{repo}/{commit}/{path}").read()
        with open(dest, "wb") as f:
            f.write(data)
    return dest


def fmt(v):
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return ""
    if isinstance(v, bool) or str(v) in ("True", "False"):
        return "TRUE" if str(v) == "True" else "FALSE"
    return repr(float(v)) if isinstance(v, float) else str(v)


def tf(v):
    return "TRUE" if v else "FALSE"


def cpg_positions(cpgs, work):
    """chr and hg19 position of each CpG from the Illumina 450k annotation (R)."""
    src, out = os.path.join(work, "cpgs.txt"), os.path.join(work, "cpg_pos.csv")
    with open(src, "w") as f:
        f.write("\n".join(cpgs) + "\n")
    r = ('suppressMessages({library(data.table); library(IlluminaHumanMethylation450kanno.ilmn12.hg19)});'
         'data(Locations, package = "IlluminaHumanMethylation450kanno.ilmn12.hg19"); L <- as.data.frame(Locations);'
         f'cpgs <- readLines("{src}"); fwrite(data.table(cpg = cpgs, chr = L[cpgs, "chr"], pos = L[cpgs, "pos"]), "{out}")')
    subprocess.run(["Rscript", "-e", r], check=True, stderr=subprocess.DEVNULL)
    return pd.read_csv(out).set_index("cpg")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default="reproduce/crossomics/output")
    ap.add_argument("--cache", default=os.path.join(tempfile.gettempdir(), "arthomix_crossomics_inputs"))
    ap.add_argument("--check", action="store_true", help="compare the result with the bundled files")
    a = ap.parse_args()
    if not os.path.exists("global.R"):
        sys.exit("Run from the app root (the folder that holds global.R).")
    os.makedirs(a.out, exist_ok=True)

    # Inputs
    master = pd.read_csv(fetch(INTEGRATED, INTEGRATED_COMMIT, MASTER_PATH, a.cache), low_memory=False)
    ev = {(r.sex, r.gene): r for _, r in master.iterrows()}
    stratum_fdr = {}
    for sex in ("female", "male"):
        p = pd.read_excel(f"data/preloaded/transcriptomics/results/tables/MR_{sex}_all_tables.xlsx",
                          sheet_name="2b_MR_primary", dtype={"gene": str})
        stratum_fdr[sex] = dict(zip(p.gene, p.FDR_stratum))
    ncpgs = {}
    for sex in ("female", "male"):
        d = pd.read_csv(fetch(METHYL, METHYL_COMMIT, f"05_DIFFERENTIALLY_METHYLATED_REGIONS/TABLE/dmr_{sex}_full.csv", a.cache))
        for _, r in d.iterrows():
            ncpgs[(sex, f"{r.seqnames}:{int(r.start)}-{int(r.end)}")] = int(r["no.cpgs"])
    cpgs = sorted({c for c in master.M_DMP_best_cpg.dropna() if isinstance(c, str) and c})
    with tempfile.TemporaryDirectory() as work:
        pos = cpg_positions(cpgs, work)

    ok = True
    for name in ("female", "male", "combined"):
        base = fetch(APP_REPO, APP_BASE_COMMIT, f"ArthOMix/{TABLES}/cross_omics_eQTL_mQTL_{name}.csv", a.cache)
        text = open(base, newline="").read()
        nl = "\r\n" if "\r\n" in text else "\n"
        rows = list(csv.reader(io.StringIO(text)))
        h = rows[0]
        ix = {c: h.index(c) for c in h}

        # 1. within-sex MR FDR
        for r in rows[1:]:
            if r[ix["in_eQTL_MR_panel"]] != "TRUE":
                continue
            v = stratum_fdr[r[ix["sex"]]].get(r[ix["gene"]])
            if v is None or pd.isna(v):
                continue
            r[ix["eQTL_MR_FDR"]] = repr(float(v))
            r[ix["eQTL_MR_significant"]] = tf(v < 0.05)

        # 2. thesis methylation evidence
        missing = []
        for r in rows[1:]:
            sx, g = r[ix["sex"]], r[ix["gene"]]
            e = ev.get((sx, g)) if (sx, g) in ev else ev.get((sx, ALIAS.get(g, g)))
            if e is None:
                missing.append(f"{sx}:{g}")
                continue
            cpg = e.M_DMP_best_cpg if isinstance(e.M_DMP_best_cpg, str) and e.M_DMP_best_cpg else ""
            r[ix["DMP_top_cpg"]] = cpg
            r[ix["DMP_cpg_chr"]] = str(pos.loc[cpg, "chr"]) if cpg in pos.index else ""
            r[ix["DMP_cpg_pos_hg19"]] = str(int(pos.loc[cpg, "pos"])) if cpg in pos.index else ""
            r[ix["DMP_dbeta"]] = fmt(e.M_DMP_best_dbeta)
            r[ix["DMP_fdr_bacon"]] = fmt(e.M_DMP_best_FDR)
            r[ix["DMP_direction"]] = ("hyper" if e.M_DMP_best_dbeta > 0 else "hypo") if not pd.isna(e.M_DMP_best_dbeta) else ""
            dmp = bool(e.M_DMP is True or str(e.M_DMP) == "True")
            r[ix["DMP_genomewide_significant"]] = tf(dmp)
            r[ix["DMP_suggestive_only"]] = ""
            has = isinstance(e.M_DMR_best, str) and e.M_DMR_best != ""
            r[ix["DMR_id"]] = e.M_DMR_best if has else ""
            r[ix["DMR_ncpgs"]] = str(ncpgs.get((sx, e.M_DMR_best), "")) if has else ""
            r[ix["DMR_meandiff"]] = fmt(e.M_DMR_meandiff) if has else ""
            r[ix["DMR_fdr"]] = fmt(e.M_DMR_FDR) if has else ""
            r[ix["DMR_direction"]] = e.M_DMR_dir if has else "no overlapping DMR"
            dmr = bool(e.M_DMR is True or str(e.M_DMR) == "True")
            r[ix["DMR_significant"]] = tf(dmr)
            deg = r[ix["DEG_significant"]] == "TRUE"
            r[ix["methylation_significant_DMP_or_DMR"]] = tf(dmp or dmr)
            r[ix["cross_omics_significant_both_layers"]] = tf(deg and dmp)
            r[ix["cross_omics_significant_DEG_and_DMR"]] = tf(deg and dmr)
            mdir, ddir = r[ix["DMP_direction"]], r[ix["DEG_direction"]]
            r[ix["direction_combo"]] = (f"{mdir} / {'up' if ddir == 'Up in RA' else 'down'}"
                                        if mdir and ddir in ("Up in RA", "Down in RA") else "")

        buf = io.StringIO()
        csv.writer(buf, lineterminator=nl).writerows(rows)
        out_path = os.path.join(a.out, f"cross_omics_eQTL_mQTL_{name}.csv")
        with open(out_path, "w", newline="") as f:
            f.write(buf.getvalue())
        sig = {}
        for r in rows[1:]:
            sig.setdefault(r[ix["sex"]], 0)
            sig[r[ix["sex"]]] += (r[ix["eQTL_MR_significant"]] == "TRUE") and (r[ix["in_eQTL_MR_panel"]] == "TRUE")
        line = f"{name:9s} rows {len(rows) - 1:3d}  MR-supported genes {sig}"
        if missing:
            line += f"  (not in the thesis evidence table, methylation columns kept: {', '.join(missing)})"
        if a.check:
            same = (hashlib.sha256(open(out_path, "rb").read()).hexdigest() ==
                    hashlib.sha256(open(os.path.join(TABLES, os.path.basename(out_path)), "rb").read()).hexdigest())
            ok &= same
            line += "  identical to bundled file" if same else "  DIFFERS from bundled file"
        print(line)
    if a.check and not ok:
        sys.exit(1)


if __name__ == "__main__":
    main()
