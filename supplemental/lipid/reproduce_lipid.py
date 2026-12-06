"""Reproduce the revised Figure 6 statistics and supplementary lipid pathway analysis."""
import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

import numpy as np
from openpyxl import load_workbook
from scipy.stats import hypergeom, spearmanr, ttest_ind

CLASSES = ("LPC", "TG", "CE", "PC-O", "SM", "PE-O", "Cer-NS", "Eicosanoid")
SAMPLES = ("C4", "C8", "C10", "C11", "C14", "C17", "AS5", "AS6", "AS9", "AS12", "AS15", "AS21")
PAIRED = {"C8", "C11", "C17", "AS6", "AS12", "AS15"}
MODULES = ("Serum acute inflammation", "Serum coagulation",
           "Paired CA1 mitochondrial/TCA", "Paired CA1 proteostasis")
BOOT = 10_000


def csv_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def rows(book, sheet):
    it = iter(book[sheet].values)
    header = next(it)
    return [dict(zip(header, r)) for r in it if any(x is not None for x in r)]


def write(directory, filename, records):
    with (directory / filename).open("x", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def unique(records, key):
    out = {r[key]: r for r in records}
    if len(out) != len(records) or "" in out or None in out:
        raise ValueError(f"Expected nonblank unique identifiers in {key!r}")
    return out


def number(x):
    if x in (None, "", "N/A", "NA", "#N/A"):
        return np.nan
    v = float(x)
    if not np.isfinite(v) or v < 0:
        raise ValueError(f"Unexpected linear abundance: {x!r}")
    return v


def zrow(x):
    sd = x.std(axis=1, ddof=1, keepdims=True)
    if not np.all(np.isfinite(sd) & (sd > 0)):
        raise ValueError("Feature-wise standardization needs positive finite SD")
    return (x - x.mean(axis=1, keepdims=True)) / sd


def comparison(x, observed_only):
    c = x[:, :6]
    a = x[:, 6:]
    # Rows with insufficient observed samples remain untested in the sensitivity analysis.
    valid = (np.isfinite(c).sum(1) >= 2) & (np.isfinite(a).sum(1) >= 2)
    p = np.full(len(x), np.nan)
    fc = p.copy()
    use = np.flatnonzero(valid)
    if len(use):
        p[use] = ttest_ind(a[use], c[use], axis=1, equal_var=False,
                           nan_policy="omit" if observed_only else "raise").pvalue
        ma, mc = np.nanmean(a[use], axis=1), np.nanmean(c[use], axis=1)
        halfmin = np.min(np.where(x[use] > 0, x[use], np.inf), axis=1) / 2
        if np.any(~np.isfinite(halfmin)):
            raise ValueError("A tested lipid lacks positive abundance")
        shift = np.where((mc == 0) | (ma == 0), halfmin, 0)
        fc[use] = (ma + shift) / (mc + shift)
    return p, fc, (p <= 0.05) & (np.abs(np.log2(fc)) > 1)


def bh(p):
    p = np.asarray(p)
    if not np.all(np.isfinite(p)):
        raise ValueError("The cross-omics family contains undefined P values")
    ix = np.argsort(p)
    out = np.empty(len(ix))
    out[ix] = np.minimum(1, np.minimum.accumulate((p[ix] * len(ix) / np.arange(1, len(ix)+1))[::-1])[::-1])
    return out


def matrix(path, preferred_id):
    rs = csv_rows(path)
    return unique(rs, preferred_id if preferred_id in rs[0] else next(iter(rs[0])))


def group_center(x, mask):
    x = np.asarray(x, dtype=float).copy()
    for ix in (mask, ~mask):
        x[ix] -= x[ix].mean()
    return x


def pca(x, directory):
    u, s, vt = np.linalg.svd(zrow(x).T, full_matrices=False)
    for i, row in enumerate(vt):
        if row[np.argmax(abs(row))] < 0:
            u[:, i] *= -1
    pct = 100 * s**2 / sum(s**2)
    write(directory, "6A_scores.csv", [
        {"sample": name, "PC1": u[i, 0]*s[0], "PC2": u[i, 1]*s[1]} for i, name in enumerate(SAMPLES)])
    write(directory, "6A_variance.csv", [
        {"component": i+1, "variance_percent": v, "n_input_lipids": len(x)} for i, v in enumerate(pct)])


def class_and_candidates(book, lipids, z, x, rng, directory, frontal):
    lookup = {r["Index"]: i for i, r in enumerate(lipids)}
    membership = defaultdict(list)
    for r in rows(book, "Class_members"):
        membership[r["Lipid_class"]].append(r["Feature_ID"])
    scores, tests = {}, []
    for cl in CLASSES:
        members = membership[cl]
        expected = {r["Index"] for r in lipids if r["Class II"] == cl}
        if not expected or set(members) != expected or len(members) != len(expected):
            raise ValueError(f"Class membership disagrees with Class II for {cl}")
        score = z[[lookup[k] for k in members]].mean(axis=0)
        scores[cl] = dict(zip(SAMPLES, score))
        a, c = score[6:], score[:6]
        aa, cc = a[rng.integers(0, 6, (BOOT, 6))], c[rng.integers(0, 6, (BOOT, 6))]
        delta = np.sign(a[:, None] - c).mean()
        lo, hi = np.quantile(np.sign(aa[:, :, None] - cc[:, None, :]).mean((1, 2)), (0.025, 0.975))
        tests.append(dict(lipid_class=cl, n_features=len(members), cliffs_delta=delta, CI_low=lo, CI_high=hi,
                          Welch_P=ttest_ind(a, c, equal_var=False).pvalue))
    write(directory, "6C_class_effects.csv", tests)
    write(directory, "6C_class_scores.csv", [dict(lipid_class=c, sample=s, score=v)
          for c, m in scores.items() for s, v in m.items()])
    ai, ci = rng.integers(0, 3, (BOOT, 3)), rng.integers(0, 3, (BOOT, 3))
    candidates = []
    if frontal:
        r = matrix(frontal, "Feature_ID")["P16546_Sptan1"]
        a = np.array([float(r[k]) for k in ("AS75_2", "AS86_2", "AS91_2")])
        c = np.array([float(r[k]) for k in ("C74_2", "C89_2", "C83_2")])
        p = ttest_ind(a, c, equal_var=True).pvalue
        a, c = np.exp2(a), np.exp2(c)
        lo, hi = np.quantile(np.log2(a[ai].mean(1) / c[ci].mean(1)), (0.025, 0.975))
        candidates.append(dict(candidate="Sptan1 (frontal cortex)", log2FC=np.log2(a.mean()/c.mean()),
                          CI_low=lo, CI_high=hi, test="Student on log2 abundance", P=p))
    j, = [j for j, r in enumerate(lipids) if r["Compounds"] == "LPC(22:6)"]
    a, c = x[j, 6:], x[j, :6]
    aa, cc = a[rng.integers(0, 6, (BOOT, 6))], c[rng.integers(0, 6, (BOOT, 6))]
    lo, hi = np.quantile(np.log2(aa.mean(1) / cc.mean(1)), (0.025, 0.975))
    candidates.append(dict(candidate="LPC(22:6) (serum)", log2FC=np.log2(a.mean()/c.mean()), CI_low=lo,
                           CI_high=hi, test="Welch on linear abundance", P=ttest_ind(a, c, equal_var=False).pvalue))
    write(directory, "6D_candidates.csv", candidates)
    return scores


def cross_omics(book, scores, args):
    modules = defaultdict(dict)
    for r in rows(book, "Module_scores"):
        mod, sample = r["Module"], r["Sample"]
        if sample in modules[mod]:
            raise ValueError(f"Duplicate protein module score for {mod}/{sample}")
        modules[mod][sample] = float(r["Score"])
    if set(modules) != set(MODULES):
        raise ValueError("Unexpected set of protein modules")
    if args.module_members:
        defs = unique(csv_rows(args.module_members), "Module")
        serum = matrix(args.serum_linear, "pro")
        ca1 = matrix(args.ca1_log2, "Feature_ID")
    tests = []
    for mod in MODULES:
        ss = list(modules[mod])
        serum_layer = mod.startswith("Serum ")
        if set(ss) != (set(SAMPLES) if serum_layer else PAIRED):
            raise ValueError(f"Animal identifiers differ from the paired cohort for {mod}")
        x = np.array([modules[mod][s] for s in ss])
        if args.module_members:
            ids = defs[mod]["Measured_features"].split(";")
            if len(set(ids)) != len(ids):
                raise ValueError(f"Duplicate protein in {mod}")
            source = serum if serum_layer else ca1
            m = np.array([[float(source[g][s]) for s in ss] for g in ids])
            xnew = zrow(np.log2(m) if serum_layer else m).mean(axis=0)
            if not np.allclose(xnew, x, atol=1e-9, rtol=0):
                raise ValueError(f"Reconstructed module scores disagree with Module_scores for {mod}")
            x = xnew
        mask = np.array([s.startswith("AS") for s in ss])
        for cl in CLASSES:
            y = [scores[cl][s] for s in ss]
            rho, p = spearmanr(group_center(x, mask), group_center(y, mask))
            tests.append(dict(protein_module=mod, lipid_class=cl, n=len(ss), rho=rho, P=p))
    for row, q in zip(tests, bh([r["P"] for r in tests])):
        row["BH_P_32"] = q
    write(args.out, "6E_correlations.csv", tests)


def pathway_tests(book, lipids, selected, args):
    published = rows(book, "AS_vs_C_KEGG_enrichment")
    tests = []
    if args.kegg_mapping:
        mapping = unique(csv_rows(args.kegg_mapping), "Index")
        if set(mapping) != {r["Index"] for r in lipids}:
            raise ValueError("KEGG mapping must contain exactly the full assay lipid feature set, including unmapped rows")
        ko = {i: set(re.findall(r"ko\d{5}\b", r["kegg_map"])) for i, r in mapping.items()}
        catalog = unique(csv_rows(args.kegg_catalog), "ko_ID")
        if len(catalog) != 108:
            raise ValueError("The enrichment family must be the original 108 tested pathways")
        yes = {r["Index"] for r, keep in zip(lipids, selected) if keep}
        n, N = sum(bool(ko[i]) for i in yes), sum(bool(k) for k in ko.values())
        for kid, r in catalog.items():
            bg = {i for i, hit in ko.items() if kid in hit}
            hits = bg & yes
            tests.append(dict(pathway=r["Kegg_pathway"], ko_ID=kid, hits=len(hits), selected_mapped=n,
                              background_hits=len(bg), background_mapped=N, hit_ids=";".join(sorted(hits))))
        ref = {r["ko_ID"]: r for r in published}
        if {r["ko_ID"] for r in tests if r["hits"]>0} != set(ref):
            raise ValueError("Mapping/catalogue does not reproduce pathways with hits in the supplied workbook")
    else:
        for r in published:
            k, n = map(int, re.match(r"(\d+) out of (\d+)", r["Cluster_frequency"]).groups())
            K, N = map(int, re.match(r"(\d+) out of (\d+)", r["Metabolome_frequency"]).groups())
            tests.append(dict(pathway=r["Kegg_pathway"], ko_ID=r["ko_ID"], hits=k, selected_mapped=n,
                              background_hits=K, background_mapped=N))
    for r in tests:
        p = hypergeom.sf(r["hits"]-1, r["background_mapped"], r["background_hits"], r["selected_mapped"])
        r.update(P=p, Bonferroni_P=min(1, 108*p))
    write(args.out, "KEGG_full_family.csv" if args.kegg_mapping else "KEGG_from_published_counts.csv", tests)


def regional_counts(args, lipid_count):
    out = []
    if args.spatial_table:
        wb = load_workbook(args.spatial_table, read_only=True, data_only=True)
        for name in ("ca1", "am", "fra"):
            rr = rows(wb, "diff_"+name)
            out.append(dict(dataset=name.upper(), tested=len(rr), selected=sum(r["P value"]<=.05 for r in rr)))
        wb.close()
    if args.serum_table:
        wb = load_workbook(args.serum_table, read_only=True, data_only=True)
        rr = rows(wb, "Diff_AS_C")
        n = sum(r["Class"] != "Excluded_contaminant" and r["Adjusted P (BH)"] < .05
                and (r["FC"] > 1.2 or r["FC"] < 1/1.2) for r in rr)
        out.append(dict(dataset="Serum proteins", tested=len(rr), selected=n))
        wb.close()
    out.append(dict(dataset="Serum lipids", tested=lipid_count[0], selected=lipid_count[1]))
    write(args.out, "6F_screening_counts.csv", out)


def run(args):
    if args.out.exists() and any(args.out.iterdir()):
        raise ValueError("Choose a new or empty output directory")
    args.out.mkdir(parents=True, exist_ok=True)
    wb = load_workbook(args.lipid_table, read_only=True, data_only=True)
    lipids = rows(wb, "hmdb_anno")
    unique(lipids, "Index")
    obs = np.array([[number(r[s]) for s in SAMPLES] for r in lipids])
    x = np.nan_to_num(obs)
    p, fc, selected = comparison(x, False)
    po, fo, so = comparison(obs, True)
    halfmin = np.min(np.where(x>0, x, np.inf), axis=1)/2
    z = zrow(np.log2(np.where(x>0, x, halfmin[:, None])))
    diff = [dict(id=r["Index"], lipid=r["Compounds"], FC=fc[i], log2FC=np.log2(fc[i]), Welch_P=p[i],
                 selected=bool(selected[i]), observed_only_FC=fo[i], observed_only_P=po[i],
                 observed_only_selected=bool(so[i])) for i,r in enumerate(lipids)]
    write(args.out, "6B_all_lipids.csv", diff)
    ix = sorted(np.flatnonzero(selected), key=lambda i:-fc[i])
    write(args.out, "6B_heatmap.csv", [{"id":lipids[i]["Index"], **dict(zip(SAMPLES,z[i]))} for i in ix])
    pca(x[selected], args.out)
    sc = class_and_candidates(wb, lipids, z, x, np.random.default_rng(20261112), args.out, args.frontal_log2)
    cross_omics(wb, sc, args)
    pathway_tests(wb, lipids, selected, args)
    regional_counts(args, (len(lipids), int(sum(p<=.05))))
    wb.close()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--lipid-table", type=Path, required=True, help="Revised Supplementary material 3 XLSX")
    cli.add_argument("--out", type=Path, required=True, help="New or empty output directory")
    for key, desc in {"spatial-table":"Supplementary material 1 XLSX (Figure 6F counts)",
                      "serum-table":"Supplementary material 2 XLSX (Figure 6F count)",
                      "frontal-log2":"Processed 18-sample spatial log2 matrix CSV (Sptan1 in Figure 6D)",
                      "kegg-mapping":"Lipid Index and kegg_map CSV, including unmapped rows",
                      "kegg-catalog":"CSV with the 108 tested ko_ID and Kegg_pathway values",
                      "module-members":"CSV with Module and semicolon-separated Measured_features",
                      "serum-linear":"Serum protein linear abundance matrix CSV",
                      "ca1-log2":"Paired CA1 log2 protein matrix CSV"}.items():
        cli.add_argument("--"+key, type=Path, help=desc)
    opts = cli.parse_args()
    if bool(opts.kegg_mapping) != bool(opts.kegg_catalog):
        cli.error("Supply --kegg-mapping and --kegg-catalog together")
    trio = [opts.module_members, opts.serum_linear, opts.ca1_log2]
    if any(trio) and not all(trio):
        cli.error("Supply --module-members, --serum-linear, and --ca1-log2 together")
    run(opts)
