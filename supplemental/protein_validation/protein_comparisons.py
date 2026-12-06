"""Supplemental, portable reanalysis of the protein comparisons in Figures 2–5."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy import stats


def records(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        header = reader.fieldnames or []
        if len(set(header)) != len(header):
            raise ValueError(f"Duplicate column names in {path}")
        return header, list(reader)


def save(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        writer.writerows(rows)


def run(mode, matrix, metadata, output, id_column, gene_column=None):
    hdr, rows = records(matrix)
    mh, meta = records(metadata)
    if not {"sample", "group"}.issubset(mh):
        raise ValueError("Metadata must contain sample and group")
    ns = [r["sample"] for r in meta]
    labels = np.array([r["group"] for r in meta])
    if (not ns or len(ns) != len(set(ns)) or not all(ns) or
            set(labels) != {"Control", "AS"} or not set(ns) <= set(hdr)):
        raise ValueError("Metadata must identify distinct matrix samples in groups AS and Control")
    a = labels == "AS"
    if min(a.sum(), (~a).sum()) < 2:
        raise ValueError("Each group needs at least two independent samples")
    if id_column not in hdr or (gene_column is not None and gene_column not in hdr):
        raise ValueError("Identifier or gene column not found")
    names, genes, values, seen = [], [], [], set()
    for r in rows:
        identifier = r[id_column]
        if not identifier:
            raise ValueError("Empty protein ID")
        if mode == "spatial":
            gene = r[gene_column] if gene_column is not None else identifier.partition("_")[2]
            if not gene or gene in seen:
                continue
            seen.add(gene)  # historical order: first row per nonempty gene
        else:
            gene = ""
        names.append(identifier)
        genes.append(gene)
        values.append([float(r[n]) for n in ns])
    x = np.asarray(values, dtype=float)
    if len(set(names)) != len(names) or not values or not np.isfinite(x).all():
        raise ValueError("Analyzed rows must have distinct protein IDs and finite abundances")
    # Spatial tests use stored log2 values; serum tests use linear abundance.
    linear = np.exp2(x) if mode == "spatial" else x
    if not np.isfinite(linear).all() or np.any(linear < 0):
        raise ValueError("Invalid linear abundances after scale conversion")
    avg_a, avg_c = linear[:, a].mean(1), linear[:, ~a].mean(1)
    if np.any(avg_a <= 0) or np.any(avg_c <= 0):
        raise ValueError("This analysis requires positive group mean abundance")
    fc = avg_a / avg_c
    p = stats.ttest_ind(x[:, a], x[:, ~a], axis=1, equal_var=(mode == "spatial")).pvalue
    if not np.isfinite(p).all():
        raise ValueError("Undefined t-test; check features with zero within-group variance")
    if mode == "serum":
        q = stats.false_discovery_control(p, method="bh")
        contaminant = np.array([i.startswith("contam_") for i in names])
        selected = (q < .05) & ((fc > 1.2) | (fc < 1 / 1.2)) & ~contaminant
    else:
        q = [""] * len(x)
        contaminant = np.zeros(len(x), dtype=bool)
        selected = p <= .05
    classes = np.where(contaminant, "Excluded_contaminant",
                       np.where(selected, np.where(fc > 1, "Up", np.where(fc < 1, "Down", "Equal")),
                                "NoSignificant"))
    output = Path(output)
    output.mkdir(parents=True, exist_ok=False)
    save(output / "comparisons.csv", ["protein_id", "gene", "FC", "log2FC", "P", "BH_P", "class"],
         zip(names, genes, fc, np.log2(fc), p, q, classes))
    if np.count_nonzero(selected) < 2:
        return  # PCA needs two or more features; the full comparison is still available
    f = x[selected, :].T
    sd = f.std(axis=0, ddof=1)
    if np.any(sd == 0):
        raise ValueError("Undefined unit-variance scaling for a selected feature")
    u, s, vt = np.linalg.svd((f - f.mean(axis=0)) / sd, full_matrices=False)
    # Canonical positive maximum-absolute loading; flipping an axis preserves PCA.
    signs = np.sign(vt[np.arange(len(s)), np.abs(vt).argmax(axis=1)])
    scores = u * s * signs
    percent = 100 * s**2 / (s**2).sum()
    save(output / "pca_scores.csv", ["sample", "group", "PC1", "PC2"],
         zip(ns, labels, scores[:, 0], scores[:, 1]))
    save(output / "pca_loadings.csv", ["protein_id", "PC1", "PC2"],
         zip(np.array(names)[selected], vt[0]*signs[0], vt[1]*signs[1]))
    save(output / "pca_variance.csv", ["component", "percent"],
         [(i+1, v) for i, v in enumerate(percent)])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["spatial", "serum"])
    parser.add_argument("matrix")
    parser.add_argument("metadata")
    parser.add_argument("output", help="New output directory (must not already exist)")
    parser.add_argument("--id-column", default="protein_id", help="Use an empty string for an unnamed ID column")
    parser.add_argument("--gene-column", help="Spatial only; default: suffix after first underscore in protein ID")
    args = parser.parse_args()
    run(args.mode, args.matrix, args.metadata, args.output, args.id_column, args.gene_column)
