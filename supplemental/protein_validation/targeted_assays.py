"""Compute two-group behavior, Western blot and RT-qPCR endpoint statistics."""
import argparse
from collections import defaultdict
import csv
from pathlib import Path

import numpy as np
from scipy import stats


def stars(p):
    return next((s for threshold, s in [(1e-4, "****"), (1e-3, "***"), (1e-2, "**"), (.05, "*")]
                 if p < threshold), "")


def write(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def compute(mode, input_file, outdir):
    with Path(input_file).open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        hdr = reader.fieldnames or []
        required = {"endpoint", "group", "sample"}
        if mode == "behavior":
            required.add("value")
        elif mode == "qpcr":
            required |= {"replicate", "target_ct", "gapdh_ct"}
        else:
            if not {"target_gray", "gapdh_gray"} <= set(hdr):
                required.add("target_over_gapdh")
        if not required <= set(hdr) or len(set(hdr)) != len(hdr):
            raise ValueError("Missing or duplicate columns; refer to the input schema")
        by_sample = defaultdict(list)
        for r in reader:
            key = (r["endpoint"], r["group"], r["sample"])
            if not all(key) or r["group"] not in ("Control", "AS"):
                raise ValueError("Use nonempty endpoint and sample IDs and Control/AS group codes")
            by_sample[key].append(r)
    by_endpoint = defaultdict(lambda: defaultdict(list))
    for (endpoint, group, sample), rr in by_sample.items():
        if mode == "qpcr":
            tech = [r["replicate"] for r in rr]
            if len(tech) != 3 or len(set(tech)) != 3 or not all(tech):
                raise ValueError("Expected three uniquely labeled technical records per biological sample")
            target = [float(r["target_ct"]) for r in rr]
            ref = [float(r["gapdh_ct"]) for r in rr]
            test_value = float(np.mean(target) - np.mean(ref))
            display = np.exp2(-test_value)
        else:
            if len(rr) != 1:
                raise ValueError("Repeated record for a biological sample within an endpoint")
            r = rr[0]
            if mode == "behavior":
                display = float(r["value"])
            elif {"target_gray", "gapdh_gray"} <= set(hdr):
                den = float(r["gapdh_gray"])
                if den <= 0:
                    raise ValueError("GAPDH intensity must be positive")
                display = float(r["target_gray"]) / den
                if "target_over_gapdh" in hdr and not np.isclose(display, float(r["target_over_gapdh"]),
                                                                 rtol=1e-7, atol=1e-12):
                    raise ValueError("Stored target/GAPDH disagrees with intensity columns")
            else:
                display = float(r["target_over_gapdh"])
            test_value = display
        if not np.isfinite([test_value, display]).all():
            raise ValueError("Nonfinite input or transformed value")
        by_endpoint[endpoint][group].append((sample, test_value, display))
    if not by_endpoint:
        raise ValueError("No input observations")
    metric = {"behavior": "observed_value", "wb": "target/GAPDH", "qpcr": "biological_DeltaCt"}[mode]
    summary, samples = [], []
    for endpoint, groups in by_endpoint.items():
        n = 6 if mode == "behavior" else 3
        if any(len(groups[g]) != n for g in ["Control", "AS"]):
            raise ValueError(f"{endpoint}: expected {n} independent samples per arm")
        tx = [np.array([v[1] for v in groups[g]]) for g in ["Control", "AS"]]
        dx = [np.array([v[2] for v in groups[g]]) for g in ["Control", "AS"]]
        tr = stats.ttest_ind(tx[1], tx[0], equal_var=True)
        if not np.isfinite(tr.pvalue):
            raise ValueError(f"{endpoint}: undefined t-test")
        scale = dx[0].mean() if mode == "qpcr" else 1
        if scale == 0 or (mode == "wb" and dx[0].mean() == 0):
            raise ValueError("Undefined normalization/effect")
        row = {"endpoint": endpoint, "test_scale": metric, "n_per_group": n,
               "t_AS_minus_Control": tr.statistic, "df": 2*n-2, "P": tr.pvalue,
               "stars": stars(tr.pvalue), "effect_type": "mean_difference" if mode == "behavior" else "ratio_of_means",
               "effect": dx[1].mean()-dx[0].mean() if mode=="behavior" else dx[1].mean()/dx[0].mean()}
        if mode == "behavior":
            half = stats.t.ppf(.975, 2*n-2) * np.sqrt((tx[0].var(ddof=1) + tx[1].var(ddof=1))/n)
            row.update(CI95_low=row["effect"]-half, CI95_high=row["effect"]+half)
        for idx, g in enumerate(["Control", "AS"]):
            vals = dx[idx]/scale
            row.update({f"{g}_display_mean": vals.mean(), f"{g}_display_SD": vals.std(ddof=1),
                        f"{g}_display_SEM": vals.std(ddof=1)/np.sqrt(n)})
            for (sample, v, _), val in zip(groups[g], vals):
                samples.append(dict(endpoint=endpoint, group=g, sample=sample, test_value=v, display_value=val))
        summary.append(row)
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=False)
    write(outdir/"statistics.csv", summary)
    write(outdir/"biological_values.csv", samples)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["behavior", "wb", "qpcr"])
    parser.add_argument("input")
    parser.add_argument("output", help="New output directory (must not already exist)")
    args = parser.parse_args()
    compute(args.mode, args.input, args.output)
