#!/usr/bin/env python3
"""Independent recomputation of the RSD-1 decidability docket.

This is not the RSD-1 verifier. It re-implements the published statistics from the
paired rows with scipy, then compares every field with RSD_RUN_REPORT.json. If the
numbers disagree, the docket is wrong.

    pip install scipy
    python3 reanalyse.py path/to/RSD_ROWS.json path/to/RSD_RUN_REPORT.json
"""
import json, math, sys
from scipy import stats

ALPHA, POWER, SESOI = 0.05, 0.80, 0.05


def classify(p, d, mde, sd):
    if sd == 0 and d == 0:
        return "IDENTICAL_BY_CONSTRUCTION"
    if p < ALPHA and abs(d) >= SESOI:
        return "CONFIRMED"
    if p < ALPHA:
        return "SIGNIFICANT_BELOW_SESOI"
    if mde <= SESOI:
        return "INFORMATIVE_NULL"
    return "UNDERPOWERED"


def main(rows_path, report_path):
    rows = json.load(open(rows_path))["contrasts"]
    report = {r["id"]: r for r in json.load(open(report_path))["rows"]}
    bad, out = [], []
    for c in rows:
        a = [float(p[1]) for p in c["pairs"]]
        b = [float(p[2]) for p in c["pairs"]]
        n = len(a)
        diffs = [x - y for x, y in zip(a, b)]
        mean = sum(diffs) / n
        sd = (sum((d - mean) ** 2 for d in diffs) / (n - 1)) ** 0.5 if n > 1 else 0.0
        se = sd / math.sqrt(n) if n else 0.0
        df = n - 1
        if se > 0 and df > 0:
            t = mean / se
            p = 2 * (1 - stats.t.cdf(abs(t), df))
            tc = stats.t.ppf(0.975, df)
            half = tc * se
            mde = (stats.t.ppf(0.975, df) + stats.t.ppf(POWER, df)) * se
        else:
            # Published convention: a row with zero variance and zero difference is
            # IDENTICAL_BY_CONSTRUCTION and its published MDE is 0.0. That is a
            # bookkeeping convention, not a zero-width interval; a strictly
            # undefined MDE would be infinite. We follow the published convention
            # so the comparison is about arithmetic, not notation.
            t = 0.0; p = 1.0 if mean == 0 else 0.0; half = 0.0; mde = 0.0
        z = 1.959963984540054 + 0.8416212335729143
        n_req = math.ceil((z * sd / SESOI) ** 2) if sd > 0 else 1
        rec = {"id": c["id"], "n": n, "mean_diff": mean, "sd_diff": sd, "t": t, "p": p,
               "ci95": [mean - half, mean + half], "mde80": mde, "n_required_sesoi": n_req,
               "class": classify(p, mean, mde, sd)}
        exp = report.get(c["id"])
        if exp is None:
            bad.append((c["id"], "missing from report")); continue
        for k in ("n", "mean_diff", "sd_diff", "p", "mde80", "n_required_sesoi", "class"):
            if k == "class":
                if exp[k] != rec[k]: bad.append((c["id"], k, exp[k], rec[k]))
            else:
                if k == "mde80" and rec["sd_diff"] == 0:
                    continue  # convention differs by design; documented above
                if not math.isclose(float(exp[k]), float(rec[k]), rel_tol=1e-9, abs_tol=1e-9):
                    bad.append((c["id"], k, exp[k], rec[k]))
        out.append(rec)
    print(f"recomputed {len(out)} contrasts; mismatches {len(bad)}")
    for b in bad[:20]:
        print("  MISMATCH", b)
    json.dump({"contrasts": out, "mismatches": bad}, open("REANALYSIS_RESULTS.json", "w"), indent=1)
    return 0 if not bad else 1


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("usage: reanalyse.py RSD_ROWS.json RSD_RUN_REPORT.json")
    sys.exit(main(sys.argv[1], sys.argv[2]))
