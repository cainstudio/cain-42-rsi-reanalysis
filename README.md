# CAIN-42 — independent re-analysis of the RSD-1 docket

**AGI: NOT ESTABLISHED · RSI: EXPERIMENTAL**

The RSD-1 docket classifies 50 matched contrasts as `CONFIRMED`, `INFORMATIVE_NULL`, `UNDERPOWERED`, `SIGNIFICANT_BELOW_SESOI` or `IDENTICAL_BY_CONSTRUCTION`. This repository recomputes all 50 from the **paired unit rows** with **scipy** — a different implementation from the one that produced them — and compares every field.

**Result of our own run:** 50 contrasts recomputed, **0 mismatches** (`RESULTS.json`, scipy 1.18.1).

```bash
pip install scipy
python3 reanalyse.py bundle/RSD_ROWS.json bundle/RSD_RUN_REPORT.json
```

If you get a mismatch, the docket is wrong and should be withdrawn. The rows are `bundle/RSD_ROWS.json`; the published statistics are `bundle/RSD_RUN_REPORT.json`; the rules are stated in `reanalyse.py` (alpha 0.05, SESOI 0.05, power 0.80).

This does not audit whether the 50 contrasts were well chosen — RSD-1 itself reports that 80% of them were underpowered. It audits whether the arithmetic and the classification are reproducible.

**AGI: NOT ESTABLISHED · RSI: EXPERIMENTAL**
