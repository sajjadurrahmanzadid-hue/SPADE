"""
outlier_power_simulation.py — Monte Carlo power of SPADE's outlier tests.

For group sizes n = 3..10, draw n values from N(0, 1), shift ONE value by
k standard deviations (k = 0 gives the false-positive rate), and record how
often each test flags that contaminated value:

  * Dixon's Q (r10 ratio, two-sided α = 0.05 critical values, Rorabacher 1991)
  * Grubbs' test (two-sided, α = 0.05)
  * Pooled-residual test: Bonferroni test on externally studentized residuals
    of the one-way ANOVA (spade_stats.residual_outlier_test), simulated for an
    experiment with K = 8 treatments of n replicates each (error df = 8n - 8).

Detection counts only when the test flags the contaminated observation itself
(for k = 0: when the test flags any value). 100 000 replicates per cell.

Run:  python analysis/outlier_power_simulation.py
Writes analysis/outlier_power.csv
"""
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import spade_stats as S  # noqa: E402

SEED, REPS = 20261220, 100_000
K = 8                     # treatments in the pooled-residual design
NS = range(3, 11)
KS = [0, 1, 2, 3, 5, 10, 20, 40]


def grubbs_crit(n, alpha=0.05):
    t = stats.t.ppf(1 - alpha / (2 * n), n - 2)
    return (n - 1) / np.sqrt(n) * np.sqrt(t ** 2 / (n - 2 + t ** 2))


def main():
    rng = np.random.default_rng(SEED)
    rows = []
    for n in NS:
        qc, gc = S.DIXON_Q_CRIT[n], grubbs_crit(n)
        for k in KS:
            x = rng.normal(0.0, 1.0, (REPS, n))
            x[:, 0] += k                           # contaminate observation 0
            order = np.argsort(x, axis=1)
            s = np.take_along_axis(x, order, axis=1)
            rngw = s[:, -1] - s[:, 0]
            q_hi = (s[:, -1] - s[:, -2]) / rngw
            q_lo = (s[:, 1] - s[:, 0]) / rngw
            hi_is_0 = order[:, -1] == 0
            lo_is_0 = order[:, 0] == 0
            if k == 0:
                dixon = (q_hi > qc) | (q_lo > qc)
            else:
                dixon = (hi_is_0 & (q_hi > qc)) | (lo_is_0 & (q_lo > qc))
            dev = np.abs(x - x.mean(axis=1, keepdims=True))
            G = dev.max(axis=1) / x.std(axis=1, ddof=1)
            grubbs = (G > gc) if k == 0 else ((G > gc) & (dev.argmax(axis=1) == 0))
            # pooled-residual test: K treatments × n replicates, obs (0, 0) shifted
            y = rng.normal(0.0, 1.0, (REPS, K, n))
            y[:, 0, 0] += k
            e = y - y.mean(axis=2, keepdims=True)
            hh = 1.0 / n
            dfe = K * n - K
            sse = (e ** 2).sum(axis=(1, 2))
            s2d = (sse[:, None, None] - e ** 2 / (1 - hh)) / (dfe - 1)
            tt = np.abs(e) / np.sqrt(s2d * (1 - hh))
            tcrit = stats.t.ppf(1 - 0.05 / (2 * K * n), dfe - 1)
            if k == 0:
                pooled = (tt > tcrit).any(axis=(1, 2))
            else:
                pooled = tt[:, 0, 0] > tcrit
            rows.append({"n": n, "shift_sd": k,
                         "dixon_rate": dixon.mean(), "grubbs_rate": grubbs.mean(),
                         "pooled_resid_rate": pooled.mean()})
    df = pd.DataFrame(rows)
    out = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outlier_power.csv")
    df.to_csv(out, index=False, float_format="%.4f")
    piv = df.pivot(index="n", columns="shift_sd", values="dixon_rate")
    print("Dixon's Q detection rate (rows n, columns shift in SD):")
    print(piv.round(3).to_string())
    print("\nGrubbs detection rate:")
    print(df.pivot(index="n", columns="shift_sd", values="grubbs_rate").round(3).to_string())
    print("\nPooled-residual (8 treatments) detection rate:")
    print(df.pivot(index="n", columns="shift_sd", values="pooled_resid_rate").round(3).to_string())
    print("\nWrote", out)


if __name__ == "__main__":
    main()
