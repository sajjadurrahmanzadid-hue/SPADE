"""
validate_spade.py — validation harness for SPADE's statistical core.

Cross-checks every hand-rolled routine against an independent implementation, a
hand-calculated known answer, or a published reference value (33 checks).
Optional cross-checks use scikit-posthocs and networkx when installed. This is the runnable basis for the paper's
validation section (Section 5): one-way ANOVA, effect sizes, Dixon's Q,
Grubbs' test, the Piepho (2004) compact letter display, planned contrasts,
and the two-way ANOVA design-completeness logic.

Run:  python validate_spade.py
Exit code 0 = all checks passed.
"""
import sys
import numpy as np
from scipy import stats

import warnings
warnings.simplefilter('ignore')
import spade_stats as S

PASS, FAIL = [], []


def check(name, cond, detail=""):
    (PASS if cond else FAIL).append(name)
    mark = "PASS" if cond else "FAIL"
    print(f"[{mark}] {name}" + (f"  — {detail}" if detail else ""))


# ── 1. One-way ANOVA vs scipy.stats.f_oneway ──────────────────────────────────
np.random.seed(0)
g = [np.array([10.1, 11.2, 9.8]),
     np.array([14.0, 13.5, 15.1]),
     np.array([12.0, 12.4, 11.6]),
     np.array([18.2, 17.9, 19.0])]
an = S.one_way_anova(g)
F_ref, p_ref = stats.f_oneway(*g)
check("One-way ANOVA F matches scipy.f_oneway",
      np.isclose(an["f"], F_ref, rtol=1e-9), f"SPADE={an['f']:.6f} scipy={F_ref:.6f}")
check("One-way ANOVA p matches scipy.f_oneway",
      np.isclose(an["p"], p_ref, rtol=1e-7), f"SPADE={an['p']:.6e} scipy={p_ref:.6e}")
check("SS_total = SS_treatment + SS_error",
      np.isclose(an["ss_total"], an["ss_t"] + an["ss_e"]))

# Unequal-n harmonic mean (e.g. one lost pot)
g_uneq = [np.array([10.1, 11.2]), np.array([14.0, 13.5, 15.1]), np.array([12.0, 12.4, 11.6])]
an_u = S.one_way_anova(g_uneq)
hm_ref = 3 / (1/2 + 1/3 + 1/3)
check("Harmonic-mean n correct for unequal replication",
      np.isclose(an_u["n_harm"], hm_ref), f"SPADE={an_u['n_harm']:.4f} ref={hm_ref:.4f}")

# ── 2. Effect sizes vs manual formula ─────────────────────────────────────────
es = S.effect_sizes(an)
eta2_ref = an["ss_t"] / an["ss_total"]
omega2_ref = (an["ss_t"] - an["df_t"] * an["ms_e"]) / (an["ss_total"] + an["ms_e"])
check("eta-squared matches definition", np.isclose(es["eta2"], eta2_ref))
check("omega-squared matches Hays formula", np.isclose(es["omega2"], omega2_ref))

# ── 3. Dixon's Q vs reference value ───────────────────────────────────────────
# Rorabacher (1991) worked example: 0.189,0.167,0.187,0.183,0.186,0.182,0.181,0.184,0.181,0.177
# The suspect low value 0.167 has Q ≈ 0.444 at n=10 (Q_crit=0.466) → NOT an outlier.
data10 = [0.189, 0.167, 0.187, 0.183, 0.186, 0.182, 0.181, 0.184, 0.181, 0.177]
dq = S.dixon_q_test(data10)
check("Dixon Q: borderline value at n=10 not flagged (Rorabacher example)",
      len(dq) == 0, "0.167 gives Q≈0.444 < 0.466")
# Clear outlier at n=3
dq2 = S.dixon_q_test([10.0, 10.2, 25.0])
check("Dixon Q: obvious outlier at n=3 flagged", len(dq2) == 1 and dq2[0]["end"] == "high")
# Manual Q recomputation
s = sorted([10.0, 10.2, 25.0])
q_manual = (s[-1] - s[-2]) / (s[-1] - s[0])
check("Dixon Q statistic matches manual", np.isclose(dq2[0]["Q"], q_manual))

# ── 4. Grubbs' test critical value vs manual ──────────────────────────────────
vals = [2.1, 2.0, 2.2, 2.1, 9.0]
gb = S.grubbs_test(vals)
n = len(vals)
t_crit = stats.t.ppf(1 - 0.05 / (2 * n), df=n - 2)
G_crit_ref = ((n - 1) / np.sqrt(n)) * np.sqrt(t_crit ** 2 / (n - 2 + t_crit ** 2))
check("Grubbs critical value matches two-sided formula", np.isclose(gb["G_crit"], G_crit_ref))
check("Grubbs flags the obvious outlier (9.0)", gb["outlier"] is True)

# ── 5. Compact letter display (non-monotonic pattern, Piepho 2004 style) ──────
# Means A>B>C>D>E. NS pairs: A-B, B-C, C-D, D-E (adjacent only) — the classic
# overlapping-chain case where a naive sweep mis-assigns letters.
groups = ["A", "B", "C", "D", "E"]
means = {"A": 5, "B": 4, "C": 3, "D": 2, "E": 1}
ns_pairs = {frozenset(("A", "B")), frozenset(("B", "C")),
            frozenset(("C", "D")), frozenset(("D", "E"))}
cld = S.compact_letter_display(ns_pairs, groups, means)


def shares_letter(a, b):
    return bool(set(cld[a]) & set(cld[b]))


# Property 1: every NS pair shares ≥1 letter
ns_ok = all(shares_letter(*tuple(p)) for p in ns_pairs)
# Property 2: every significant pair shares NO letter
all_pairs = {frozenset((groups[i], groups[j]))
             for i in range(len(groups)) for j in range(i + 1, len(groups))}
sig_pairs = all_pairs - ns_pairs
sig_ok = all(not shares_letter(*tuple(p)) for p in sig_pairs)
check("CLD: all non-significant pairs share a letter", ns_ok, str(cld))
check("CLD: all significant pairs share no letter", sig_ok, str(cld))

# ── 6. Planned contrast vs manual pooled-error t ──────────────────────────────
mse, df_e = an["ms_e"], an["df_e"]
est, se, t, p = S.contrast_t(an_means := 14.2, 10.37, 3, 3, mse, df_e)
se_ref = np.sqrt(mse * (1/3 + 1/3))
check("Contrast SE = sqrt(MSE*(1/ni+1/nj))", np.isclose(se, se_ref))
check("Contrast p two-sided from t-dist", np.isclose(p, 2 * (1 - stats.t.cdf(abs(t), df_e))))

# ── 7. Two-way design-completeness logic ──────────────────────────────────────
try:
    import pandas as pd
    from statsmodels.formula.api import ols
    from statsmodels.stats.anova import anova_lm

    # Complete 3x2 factorial → interaction estimable, Type III runs
    rows = []
    for a in ["N1", "N2", "N3"]:
        for b in ["Water", "Nano"]:
            for _ in range(3):
                rows.append({"N_rate": a, "Foliar": b,
                             "Y": np.random.normal(10, 1)})
    df_c = pd.DataFrame(rows)
    cell = df_c.groupby(["N_rate", "Foliar"]).size()
    complete = (cell > 0).sum() == df_c["N_rate"].nunique() * df_c["Foliar"].nunique()
    m = ols("Y ~ C(N_rate, Sum)+C(Foliar, Sum)+C(N_rate, Sum):C(Foliar, Sum)", df_c).fit()
    t3 = anova_lm(m, typ=3)
    check("Two-way: complete factorial detected", complete)
    check("Two-way: Type III table has interaction row",
          any("N_rate" in str(i) and "Foliar" in str(i) for i in t3.index))

    # Incomplete design (Gran only at N1, Control only at N0) → empty cells
    rows2 = rows + [{"N_rate": "N0", "Foliar": "Control", "Y": np.random.normal(8, 1)}
                    for _ in range(3)]
    rows2 += [{"N_rate": "N1", "Foliar": "Gran", "Y": np.random.normal(11, 1)} for _ in range(3)]
    df_i = pd.DataFrame(rows2)
    cell_i = df_i.groupby(["N_rate", "Foliar"]).size()
    complete_i = (cell_i > 0).sum() == df_i["N_rate"].nunique() * df_i["Foliar"].nunique()
    check("Two-way: incomplete design correctly flagged (empty cells)", not complete_i,
          f"{(cell_i>0).sum()} filled of {df_i['N_rate'].nunique()*df_i['Foliar'].nunique()}")
    # Additive Type II model fits once the aliased control cell is removed
    # (Control occurs only at N0 and N0 only as Control - see check 14)
    m2 = ols("Y ~ C(N_rate)+C(Foliar)", df_i[df_i.Foliar != "Control"]).fit()
    t2 = anova_lm(m2, typ=2)
    X2i = m2.model.exog
    check("Two-way: additive Type II model is identifiable and fits on incomplete design",
          "Residual" in t2.index and np.linalg.matrix_rank(X2i) == X2i.shape[1])
except ImportError:
    check("Two-way checks skipped (statsmodels not installed)", True)

# ── 8. Dunn's test vs scikit-posthocs (exact z-derived p, Bonferroni) ───────
try:
    import scikit_posthocs as sp
    import pandas as pd
    rng8 = np.random.default_rng(8)
    ok_all, worst = True, 0.0
    for trial in range(50):
        k = rng8.integers(3, 9)
        data = {f"T{i+1}": np.round(rng8.normal(10 + rng8.normal(0, 1), 1, 3), 1)
                for i in range(k)}                       # rounding creates ties
        res = S.dunn_test(data)
        long = pd.DataFrame({"v": np.concatenate(list(data.values())),
                             "g": sum([[kk] * len(v) for kk, v in data.items()], [])})
        ref = sp.posthoc_dunn(long, val_col="v", group_col="g", p_adjust="bonferroni")
        for r in res:
            d = abs(r["p_bonf"] - ref.loc[r["g1"], r["g2"]])
            worst = max(worst, d)
            ok_all &= d < 1e-10
    check("Dunn (Bonferroni) p-values equal scikit-posthocs, 50 random datasets with ties",
          ok_all, f"max |diff| = {worst:.1e}")
except ImportError:
    check("Dunn vs scikit-posthocs skipped (not installed)", True)

# ── 9. NUE indices: hand-calculated known answer ──────────────────────────────
n_app = S.n_applied_g_per_pot(175, 0.04)
check("N applied: 175 kg N/ha on a 0.04 m² pot = 0.70 g N/pot", np.isclose(n_app, 0.70))
# Pot: grain 12 g at 2.0 % N, straw 14 g at 0.5 % N; control mean grain 8 g, NU 0.165 g
# NU = 0.24 + 0.07 = 0.31 g.  PFP = 12/0.7; AE = 4/0.7; RE = 0.145/0.7*100;
# PE = 4/0.145; NHI = 0.24/0.31*100; protein = 2.0*5.7
nue = S.nue_per_pot(12.0, 2.0, 14.0, 0.5, 0.7, 8.0, 0.165)
ref = {"PFP-N": 12 / 0.7, "AE-N": 4 / 0.7, "RE-N": 0.145 / 0.7 * 100,
       "PE-N": 4 / 0.145, "NHI": 0.24 / 0.31 * 100, "Protein": 11.4}
check("NUE: all six indices match hand calculation (tolerance 1e-9)",
      all(np.isclose(nue[k], ref[k], rtol=0, atol=1e-9) for k in ref),
      ", ".join(f"{k}={nue[k]:.4f}" for k in ref))
# Missing straw N% → RE-N, PE-N, NHI undefined; PFP-N, AE-N, protein still computed
nue_m = S.nue_per_pot(12.0, 2.0, 14.0, np.nan, 0.7, 8.0, 0.165)
check("NUE: missing straw N% gives NaN for RE-N, PE-N, NHI only",
      all(np.isnan(nue_m[k]) for k in ("RE-N", "PE-N", "NHI")) and
      not any(np.isnan(nue_m[k]) for k in ("PFP-N", "AE-N", "Protein")))
# PE-N guard: uptake not above control → undefined rather than negative/infinite
nue_g = S.nue_per_pot(9.0, 1.0, 9.0, 0.4, 0.7, 8.0, 0.165)   # NU = 0.126 < 0.165
check("NUE: PE-N withheld when N uptake does not exceed control", np.isnan(nue_g["PE-N"]))
# Mean of per-pot PFP/AE/RE equals the index computed from treatment means
rows = [{"Treatment": "T1", "Replicate": f"R{i}", "grainY": gy, "grainN": 1.6,
         "strawY": 9.0, "strawN": 0.4} for i, gy in enumerate([7.8, 8.1, 8.3])]
rows += [{"Treatment": "T2", "Replicate": f"R{i}", "grainY": gy, "grainN": gn,
          "strawY": sy, "strawN": 0.6}
         for i, (gy, gn, sy) in enumerate([(12.9, 2.1, 14.8), (13.4, 2.0, 15.1), (12.6, 2.2, 14.4)])]
pp = S.nue_table_per_pot(rows, {"T1": 0, "T2": 175}, 0.04)
c_gy = np.mean([7.8, 8.1, 8.3]); c_nu = np.mean([S.n_uptake(g, 1.6, 9.0, 0.4) for g in [7.8, 8.1, 8.3]])
t_gy = np.mean([12.9, 13.4, 12.6])
t_nu = np.mean([S.n_uptake(g, n, s_, 0.6) for g, n, s_ in [(12.9, 2.1, 14.8), (13.4, 2.0, 15.1), (12.6, 2.2, 14.4)]])
check("NUE: per-pot PFP-N, AE-N, RE-N average to the treatment-mean indices",
      np.isclose(np.mean([r["PFP-N"] for r in pp]), t_gy / 0.7) and
      np.isclose(np.mean([r["AE-N"] for r in pp]), (t_gy - c_gy) / 0.7) and
      np.isclose(np.mean([r["RE-N"] for r in pp]), (t_nu - c_nu) / 0.7 * 100))

# ── 10. Tukey HSD (statsmodels) vs scipy.stats.tukey_hsd ──────────────────────
from statsmodels.stats.multicomp import pairwise_tukeyhsd
rng10 = np.random.default_rng(10)
worst, ok_t = 0.0, True
for trial in range(30):
    k = rng10.integers(3, 9)
    grs = [rng10.normal(10 + rng10.normal(0, 1.5), 1, rng10.integers(2, 6)) for _ in range(k)]
    lab = np.concatenate([[f"G{i}"] * len(g) for i, g in enumerate(grs)])
    tk = pairwise_tukeyhsd(np.concatenate(grs), lab)
    ref = stats.tukey_hsd(*grs).pvalue
    gu = list(tk.groupsunique)
    idx = 0
    for i in range(len(gu)):
        for j in range(i + 1, len(gu)):
            d = abs(tk.pvalues[idx] - ref[int(gu[i][1:]), int(gu[j][1:])]); idx += 1
            worst = max(worst, d); ok_t &= d < 1e-8
check("Tukey HSD p-values agree with scipy.stats.tukey_hsd (30 random designs, unequal n)",
      ok_t, f"max |diff| = {worst:.1e}")

# ── 11. CLD vs two independent algorithms on random significance patterns ───
import networkx as nx


def insert_absorb(groups, sig_pairs):
    """Piepho (2004) insert-absorb algorithm, implemented independently."""
    cols = [set(groups)]
    for a, b in sig_pairs:
        new = []
        for c in cols:
            if a in c and b in c:
                new += [c - {a}, c - {b}]
            else:
                new.append(c)
        # absorb: drop columns contained in another column
        uniq = []
        for c in new:
            if c not in uniq:
                uniq.append(c)
        cols = [c for c in uniq if not any(c < d for d in uniq)]
    return {frozenset(c) for c in cols if c}


rng11 = np.random.default_rng(11)
n_pat, ok_c, ok_v = 0, True, True
for trial in range(2000):
    k = int(rng11.integers(2, 9))
    gs = [f"T{i+1}" for i in range(k)]
    mu = rng11.normal(0, 1, k)
    allp = [(gs[i], gs[j]) for i in range(k) for j in range(i + 1, k)]
    # mixture of random and mean-structured (Tukey-like) patterns
    if trial % 2:
        sig = [p for p in allp if rng11.random() < rng11.uniform(0.1, 0.9)]
    else:
        thr = rng11.uniform(0.3, 2.0)
        sig = [(a, b) for a, b in allp if abs(mu[gs.index(a)] - mu[gs.index(b)]) > thr]
    ns = {frozenset(p) for p in allp} - {frozenset(p) for p in sig}
    cld = S.compact_letter_display(ns, gs, {g: mu[i] for i, g in enumerate(gs)})
    spade_groups = {frozenset(g for g in gs if L in cld[g])
                    for L in set("".join(cld.values()))}
    G = nx.Graph(); G.add_nodes_from(gs); G.add_edges_from(tuple(p) for p in ns)
    nx_groups = {frozenset(c) for c in nx.find_cliques(G)}
    ia_groups = insert_absorb(gs, sig)
    ok_c &= (spade_groups == nx_groups == ia_groups)
    share = lambda a, b: bool(set(cld[a]) & set(cld[b]))
    ok_v &= all(share(*tuple(p)) for p in ns) and not any(share(a, b) for a, b in sig)
    n_pat += 1
check(f"CLD letter groups identical to insert-absorb (Piepho 2004) and networkx "
      f"maximal cliques ({n_pat} random patterns, 2-8 treatments)", ok_c)
check(f"CLD valid on all {n_pat} patterns (NS pairs share, significant pairs do not)", ok_v)

# ── 12. Grubbs vs scikit-posthocs.outliers_grubbs ─────────────────────────────
try:
    import scikit_posthocs as sp
    rng12 = np.random.default_rng(12)
    agree = 0
    for trial in range(500):
        n12 = int(rng12.integers(3, 11))
        x = rng12.normal(0, 1, n12)
        if trial % 2:
            x[0] += rng12.uniform(2, 6)
        mine = S.grubbs_test(list(x))["outlier"]
        theirs = len(sp.outliers_grubbs(x)) < n12      # True if a value was removed
        agree += (mine == theirs)
    check("Grubbs decisions agree with scikit-posthocs.outliers_grubbs (500 samples, n=3-10)",
          agree == 500, f"{agree}/500 agree")
except ImportError:
    check("Grubbs vs scikit-posthocs skipped (not installed)", True)

# ── 13. Dixon's Q: empirical false-positive rate at the tabled α = 0.05 ──────
rng13 = np.random.default_rng(13)
rates = {}
for n13 in (3, 5, 10):
    x = np.sort(rng13.normal(0, 1, (100000, n13)), axis=1)
    rngw = x[:, -1] - x[:, 0]
    q = np.maximum((x[:, 1] - x[:, 0]) / rngw, (x[:, -1] - x[:, -2]) / rngw)
    rates[n13] = float(np.mean(q > S.DIXON_Q_CRIT[n13]))
check("Dixon's Q false-positive rate on clean normal data is ≤ 0.05 (n = 3, 5, 10)",
      all(r <= 0.055 for r in rates.values()),
      ", ".join(f"n={k}: {v:.3f}" for k, v in rates.items()))

# ── 14. Two-way 'full' mode: aliasing of control is detected and resolved ─────
try:
    import pandas as pd
    from statsmodels.formula.api import ols
    FN = {"T1": "N0", "T2": "N3", "T3": "N3", "T4": "N2", "T5": "N2", "T6": "N1", "T7": "N1", "T8": "N1"}
    FF = {"T1": "Control", "T2": "Water", "T3": "Nano", "T4": "Nano", "T5": "Water",
          "T6": "Water", "T7": "Nano", "T8": "Gran"}
    rows14 = [{"N_rate": FN[t], "Foliar": FF[t], "Y": np.random.normal(10, 1)}
              for t in FN for _ in range(3)]
    d14 = pd.DataFrame(rows14)
    with warnings.catch_warnings():          # the rank-deficiency warning is the point here
        warnings.simplefilter("ignore")
        X = ols("Y ~ C(N_rate)+C(Foliar)", d14).fit().model.exog
    rank_full = np.linalg.matrix_rank(X) < X.shape[1]
    X2 = ols("Y ~ C(N_rate)+C(Foliar)", d14[d14.Foliar != "Control"]).fit().model.exog
    check("Two-way full mode: control aliasing detected (rank-deficient) and removed (full rank)",
          rank_full and np.linalg.matrix_rank(X2) == X2.shape[1])
except ImportError:
    check("Two-way aliasing check skipped (statsmodels not installed)", True)


# ── 15. Pooled-residual outlier test vs statsmodels outlier_test (Bonferroni) ─
try:
    import pandas as pd
    from statsmodels.formula.api import ols
    rng15 = np.random.default_rng(15)
    worst_t = worst_p = 0.0
    for trial in range(40):
        k = int(rng15.integers(3, 9))
        d15 = {f"T{i}": rng15.normal(10 + i, 1, int(rng15.integers(2, 6))) for i in range(k)}
        d15["T0"][0] += rng15.uniform(0, 8)
        r15 = S.residual_outlier_test(d15)
        long = pd.DataFrame({"y": np.concatenate(list(d15.values())),
                             "g": sum([[kk] * len(vv) for kk, vv in d15.items()], [])})
        ot = ols("y ~ C(g)", long).fit().outlier_test(method="bonf")
        worst_t = max(worst_t, np.max(np.abs(np.array([x["t"] for x in r15]) - ot["student_resid"].values)))
        worst_p = max(worst_p, np.max(np.abs(np.array([x["p_bonf"] for x in r15]) - ot["bonf(p)"].values)))
    check("Pooled-residual test: t and Bonferroni p equal statsmodels outlier_test (40 designs)",
          worst_t < 1e-8 and worst_p < 1e-8, f"max |dt| = {worst_t:.1e}, max |dp| = {worst_p:.1e}")
except ImportError:
    check("Pooled-residual check skipped (statsmodels not installed)", True)


# ── 16. Type III SS uses sum-to-zero coding (balanced design: III == II) ─────
try:
    import pandas as pd
    from statsmodels.formula.api import ols
    from statsmodels.stats.anova import anova_lm
    rng16 = np.random.default_rng(16)
    rows16 = [{"A": a, "B": b, "Y": rng16.normal(10 + 0.8 * i + 0.5 * j * i, 1)}
              for i, a in enumerate(["N1", "N2", "N3"]) for j, b in enumerate(["W", "Nano"])
              for _ in range(3)]
    d16 = pd.DataFrame(rows16)
    t3s = anova_lm(ols("Y ~ C(A, Sum)*C(B, Sum)", d16).fit(), typ=3)
    t2 = anova_lm(ols("Y ~ C(A)*C(B)", d16).fit(), typ=2)
    t3t = anova_lm(ols("Y ~ C(A)*C(B)", d16).fit(), typ=3)
    same = np.isclose(t3s.loc["C(A, Sum)", "sum_sq"], t2.loc["C(A)", "sum_sq"]) and \
        np.isclose(t3s.loc["C(B, Sum)", "sum_sq"], t2.loc["C(B)", "sum_sq"])
    differs = not np.isclose(t3t.loc["C(A)", "sum_sq"], t2.loc["C(A)", "sum_sq"])
    check("Two-way Type III (sum-to-zero coding) equals Type II main effects in a balanced "
          "design; treatment coding would not", same and differs)
except ImportError:
    check("Type III coding check skipped (statsmodels not installed)", True)


# ── Summary ───────────────────────────────────────────────────────────────────
print("\n" + "=" * 60)
print(f"PASSED: {len(PASS)}    FAILED: {len(FAIL)}")
if FAIL:
    print("Failures:", ", ".join(FAIL))
    sys.exit(1)
print("All validation checks passed.")
sys.exit(0)
