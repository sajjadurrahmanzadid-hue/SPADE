"""
spade_stats.py — pure statistical core for SPADE (no Streamlit dependency).

These functions are the testable, reusable versions of the algorithms used in
spade_app.py. They take plain arrays / dicts instead of reading
st.session_state, so they can be imported by the validation harness
(validate_spade.py) and, ideally, by the dashboard itself to remove duplication.

References
----------
Dixon's Q critical values : Rorabacher, D.B. (1991). Anal. Chem. 63(2), 139–146.
Grubbs' test               : Grubbs, F.E. (1969). Technometrics 11(1), 1–21.
Compact letter display     : Piepho, H.P. (2004). J. Comput. Graph. Stat. 13(2), 456–466.
Partial omega-squared      : Olejnik, S. & Algina, J. (2003). Psychol. Methods 8(4), 434–447.
"""
from itertools import combinations
import numpy as np
from scipy import stats


# ── ONE-WAY ANOVA ─────────────────────────────────────────────────────────────
def one_way_anova(groups):
    """groups: list of 1-D arrays (one per treatment). Balanced or unbalanced."""
    valid = [np.asarray(g, float) for g in groups if len(g) >= 2]
    if len(valid) < 2:
        return None
    all_v = np.concatenate(valid)
    gm = all_v.mean()
    N, k = len(all_v), len(valid)
    ss_t = sum(len(g) * (g.mean() - gm) ** 2 for g in valid)
    ss_e = sum(((g - g.mean()) ** 2).sum() for g in valid)
    df_t, df_e = k - 1, N - k
    ms_t = ss_t / df_t
    ms_e = ss_e / df_e if df_e > 0 else np.nan
    f = ms_t / ms_e if ms_e and ms_e > 0 else np.nan
    p = 1 - stats.f.cdf(f, df_t, df_e) if not np.isnan(f) else np.nan
    sizes = [len(g) for g in valid]
    n_harm = len(sizes) / sum(1.0 / s for s in sizes)
    return dict(ss_t=ss_t, ss_e=ss_e, ss_total=ss_t + ss_e,
                df_t=df_t, df_e=df_e, ms_t=ms_t, ms_e=ms_e,
                f=f, p=p, N=N, k=k, n_harm=n_harm)


def effect_sizes(an):
    if not an or an["ss_total"] == 0:
        return None
    eta2 = an["ss_t"] / an["ss_total"]
    omega2 = max(0.0, (an["ss_t"] - an["df_t"] * an["ms_e"]) /
                 (an["ss_total"] + an["ms_e"])) if an["ms_e"] > 0 else np.nan
    return {"eta2": eta2, "omega2": omega2}


def lsd_05(an, r=None):
    if not an or np.isnan(an["ms_e"]):
        return np.nan
    if r is None:
        r = an.get("n_harm", 3)
    return stats.t.ppf(0.975, an["df_e"]) * np.sqrt(2 * an["ms_e"] / r)


# ── OUTLIER TESTS ─────────────────────────────────────────────────────────────
DIXON_Q_CRIT = {3: 0.970, 4: 0.829, 5: 0.710, 6: 0.625,
                7: 0.568, 8: 0.526, 9: 0.493, 10: 0.466}


def dixon_q_test(vals):
    vals = [v for v in vals if not np.isnan(v)]
    n = len(vals)
    if n < 3:
        return []
    s = sorted(vals)
    rng = s[-1] - s[0]
    if rng == 0:
        return []
    q_crit = DIXON_Q_CRIT.get(n, 0.466)
    out = []
    q_low = (s[1] - s[0]) / rng
    q_high = (s[-1] - s[-2]) / rng
    if q_low > q_crit:
        out.append({"value": s[0], "Q": q_low, "Q_crit": q_crit, "end": "low"})
    if q_high > q_crit:
        out.append({"value": s[-1], "Q": q_high, "Q_crit": q_crit, "end": "high"})
    return out


def grubbs_test(vals, alpha=0.05):
    vals = [v for v in vals if not np.isnan(v)]
    n = len(vals)
    if n < 3:
        return None
    arr = np.asarray(vals, float)
    sd = arr.std(ddof=1)
    if sd == 0:
        return None
    G = np.max(np.abs(arr - arr.mean())) / sd
    t_crit = stats.t.ppf(1 - alpha / (2 * n), df=n - 2)
    G_crit = ((n - 1) / np.sqrt(n)) * np.sqrt(t_crit ** 2 / (n - 2 + t_crit ** 2))
    return {"G": G, "G_crit": G_crit, "outlier": bool(G > G_crit)}


# ── COMPACT LETTER DISPLAY ────────────────────────────────────────────────────
def compact_letter_display(ns_pairs, groups, means):
    """
    ns_pairs : set of frozenset({a,b}) for treatment pairs that are NOT
               significantly different.
    groups   : ordered list of treatment labels.
    means    : dict label -> mean (controls letter ordering).
    Returns dict label -> letter string. Maximal-clique enumeration (Piepho 2004).
    """
    gu = list(groups)
    ns = set()
    for a, b in ns_pairs:
        ns.add((a, b)); ns.add((b, a))

    def is_ns(a, b):
        return a == b or (a, b) in ns

    def is_clique(nodes):
        return all(is_ns(nodes[i], nodes[j])
                   for i in range(len(nodes)) for j in range(i + 1, len(nodes)))

    maximal = []
    for size in range(len(gu), 0, -1):
        for combo in combinations(gu, size):
            cs = set(combo)
            if is_clique(list(combo)) and not any(cs < set(mc) for mc in maximal):
                maximal.append(list(combo))
    maximal.sort(key=lambda c: max(means.get(g, 0) for g in c), reverse=True)
    res = {g: [] for g in gu}
    for li, clique in enumerate(maximal[:26]):
        for g in clique:
            res[g].append(chr(ord("a") + li))
    return {g: "".join(sorted(res[g])) if res[g] else "?" for g in gu}


# ── PLANNED CONTRAST (pooled error) ───────────────────────────────────────────
def contrast_t(mean_i, mean_j, n_i, n_j, mse, df_e):
    """Two-group a-priori contrast using pooled MS_error. Returns (est, se, t, p)."""
    est = mean_i - mean_j
    se = np.sqrt(mse * (1.0 / n_i + 1.0 / n_j))
    t = est / se
    p = 2 * (1 - stats.t.cdf(abs(t), df_e))
    return est, se, t, p


# ── NUE INDICES (per pot and per treatment) ───────────────────────────────────
# Formulas follow Dobermann (2005) and Baligar et al. (2001). All quantities are
# put on one per-pot basis: applied N is converted from a field rate (kg N/ha)
# to g N/pot with the pot surface area, so that RE-N is a true recovery fraction.
NUE_INDICES = ["PFP-N", "AE-N", "RE-N", "PE-N", "NHI", "Protein"]
PROTEIN_FACTOR_WHEAT = 5.7   # default; use 6.25 for maize and most crops, 5.95 for rice


def n_applied_g_per_pot(rate_kg_ha, pot_area_m2):
    """kg N/ha × m² → g N/pot  (1 kg/ha = 0.1 g/m²)."""
    return rate_kg_ha * pot_area_m2 / 10.0


def n_uptake(grain_y, grain_n_pct, straw_y, straw_n_pct):
    """Total above-ground N uptake (g/pot) from dry yields (g/pot) and N%."""
    return grain_y * grain_n_pct / 100.0 + straw_y * straw_n_pct / 100.0


def nue_per_pot(gy, gn, sy, sn, n_app, ctrl_gy, ctrl_nu,
                protein_factor=PROTEIN_FACTOR_WHEAT):
    """
    NUE indices for ONE pot, using the control-treatment MEAN as the zero-N
    reference (the usual difference method for unpaired pot experiments).

    gy, sy   : grain and straw dry yield (g/pot)
    gn, sn   : grain and straw N concentration (%)
    n_app    : N applied (g/pot); must be > 0 for PFP/AE/RE/PE
    ctrl_gy  : mean grain yield of the zero-N control (g/pot)
    ctrl_nu  : mean total N uptake of the zero-N control (g/pot)

    Returns dict index -> value (np.nan where an input is missing or the
    index is undefined). PE-N is returned only when the pot took up more N
    than the control (ΔNU > 0); otherwise the ratio is not interpretable.
    """
    nan = np.nan
    ok = lambda *xs: all(x is not None and not np.isnan(x) for x in xs)
    out = {k: nan for k in NUE_INDICES}
    nu = n_uptake(gy, gn, sy, sn) if ok(gy, gn, sy, sn) else nan
    if ok(gn):
        out["Protein"] = gn * protein_factor
    if ok(nu, gy, gn) and nu > 0:
        out["NHI"] = (gy * gn / 100.0) / nu * 100.0
    if n_app is None or not n_app > 0:
        return out
    if ok(gy):
        out["PFP-N"] = gy / n_app
    if ok(gy, ctrl_gy):
        out["AE-N"] = (gy - ctrl_gy) / n_app
    if ok(nu, ctrl_nu):
        out["RE-N"] = (nu - ctrl_nu) / n_app * 100.0
        dnu = nu - ctrl_nu
        if ok(gy, ctrl_gy) and dnu > 1e-9:
            out["PE-N"] = (gy - ctrl_gy) / dnu
    return out


def nue_table_per_pot(rows, rates_kg_ha, pot_area_m2, control_id="T1",
                      protein_factor=PROTEIN_FACTOR_WHEAT):
    """
    rows        : iterable of dicts with keys Treatment, Replicate, grainY,
                  grainN, strawY, strawN (np.nan allowed).
    rates_kg_ha : dict treatment -> N rate (kg N/ha).
    Returns a list of dicts, one per non-control pot, with the six indices.
    The control mean is taken over control pots with complete data.
    """
    rows = list(rows)
    ctrl = [r for r in rows if r["Treatment"] == control_id]
    c_gy = np.nanmean([r["grainY"] for r in ctrl]) if ctrl else np.nan
    c_nu_vals = [n_uptake(r["grainY"], r["grainN"], r["strawY"], r["strawN"])
                 for r in ctrl]
    c_nu_vals = [v for v in c_nu_vals if not np.isnan(v)]
    c_nu = float(np.mean(c_nu_vals)) if c_nu_vals else np.nan
    out = []
    for r in rows:
        if r["Treatment"] == control_id:
            continue
        n_app = n_applied_g_per_pot(rates_kg_ha[r["Treatment"]], pot_area_m2)
        idx = nue_per_pot(r["grainY"], r["grainN"], r["strawY"], r["strawN"],
                          n_app, c_gy, c_nu, protein_factor=protein_factor)
        out.append({"Treatment": r["Treatment"], "Replicate": r["Replicate"], **idx})
    return out


# ── TUKEY HSD + CLD (convenience wrapper) ─────────────────────────────────────
def tukey_cld(groups_dict, alpha=0.05):
    """
    groups_dict : label -> 1-D array of replicate values.
    Runs statsmodels' Tukey HSD (Tukey–Kramer for unequal n) and returns
    (letters, ns_pairs, means).
    """
    from statsmodels.stats.multicomp import pairwise_tukeyhsd
    labels, vals = [], []
    for k, v in groups_dict.items():
        v = [x for x in np.asarray(v, float) if not np.isnan(x)]
        labels += [k] * len(v)
        vals += v
    res = pairwise_tukeyhsd(np.asarray(vals), np.asarray(labels), alpha=alpha)
    gu = list(res.groupsunique)
    ns_pairs, idx = set(), 0
    for i in range(len(gu)):
        for j in range(i + 1, len(gu)):
            if not res.reject[idx]:
                ns_pairs.add(frozenset((gu[i], gu[j])))
            idx += 1
    means = {k: float(np.nanmean(np.asarray(v, float))) for k, v in groups_dict.items()}
    return compact_letter_display(ns_pairs, gu, means), ns_pairs, means


# ── DUNN'S TEST (Bonferroni) ──────────────────────────────────────────────────
def dunn_test(groups_dict):
    """
    Dunn (1964) pairwise z-test on mean ranks with tie correction and
    Bonferroni adjustment. groups_dict: label -> 1-D array.
    Returns list of dicts {g1, g2, z, p_raw, p_bonf}.
    """
    from scipy.stats import rankdata, norm
    labels = list(groups_dict)
    arrs = [np.asarray(groups_dict[k], float) for k in labels]
    allv = np.concatenate(arrs)
    N = len(allv)
    ranks = rankdata(allv)
    R, idx = [], 0
    for a in arrs:
        R.append(ranks[idx:idx + len(a)].mean()); idx += len(a)
    _, counts = np.unique(allv, return_counts=True)
    tie = sum(c ** 3 - c for c in counts if c > 1)
    base = N * (N + 1) / 12.0 - tie / (12.0 * (N - 1))
    m = len(labels) * (len(labels) - 1) // 2
    out = []
    for i in range(len(labels)):
        for j in range(i + 1, len(labels)):
            se = np.sqrt(base * (1.0 / len(arrs[i]) + 1.0 / len(arrs[j])))
            z = abs(R[i] - R[j]) / se
            p = float(2 * (1 - norm.cdf(z)))
            out.append({"g1": labels[i], "g2": labels[j], "z": z,
                        "p_raw": p, "p_bonf": min(1.0, p * m)})
    return out


# ── POOLED-RESIDUAL OUTLIER TEST ──────────────────────────────────────────────
def residual_outlier_test(groups_dict, alpha=0.05):
    """
    Bonferroni outlier test on externally studentized residuals from the
    one-way ANOVA model (Cook & Weisberg 1982; Weisberg 2014, ch. 9).

    Unlike Dixon's Q or Grubbs' test, which use only the n replicates of one
    treatment, this test estimates the error SD from ALL treatments (df_error
    = N - k), so it keeps useful power when n = 3 per treatment.

    groups_dict : label -> 1-D array of replicate values.
    Returns list of dicts, one per observation: label, index within group,
    value, t (studentized deleted residual), p_bonf, outlier (bool).
    """
    labs, vals = [], []
    for k_, v in groups_dict.items():
        for i, x in enumerate(np.asarray(v, float)):
            if not np.isnan(x):
                labs.append((k_, i)); vals.append(x)
    vals = np.asarray(vals)
    N = len(vals)
    by = {}
    for (k_, _), x in zip(labs, vals):
        by.setdefault(k_, []).append(x)
    k = len(by)
    df_e = N - k
    if df_e < 2:
        return []
    means = {g: np.mean(v) for g, v in by.items()}
    ns = {g: len(v) for g, v in by.items()}
    e = np.array([x - means[g] for (g, _), x in zip(labs, vals)])
    h = np.array([1.0 / ns[g] for g, _ in labs])
    sse = float(np.sum(e ** 2))
    out = []
    for j in range(N):
        if h[j] >= 1.0:            # single-replicate group: residual is zero by construction
            out.append({"label": labs[j][0], "index": labs[j][1], "value": vals[j],
                        "t": np.nan, "p_bonf": np.nan, "outlier": False})
            continue
        s2_del = (sse - e[j] ** 2 / (1 - h[j])) / (df_e - 1)
        t = e[j] / np.sqrt(s2_del * (1 - h[j])) if s2_del > 0 else np.inf
        p = 2 * (1 - stats.t.cdf(abs(t), df_e - 1))
        p_b = min(1.0, p * N)
        out.append({"label": labs[j][0], "index": labs[j][1], "value": vals[j],
                    "t": float(t), "p_bonf": float(p_b), "outlier": bool(p_b < alpha)})
    return out
