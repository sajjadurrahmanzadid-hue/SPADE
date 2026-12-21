"""
run_illustrative_example.py — reproduces every number in the SPADE paper's
illustrative example from the SYNTHETIC dataset, using only spade_stats.py
(the same statistical core the dashboard calls) plus statsmodels.

Run:  python examples/generate_synthetic_data.py
      python examples/run_illustrative_example.py
Writes examples/output/*.csv and prints a summary.
"""
import os
import sys
import warnings
import numpy as np
import pandas as pd
from statsmodels.formula.api import ols
from statsmodels.stats.anova import anova_lm

warnings.simplefilter("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import spade_stats as S  # noqa: E402

OUT = os.path.join(HERE, "output")
os.makedirs(OUT, exist_ok=True)
POT_AREA = 0.04  # m², SPADE default
RATES = {"T1": 0, "T2": 175, "T3": 175, "T4": 131.25, "T5": 131.25,
         "T6": 87.5, "T7": 87.5, "T8": 87.5}
FN = {"T1": "N0", "T2": "N3", "T3": "N3", "T4": "N2", "T5": "N2",
      "T6": "N1", "T7": "N1", "T8": "N1"}
FF = {"T1": "Control", "T2": "Water", "T3": "Nano", "T4": "Nano", "T5": "Water",
      "T6": "Water", "T7": "Nano", "T8": "Gran"}
T_IDS = list(RATES)

df = pd.read_excel(os.path.join(HERE, "synthetic_data.xlsx"), sheet_name="Raw Data")


def groups_of(frame, col, tids=T_IDS):
    return {t: frame.loc[frame.Treatment == t, col].dropna().astype(float).values for t in tids}


def oneway_summary(frame, col, label, tids=T_IDS):
    g = {t: v for t, v in groups_of(frame, col, tids).items() if len(v) >= 2}
    an = S.one_way_anova(list(g.values()))
    es = S.effect_sizes(an)
    letters, _, means = S.tukey_cld(g)
    gm = np.concatenate(list(g.values())).mean()
    return {"Variable": label, "F": an["f"], "df": f"{an['df_t']}, {an['df_e']}",
            "p": an["p"], "CV_pct": np.sqrt(an["ms_e"]) / gm * 100,
            "LSD_05": S.lsd_05(an), "n_harm": an["n_harm"],
            "eta2": es["eta2"], "omega2": es["omega2"],
            **{f"{t}": f"{means[t]:.2f} {letters[t]}" for t in g}}


# ── 1. Outlier screening: plant height ─────────────────────────────────────────
ph = groups_of(df, "plantH")
outl = []
for t, v in ph.items():
    dq = S.dixon_q_test(list(v))
    gb = S.grubbs_test(list(v))
    s_ = sorted(v)
    q_hi = (s_[-1] - s_[-2]) / (s_[-1] - s_[0])
    q_lo = (s_[1] - s_[0]) / (s_[-1] - s_[0])
    outl.append({"Treatment": t, "values": ", ".join(f"{x:.1f}" for x in v),
                 "Dixon_Q_max": max(q_hi, q_lo), "Dixon_flag": bool(dq),
                 "Grubbs_G": gb["G"], "Grubbs_crit": gb["G_crit"], "Grubbs_flag": gb["outlier"]})
outl = pd.DataFrame(outl)
pooled = pd.DataFrame(S.residual_outlier_test(ph))
pooled_top = pooled.reindex(pooled.t.abs().sort_values(ascending=False).index).head(3)
outl.to_csv(os.path.join(OUT, "outlier_plant_height.csv"), index=False)
pooled_top.to_csv(os.path.join(OUT, "pooled_residual_plant_height_top3.csv"), index=False)

# corrected copy: the flagged value is checked against "field records" and fixed
df_fix = df.copy()
m = (df_fix.Treatment == "T5") & (df_fix.Replicate == "R2")
df_fix.loc[m, "plantH"] = df_fix.loc[m, "plantH"] - 30.0

# ── 2. One-way ANOVA + Tukey CLD ──────────────────────────────────────────────
rows = [oneway_summary(df, "plantH", "Plant height (cm), as entered"),
        oneway_summary(df_fix, "plantH", "Plant height (cm), corrected"),
        oneway_summary(df, "grainY", "Grain yield (g/pot)"),
        oneway_summary(df, "grainN", "Grain N (%)"),
        oneway_summary(df, "strawN", "Straw N (%)"),
        oneway_summary(df, "soilPH", "Soil pH (null variable)")]
anova_tab = pd.DataFrame(rows)
anova_tab.to_csv(os.path.join(OUT, "oneway_anova_summary.csv"), index=False)

# ── 3. NUE indices per pot → ANOVA + Tukey on fertilised treatments ──────────
pp = pd.DataFrame(S.nue_table_per_pot(df.to_dict("records"), RATES, POT_AREA))
pp.to_csv(os.path.join(OUT, "nue_per_pot.csv"), index=False)
nue_rows = []
for idx in S.NUE_INDICES:
    g = {t: pp.loc[pp.Treatment == t, idx].dropna().values for t in T_IDS if t != "T1"}
    ok = {t: v for t, v in g.items() if len(v) >= 2}
    an = S.one_way_anova(list(ok.values()))
    letters, _, means = S.tukey_cld(ok)
    sds = {t: np.std(v, ddof=1) for t, v in ok.items()}
    row = {"Index": idx, "F": an["f"], "p": an["p"], "df": f"{an['df_t']}, {an['df_e']}"}
    for t in T_IDS[1:]:
        row[t] = (f"{means[t]:.2f} ± {sds[t]:.2f} {letters[t]}" if t in ok else "n.c.")
    nue_rows.append(row)
nue_tab = pd.DataFrame(nue_rows)
nue_tab.to_csv(os.path.join(OUT, "nue_anova_summary.csv"), index=False)

# ── 4. Planned contrasts (pooled error, Holm) on grain N% ─────────────────────
gN = groups_of(df, "grainN")
an_gN = S.one_way_anova(list(gN.values()))
specs = [("T7", "T8", "Nano vs Granular @ 50% RDN"), ("T7", "T6", "Nano vs Water @ 50% RDN"),
         ("T4", "T5", "Nano vs Water @ 75% RDN"), ("T3", "T2", "Nano vs Water @ 100% RDN")]
con = []
for a, b, lab in specs:
    est, se, t, p = S.contrast_t(gN[a].mean(), gN[b].mean(), len(gN[a]), len(gN[b]),
                                 an_gN["ms_e"], an_gN["df_e"])
    con.append({"Contrast": lab, "Estimate": est, "SE": se, "t": t, "p_raw": p})
order = np.argsort([c["p_raw"] for c in con])
prev = 0
for rank, i in enumerate(order):
    adj = max(prev, min(1.0, (len(con) - rank) * con[i]["p_raw"]))
    con[i]["p_holm"] = adj
    prev = adj
con = pd.DataFrame(con)
con.to_csv(os.path.join(OUT, "contrasts_grainN.csv"), index=False)

# ── 5. Two-way ANOVA, balanced 3×2 subset (T2–T7), Type III ───────────────────
tw_rows = []
for col, lab in [("grainY", "Grain yield"), ("grainN", "Grain N (%)"), ("strawN", "Straw N (%)")]:
    d = df[df.Treatment.isin(["T2", "T3", "T4", "T5", "T6", "T7"])][["Treatment", col]].dropna().copy()
    d["N_rate"] = d.Treatment.map(FN)
    d["Foliar"] = d.Treatment.map(FF)
    d = d.rename(columns={col: "Y"})
    mod = ols("Y ~ C(N_rate, Sum) * C(Foliar, Sum)", data=d).fit()
    t3 = anova_lm(mod, typ=3)
    ss_e = t3.loc["Residual", "sum_sq"]
    for src, name in [("C(N_rate, Sum)", "N rate"), ("C(Foliar, Sum)", "Foliar"),
                      ("C(N_rate, Sum):C(Foliar, Sum)", "N rate × Foliar")]:
        r = t3.loc[src]
        tw_rows.append({"Variable": lab, "Source": name, "df": int(r.df), "F": r.F,
                        "p": r["PR(>F)"], "partial_eta2": r.sum_sq / (r.sum_sq + ss_e),
                        "df_error": int(t3.loc["Residual", "df"])})
tw = pd.DataFrame(tw_rows)
tw.to_csv(os.path.join(OUT, "twoway_balanced_typeIII.csv"), index=False)

# ── print ─────────────────────────────────────────────────────────────────────
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30)
print("OUTLIER SCREEN — plant height\n", outl.round(4).to_string(index=False))
print("\nPooled residual, top 3\n", pooled_top.round(4).to_string(index=False))
print("\nONE-WAY ANOVA\n", anova_tab.round(4).to_string(index=False))
print("\nNUE (per pot, fertilised treatments)\n", nue_tab.round(4).to_string(index=False))
print("\nCONTRASTS grain N%\n", con.round(4).to_string(index=False))
print("\nTWO-WAY (T2–T7, Type III, sum-to-zero contrasts)\n", tw.round(4).to_string(index=False))
