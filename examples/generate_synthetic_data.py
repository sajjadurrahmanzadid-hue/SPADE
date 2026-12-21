"""
generate_synthetic_data.py — seeded SYNTHETIC dataset for demonstrating SPADE.

!! These are simulated values, not measurements. !!
They exist so that SPADE can be demonstrated, tested and taught on a dataset
whose true effects are known in advance. Do not cite them as experimental
results.

Design (mirrors SPADE's default treatment structure)
------------------------------------------------------
Completely randomised design, 8 treatments × 3 replicates = 24 pots.
  T1  absolute control            0 kg N/ha   (N0, Control)
  T2  100% RDN + water spray    175           (N3, Water)
  T3  100% RDN + nano urea      175           (N3, Nano)
  T4   75% RDN + nano urea      131.25        (N2, Nano)
  T5   75% RDN + water spray    131.25        (N2, Water)
  T6   50% RDN + water spray     87.5         (N1, Water)
  T7   50% RDN + nano urea       87.5         (N1, Nano)
  T8   50% RDN + granular spray  87.5         (N1, Gran)

Built-in ("true") effects — what a correct analysis should recover
-------------------------------------------------------------------
  * Grain yield, straw yield, plant height, tillers, SPAD, LAI and the other
    growth variables respond to N RATE only. Foliar type has NO effect.
  * Grain N% responds to N rate AND to foliar type: nano spray adds
    +0.15 percentage points at every N rate (no interaction); granular spray
    adds +0.08 points at 50% RDN.
  * Straw N% responds to N rate only.
  * Soil variables have no treatment effect except residual mineral N and
    total N, which rise with N rate.
Every response is   value = mean(N rate, foliar) + N(0, SD²),
with the means and SDs listed in TRUTH below.

Deliberate data problems (to demonstrate SPADE's safeguards)
-------------------------------------------------------------
  1. Transcription error: the tens digit of T5-R2 plant height is mistyped
     (true value + 30 cm, e.g. 50.5 entered as 80.5). Dixon's Q should flag it.
  2. Lost pot: T2-R3 has no grain (grain yield and grain N% missing) — gives
     unequal replication, so the harmonic-mean n is used for the LSD.
  3. Unanalysed samples: straw N% is missing for all T8 pots, so RE-N, PE-N
     and NHI cannot be computed for T8; SPADE must report them as missing.

Run:  python examples/generate_synthetic_data.py
Writes examples/synthetic_data.xlsx (sheets "Raw Data" and
"Pre-Experiment Soil") and examples/synthetic_truth.csv.
"""
import os
import numpy as np
import pandas as pd

SEED = 20261220
HERE = os.path.dirname(os.path.abspath(__file__))

TREAT = {  # id: (N level, foliar)
    "T1": ("N0", "Control"), "T2": ("N3", "Water"), "T3": ("N3", "Nano"),
    "T4": ("N2", "Nano"),    "T5": ("N2", "Water"), "T6": ("N1", "Water"),
    "T7": ("N1", "Nano"),    "T8": ("N1", "Gran"),
}

# key: (mean at N0, N1, N2, N3, nano shift, gran shift, residual SD, decimals)
TRUTH = {
    # Growth & biometrics — N-rate effect only
    "plantH":      (42.0, 49.0, 51.5, 52.5, 0, 0, 1.6, 1),
    "tillerN":     (3.0, 4.0, 4.5, 4.7, 0, 0, 0.35, 0),
    "spad_t":      (36.0, 41.0, 43.0, 44.0, 0, 0, 1.3, 1),
    "spad_h":      (38.0, 44.0, 46.0, 47.0, 0, 0, 1.4, 1),
    "lai":         (2.10, 2.90, 3.20, 3.35, 0, 0, 0.15, 2),
    "stemD":       (3.10, 3.50, 3.65, 3.70, 0, 0, 0.12, 2),
    "spikeL":      (7.8, 9.0, 9.5, 9.7, 0, 0, 0.35, 2),
    "rootL":       (21.0, 23.0, 23.5, 23.8, 0, 0, 1.2, 1),
    "shootWt":     (48.0, 66.0, 72.0, 75.0, 0, 0, 3.5, 2),
    "rootWt":      (9.5, 11.5, 12.0, 12.3, 0, 0, 0.8, 2),
    "shootDW":     (17.5, 24.0, 26.5, 27.5, 0, 0, 1.3, 2),
    "rootDW":      (3.40, 4.00, 4.20, 4.30, 0, 0, 0.25, 2),
    # Harvest & quality
    "grainsSpk":   (30.0, 37.0, 39.0, 40.0, 0, 0, 1.8, 1),
    "spikletsSpk": (15.0, 17.0, 17.6, 17.9, 0, 0, 0.6, 1),
    "tgw":         (38.0, 41.0, 42.0, 42.3, 0, 0, 1.0, 2),
    "grainY":      (8.0, 11.0, 12.5, 13.0, 0, 0, 0.60, 2),
    "strawY":      (9.2, 12.6, 14.3, 14.9, 0, 0, 0.70, 2),
    "grainN":      (1.60, 1.85, 1.95, 2.05, 0.15, 0.08, 0.06, 2),
    "strawN":      (0.40, 0.50, 0.55, 0.60, 0, 0, 0.03, 2),
    "grainB":      (3.0, 3.0, 3.0, 3.0, 0, 0, 0.25, 2),
    "strawB":      (6.0, 6.0, 6.0, 6.0, 0, 0, 0.45, 2),
    "grainP":      (3400, 3400, 3400, 3400, 0, 0, 180, 1),
    "strawP":      (900, 900, 900, 900, 0, 0, 70, 1),
    "grainK":      (4200, 4200, 4200, 4200, 0, 0, 220, 1),
    "strawK":      (13500, 13500, 13500, 13500, 0, 0, 800, 1),
    "grainS":      (1500, 1500, 1500, 1500, 0, 0, 90, 1),
    "strawS":      (1100, 1100, 1100, 1100, 0, 0, 80, 1),
    "grainCa":     (450, 450, 450, 450, 0, 0, 35, 1),
    "strawCa":     (2900, 2900, 2900, 2900, 0, 0, 200, 1),
    # Post-harvest soil — null except N pools
    "soilPH":      (6.80, 6.80, 6.80, 6.80, 0, 0, 0.06, 2),
    "soilEC":      (0.210, 0.210, 0.210, 0.210, 0, 0, 0.015, 3),
    "soilOC":      (0.95, 0.95, 0.95, 0.95, 0, 0, 0.05, 2),
    "totalN":      (820, 850, 865, 880, 0, 0, 18, 1),
    "residN":      (12.0, 16.0, 19.0, 23.0, 0, 0, 1.5, 1),
    "availP":      (14.0, 14.0, 14.0, 14.0, 0, 0, 1.0, 2),
    "excK":        (0.220, 0.220, 0.220, 0.220, 0, 0, 0.015, 3),
    "availS":      (11.5, 11.5, 11.5, 11.5, 0, 0, 0.6, 2),
    "excCa":       (2.70, 2.70, 2.70, 2.70, 0, 0, 0.12, 2),
    "hwB":         (0.520, 0.520, 0.520, 0.520, 0, 0, 0.025, 3),
}
N_COL = {"N0": 0, "N1": 1, "N2": 2, "N3": 3}


def true_mean(key, tid):
    nlev, fol = TREAT[tid]
    row = TRUTH[key]
    m = row[N_COL[nlev]]
    if fol == "Nano":
        m += row[4]
    if fol == "Gran":
        m += row[5]
    return m


def mistype_tens_digit(x, shift=3):
    """Simulate a keying error in the tens digit (e.g. 5 typed as 8)."""
    return round(x + 10 * shift, 1)


def main():
    rng = np.random.default_rng(SEED)
    rows = []
    for tid in TREAT:
        for rep in ("R1", "R2", "R3"):
            row = {"Treatment": tid, "Replicate": rep}
            for key, spec in TRUTH.items():
                v = true_mean(key, tid) + rng.normal(0.0, spec[6])
                row[key] = round(float(v), spec[7])
            rows.append(row)
    df = pd.DataFrame(rows)

    log = []
    # 1. transcription error (tens digit mistyped)
    m = (df.Treatment == "T5") & (df.Replicate == "R2")
    true_v = float(df.loc[m, "plantH"].iloc[0])
    bad_v = mistype_tens_digit(true_v)
    df.loc[m, "plantH"] = bad_v
    log.append(f"T5-R2 plantH recorded as {bad_v} (true value {true_v}) - tens digit mistyped")
    # 2. lost pot: no grain
    m = (df.Treatment == "T2") & (df.Replicate == "R3")
    df.loc[m, ["grainY", "grainN"]] = np.nan
    log.append("T2-R3 grainY and grainN missing (pot lost before harvest)")
    # 3. straw N% not analysed for T8
    df.loc[df.Treatment == "T8", "strawN"] = np.nan
    log.append("T8 strawN missing for all replicates (samples not analysed)")

    pre = pd.DataFrame([{"Sample": f"C{i+1}",
                         **{k: round(TRUTH[k][0] + rng.normal(0, TRUTH[k][6] / 2), TRUTH[k][7])
                            for k in ["soilPH", "soilEC", "soilOC", "totalN", "residN",
                                      "availP", "excK", "availS", "excCa", "hwB"]}}
                        for i in range(3)])

    out_x = os.path.join(HERE, "synthetic_data.xlsx")
    with pd.ExcelWriter(out_x, engine="openpyxl") as w:
        df.to_excel(w, sheet_name="Raw Data", index=False)
        pre.to_excel(w, sheet_name="Pre-Experiment Soil", index=False)
        pd.DataFrame({"Note": ["SYNTHETIC DATA generated by examples/generate_synthetic_data.py "
                               f"(seed {SEED}). Not experimental measurements."] + log}
                     ).to_excel(w, sheet_name="README", index=False)

    truth = pd.DataFrame([{"Treatment": t, "N_level": TREAT[t][0], "Foliar": TREAT[t][1],
                           **{k: true_mean(k, t) for k in TRUTH}} for t in TREAT])
    truth.to_csv(os.path.join(HERE, "synthetic_truth.csv"), index=False)
    print("Wrote", out_x)
    for line in log:
        print(" -", line)


if __name__ == "__main__":
    main()
