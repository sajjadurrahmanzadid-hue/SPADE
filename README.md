# 🌿 SPADE

### Statistical Platform for Agronomic Data Evaluation

> An open-source, locally running Python application for standardised nitrogen use efficiency (NUE) analysis in completely randomised pot and small-plot experiments with any grain crop — wheat, rice, maize, barley and others.

---

[![Python](https://img.shields.io/badge/Python-3.11-blue?logo=python&logoColor=white)](https://python.org)
[![Validate SPADE](https://github.com/sajjadurrahmanzadid-hue/SPADE/actions/workflows/python-app.yml/badge.svg)](https://github.com/sajjadurrahmanzadid-hue/SPADE/actions/workflows/python-app.yml)
[![Streamlit](https://img.shields.io/badge/Built%20with-Streamlit-FF4B4B?logo=streamlit&logoColor=white)](https://streamlit.io)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE.txt)
[![Platform](https://img.shields.io/badge/Platform-Windows%20%7C%20macOS%20%7C%20Linux-lightgrey)]()
[![Offline](https://img.shields.io/badge/Runs-Offline-success)]()
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20634852.svg)](https://doi.org/10.5281/zenodo.20634852)

---

## What is SPADE?

Analysing a fertilizer pot experiment usually means moving data between a spreadsheet, a statistics package, a plotting tool and a word processor. SPADE puts the whole path in one application: structured data entry, five NUE indices, one- and two-way ANOVA with a correct compact letter display (CLD), outlier screening, publication figures, and a Word report. It runs in the browser on your own computer, needs no internet connection after installation, and costs nothing.

SPADE targets completely randomised designs (CRD) with **8 treatments**, typically 3 replicates, where treatments combine N rates with an application method. It is crop-neutral: the crop name and the N-to-protein factor (5.7 wheat, 5.95 rice, 6.25 maize and most crops) are set in the sidebar, and parameter labels such as "Spike/Ear length" can be renamed in the experiment profile.

---

## Key Features

### Statistical analysis
- **One-way ANOVA** with Tukey HSD (Tukey–Kramer for unequal n) and a compact letter display from maximal-clique enumeration (Piepho 2004)
- **Planned contrasts** on the pooled error with Holm adjustment
- **Two-way factorial ANOVA** (N rate × application method): Type III SS with sum-to-zero coding for the complete factorial; additive Type II model, with aliased cells removed, for the full incomplete design
- **Effect sizes** (η², ω², partial η², partial ω²) with every ANOVA
- **Kruskal-Wallis + Dunn's test** (Bonferroni) as a non-parametric fallback
- **Residual Q-Q plot** with Shapiro-Wilk on pooled residuals (reference only)

### Nitrogen use efficiency
- **PFP-N, AE-N, RE-N, PE-N, NHI** and grain protein (N% × a crop-specific factor), on one per-pot basis (applied N converted from kg N/ha to g N/pot)
- **Per-pot indices** feed one-way ANOVA and Tukey HSD, so NUE differences can be tested, not just tabulated
- Indices that cannot be computed from the data entered are reported as missing, never silently estimated
- **Nitrogen balance** and **multi-nutrient uptake** (N, P, K, S, Ca, B)

### Outlier screening
- **Dixon's Q** (Rorabacher 1991 critical values) and **Grubbs' test**, with plain-language explanations
- **Pooled-residual test** — Bonferroni test on externally studentized ANOVA residuals. At n = 3 it detects a 5-SD error in 64% of simulated experiments, against 9% for Dixon's Q, at the same 5% false-positive rate (`analysis/outlier_power_simulation.py`)
- Full scan across all 39 parameters, and a data-quality flag audit trail

### Data management
- **39 parameters** in three groups: Growth & Biometrics (12), Harvest & Quality (17), Soil (10)
- **Editable treatment descriptions and N rates**, and an **editable basal fertilizer table**
- Persistent Excel storage (`spade_data.xlsx`) with named sheets
- Optional **experiment profile** (`spade_config.json`) for treatment structure, factor levels, contrasts and report details

### Visualisation & export
- Bar charts with CLD letters and SD/SE error bars, strip plots, scatter/correlation, radar and interaction plots — Okabe-Ito colourblind-safe palette
- PNG/JPG export at 2× resolution, CSV export, and a **Word (.docx) report** with ANOVA tables, means, NUE indices and auto-generated significance sentences

---

## Installation

Requires Python 3.11. No internet connection is needed after installation.

```bash
git clone https://github.com/sajjadurrahmanzadid-hue/SPADE.git
cd SPADE
pip install -r requirements.txt
streamlit run spade_app.py
```

**With conda (recommended for exact reproducibility):**
```bash
conda env create -f environment.yml
conda activate spade
streamlit run spade_app.py
```

**With Docker:**
```bash
docker build -t spade:1.1 .
docker run --rm -p 8501:8501 spade:1.1
```

SPADE opens at `http://localhost:8501`.

> All versions are pinned. In particular `pyarrow==15.0.2` must accompany `numpy==1.26.4`: newer pyarrow releases require NumPy 2 and stop the data editor from loading.

### Run the validation suite

```bash
python validate_spade.py
```

33 checks compare SPADE's routines with independent implementations (SciPy, statsmodels, scikit-posthocs, networkx), hand-calculated known answers, and published critical values. Exit code 0 means all checks passed.

---

## Quick Start

### With the synthetic example dataset
```bash
python examples/generate_synthetic_data.py      # writes examples/synthetic_data.xlsx
cp examples/synthetic_data.xlsx spade_data.xlsx
cp examples/synthetic_config.json spade_config.json
streamlit run spade_app.py
```

The synthetic dataset is **simulated, not measured**. Its true effects are documented in `examples/generate_synthetic_data.py` and `examples/synthetic_truth.csv`. It includes one planted keying error, one lost pot and one set of unanalysed samples, so that SPADE's safeguards can be seen at work. `python examples/run_illustrative_example.py` reproduces every number in the SPADE paper's illustrative example.

### With your own data
1. Run SPADE and open the **📋 Data Entry** tab
2. Set treatment descriptions and N rates, and the basal fertilizers
3. Enter replicate values in the tables (leave missing values blank)
4. Click **💾 Save** — data are stored in `spade_data.xlsx` next to `spade_app.py`
5. Use the analysis tabs

---

## Data Format

`spade_data.xlsx` contains:

| Sheet | Contents |
|-------|----------|
| Raw Data | One row per pot (8 treatments × replicates) and 39 parameter columns |
| Pre-Experiment Soil | Baseline soil samples |
| Treatments | Treatment ID, description and N applied (kg N/ha) |
| Basal Fertilizers | Fertilizer name and rate (kg/ha) |
| Settings | Crop, N-to-protein factor, pot area |

Files saved by SPADE 1.0 under the old name `wheat_data.xlsx` are still read; the next Save writes `spade_data.xlsx`.

The sidebar **Download Excel** button adds computed sheets (NUE indices, biological yield, N balance, data flags). A flat one-sheet file with matching column names also loads.

---

## Repository Structure

| Path | Description |
|------|-------------|
| `spade_app.py` | Streamlit application — run this (`wheat_dashboard.py` still works as a launcher for older instructions) |
| `spade_stats.py` | Statistical core with no Streamlit dependency — importable and testable |
| `validate_spade.py` | Validation harness (33 checks) |
| `examples/` | Synthetic data generator, example profile, and the script that reproduces the paper's example |
| `analysis/outlier_power_simulation.py` | Monte Carlo power study of the outlier tests |
| `requirements.txt`, `environment.yml`, `Dockerfile` | Pinned environments |
| `.github/workflows/python-app.yml` | Continuous integration: validation suite, illustrative example and app start-up test on every push |
| `CITATION.cff`, `LICENSE.txt` | Citation metadata and MIT licence |
| `USER_GUIDE.md` | Tab-by-tab guide |
| `CONTRIBUTING.md` | Contribution guidelines |

## Tabs Overview

| Tab | Contents |
|-----|----------|
| 📋 Data Entry | Parameter tables, treatments and N rates, basal fertilizers, baseline soil, data flags |
| 📊 One-Way ANOVA & Tukey | F-test, effect sizes, Tukey HSD, CLD, planned contrasts, Q-Q plot, Kruskal-Wallis, Dunn's test |
| 📊 Two-Way ANOVA | N rate × application method, interaction plot, cell means |
| ⚗️ NUE & R:S Ratio | Five NUE indices and grain protein, per-pot NUE ANOVA, root:shoot ratio |
| 🌱 Nutrient Dynamics | Nutrient uptake, biological yield, N balance, pre/post soil |
| 🔍 Outlier Tests | Dixon's Q, Grubbs, pooled-residual test, full scan, flags |
| 📈 Figures | Bar, strip, scatter, radar charts — exportable |
| 📄 Report Draft | Word report, significance sentences, plain-text report |

---

## Statistical Methods

| Method | Implementation | Reference |
|--------|---------------|-----------|
| Tukey HSD CLD | Maximal-clique enumeration | Piepho (2004) |
| LSD (reference only) | Harmonic-mean replication | Piepho (2018) |
| Two-way ANOVA | statsmodels OLS; Type III (sum-to-zero) or Type II | Langsrud (2003) |
| Effect sizes | η², ω², partial η², partial ω² | Olejnik & Algina (2003) |
| Outliers | Dixon's Q, Grubbs, studentized-residual Bonferroni test | Dixon (1953); Rorabacher (1991); Grubbs (1969); Cook & Weisberg (1982) |
| Non-parametric | Kruskal-Wallis + Dunn (Bonferroni) | Dunn (1964) |
| NUE indices | Difference method, per-pot basis | Dobermann (2005); Baligar et al. (2001) |

---

## Citation

If you use SPADE in your research, please cite:

```
Rahman, S. (2026). SPADE: Statistical Platform for Agronomic Data Evaluation (v1.1.0) [Computer software].
Zenodo. https://doi.org/10.5281/zenodo.25467910
```

To cite all versions, use the concept DOI [10.5281/zenodo.20634852](https://doi.org/10.5281/zenodo.20634852). Each GitHub release is archived on Zenodo with its own DOI.

---

## Contributing

Contributions are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md). Planned improvements include RCBD and split-plot support with mixed-effects models, any number of treatments, dose-response fitting, and cloud deployment.

## License

MIT License — see [LICENSE.txt](LICENSE.txt).

## Contact

**Sajjadur Rahman**<br>
Department of Soil, Water and Environment, University of Dhaka, Bangladesh<br>
Dhaka University Nanotechnology Centre, University of Dhaka, Bangladesh<br>
✉️ sajjadur-2019517276@swe.du.ac.bd<br>
🌐 [sajjadur-rahman.com](https://sajjadur-rahman.com)
