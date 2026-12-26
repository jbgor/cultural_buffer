# Protecting mental health in collective crises

**Collectivism as a cultural buffer through perceived social support and resilience**

This repository contains processed survey data, Mplus models and Python scripts for the five main figures and four supplementary figures. The four cross-sectional samples contain 3,996 adult records. The comparison of stages uses independent samples surveyed during quarantine in Guangdong in 2022 and just over a year after quarantine requirements were lifted in 2024. It does not measure individual change.

---

**Data protection and reproducibility.** Each file contains processed survey scores and age in years. Direct identifiers, free text and item responses are excluded. The rows are in the shuffled order used in the analyses. Retain this order to reproduce the bootstrap intervals with the supplied seeds. Some age and gender combinations are rare within a study. Use the data for aggregate analyses. Do not attempt to identify participants, link individual records to other datasets or publish results that could identify individuals.

## 1. System requirements

### Operating system

Tested on Windows with Python 3.12.10. The Python scripts resolve paths relative to their own location. Arial was used for the figures.

### Software

- NumPy 2.4.6, pandas 3.0.3, SciPy 1.17.1, statsmodels 0.14.6 and Matplotlib 3.10.9
- Licensed Mplus 7.4 for the mediation models. Python can reproduce the figures without Mplus.

---

## 2. Installation

From the repository root, use a Python 3.12 environment and install the [tested dependencies](Code/Python/requirements.txt).

~~~bash
python -m pip install -r Code/Python/requirements.txt
~~~

Installation time depends on the network and existing packages. Install Mplus separately if you plan to run the models.

---

## 3. Demo

Run the following command from the repository root.

~~~bash
python Code/Python/run.py
~~~

Allow a few minutes on a desktop. The script prepares Mplus working files, calculates the statistics for the figures and renders all panels. It does not launch Mplus.

**Expected output**

- Output/figures contains five main figures in PDF and PNG and four supplementary path diagrams in PDF.
- Output/Mplus contains 13 mediation models with their numeric input files.
- Output contains the CSV tables used to draw the figures. For a numerical check, the third row of survey_year_path_contrast.csv gives a difference of 0.093 with a 95% bootstrap interval of [0.032, 0.156].

To run a single mediation model, open Output/Mplus/Mediation/Study1/Well.inp in Mplus or run the following commands if Mplus is on your path.

~~~bash
cd Output/Mplus/Mediation/Study1
mplus Well.inp
~~~

The standardized indirect estimates for subjective well-being should be about 0.057 via support and 0.032 via resilience.

---

## 4. Instructions for use

### 4.1 Layout

~~~text
Data/
  Study1/    Xinjiang, 2022       712 adults     scores.csv
  Study2/    Guangdong, 2022    2,604 adults     scores.csv
  Study3/    Guangdong, 2023      345 adults     scores.csv
  Study4/    Guangdong, 2024      335 adults     scores.csv
Code/
  Mplus/
    Mediation/                       Study1 through Study4
  Python/                            data preparation, estimates and plots
Output/                              generated locally and ignored by Git
~~~

### 4.2 Survey data

Each row of scores.csv represents one adult. The 2,604 participants in Study 2 contribute to both the regional and stage comparisons and count once in the total. Study 3 analyses are confined to that sample.

| Column | Measure |
| --- | --- |
| Age, Gen | Age in years and self-reported gender (1 male, 2 female) |
| IC, PSS, RS | Collectivism score, perceived social support and resilience |
| Well, LS | Subjective well-being and life satisfaction |
| SDS, ULS | Depressive symptoms and loneliness |
| Sever | Self-rated COVID-19 symptom severity in Study 3 |

Age enters the models as a continuous covariate. The Mplus preparation script standardizes age within each sample. The CSV files retain the individual values used in the manuscript.

### 4.3 Statistical models

[prepare.py](Code/Python/prepare.py) creates the working files. Run each Mplus input from its own directory under Output/Mplus. The .inp files in Code/Mplus are the source syntax.

- **Mediation.** Studies 1–3 each have four outcomes. Study 4 has subjective well-being. The variables x, p, r and y represent collectivism, perceived support, resilience and the outcome. Models adjust for age and gender. VP and VR are the two indirect estimates. Continuous variables are standardized once within each sample. Python and Mplus use different random generators for 5,000 bootstrap draws, so interval endpoints may differ.
- **Stage comparison.** SurveyYear is coded 0 for 2022 and 1 for 2024. Panel 5d subtracts the resilience estimate from the support estimate within each sample. Panel 5e subtracts the 2022 estimates from the 2024 estimates. Recruitment and age distributions also differed between samples.

### 4.4 Numerical files used in the manuscript

[assemble.py](Code/Python/assemble.py) calculates the estimates. [formal_figures.py](Code/Python/formal_figures.py), [comparison_figures.py](Code/Python/comparison_figures.py) and [supplementary_pathways.py](Code/Python/supplementary_pathways.py) generate the figures.

| Figure | Selected files generated in Output/ |
| --- | --- |
| 1 | figure1_component_paths.csv |
| 2 | mediation.csv, figure2_paths_source_data.csv |
| 3 | primary_regional.csv, figure3_regions_predictions.csv, figure3_regions_indirect_source.csv |
| 4 | figure4_predictions.csv, figure4_impact_interactions.csv, figure4_impact_distribution.csv |
| 5 | primary_survey_year.csv, figure5_stage_predictions.csv, check_survey_year.csv, survey_year_path_contrast.csv |
| S1–S4 | supplementary_pathways.csv |

The scripts reproduce the primary analyses in Figures 1–5 and the path diagrams in Supplementary Figures S1–S4. The statistical tables in the supplementary information also draw on measures and analyses beyond the scope of this repository.
