# Capstone Project: Tumor Cell Nuclei Morphology Analysis

## 1. Biological Question
Which morphological characteristics of breast mass cell nuclei (such as radius, texture, perimeter, area, and concavity) significantly differ between **malignant** and **benign** tumors in fine-needle aspirate (FNA) biopsy images?

## 2. Dataset & Methodology
- **Public Dataset:** Wisconsin Diagnostic Breast Cancer (WDBC) dataset (`n = 569` patient samples: `212` malignant, `357` benign) across `30` quantitative cell-nucleus features.
- **Statistical Testing:** Because biological morphological measurements often violate normality assumptions, a non-parametric **two-sided Mann-Whitney U test** was applied to each of the 30 features.
- **Multiple-Testing Control:** Testing 30 features simultaneously increases the risk of false positives (Type I errors). To control this, **Benjamini-Hochberg False Discovery Rate (FDR)** correction (`alpha = 0.05`) was applied to compute adjusted `q-values`.

## 3. Key Findings & Cautious Interpretation
- Out of 30 tested features, **28 features remained statistically significant after FDR correction (`q < 0.05`)**, with size- and shape-related metrics (`worst perimeter`, `worst radius`, `worst area`, and `worst concave points`) showing the strongest separation between malignant and benign samples.
- **Cautious Interpretation:** While larger and more irregular cell nuclei are strongly associated with malignancy in this cohort, statistical significance indicates **association, not direct biological causation**. These features support diagnostic triage rather than serving as standalone clinical proof.

## 4. Limitations & Confounders
- **Cohort & Demographic Bias:** The dataset originates from a single clinical institution (University of Wisconsin) from the 1990s and lacks patient metadata such as **age, ethnicity, tumor stage, genetic background (e.g., BRCA status), and hormone receptor status**, all of which act as potential confounders.
- **Feature Collinearity:** Several features (e.g., radius, perimeter, and area) are mathematically correlated, meaning significant hits do not represent 28 completely independent biological signals.
- **Technical / Imaging Variability:** Measurements depend on manual or semi-automated FNA slide preparation and imaging resolution, which may vary across laboratories.

## 5. How to Run
```bash
pip install -r requirements.txt
python capstone_analysis.py
```
