import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests
from sklearn.datasets import load_breast_cancer

# PARAMETERS
OUTPUT_DIR = "results"
FDR_ALPHA = 0.05

def run_capstone_analysis():
    os.makedirs(OUTPUT_DIR, exist_ok=True)

    # 1. Load real public biological dataset (Wisconsin Breast Cancer Diagnostic Dataset)
    data = load_breast_cancer(as_frame=True)
    df = data.frame
    malignant = df[df["target"] == 0]
    benign = df[df["target"] == 1]

    features = data.feature_names
    results = []

    # 2. Apply Mann-Whitney U test across all 30 morphological features
    for feat in features:
        stat, p_val = mannwhitneyu(malignant[feat], benign[feat], alternative="two-sided")
        results.append({
            "feature": feat,
            "malignant_median": round(malignant[feat].median(), 4),
            "benign_median": round(benign[feat].median(), 4),
            "raw_p_value": p_val
        })

    results_df = pd.DataFrame(results)

    # 3. Multiple-testing control using Benjamini-Hochberg FDR correction
    rejected, q_vals, _, _ = multipletests(results_df["raw_p_value"], alpha=FDR_ALPHA, method="fdr_bh")
    results_df["fdr_q_value"] = q_vals
    results_df["significant_fdr_05"] = rejected
    results_df = results_df.sort_values("fdr_q_value")

    # Save statistical results table
    csv_path = os.path.join(OUTPUT_DIR, "statistical_results.csv")
    results_df.to_csv(csv_path, index=False)
    print(f"Saved statistical summary to {csv_path}")

    # 4. Plot top 5 most significant features
    top5 = results_df.head(5)
    plt.figure(figsize=(8, 4))
    neg_log_q = -np.log10(np.clip(top5["fdr_q_value"], 1e-300, 1.0))
    plt.barh(top5["feature"][::-1], neg_log_q[::-1], color="teal")
    plt.xlabel("-log10(FDR q-value)")
    plt.title("Top 5 Cell Nuclei Features Differing Between Malignant & Benign Tumors")
    plt.tight_layout()
    chart_path = os.path.join(OUTPUT_DIR, "top_features_fdr.png")
    plt.savefig(chart_path)
    print(f"Saved chart to {chart_path}")

if __name__ == "__main__":
    run_capstone_analysis()
