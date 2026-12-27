
import gzip
import csv
import io
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.stats import ttest_rel, wilcoxon, shapiro
from statsmodels.stats.multitest import multipletests


# ==========================================
# 1. SETTINGS
# ==========================================

MATRIX_FILE = Path("GSE63459_series_matrix.txt.gz")
ANNOTATION_FILE = Path("GPL6883-11606.txt")

OUTPUT_DIR = Path("output")
OUTPUT_DIR.mkdir(exist_ok=True)

FDR_THRESHOLD = 0.05


# ==========================================
# 2. READ GEO EXPRESSION MATRIX
# ==========================================

def read_geo_matrix():
    print("Reading GEO expression matrix...")

    with gzip.open(MATRIX_FILE, "rt", encoding="utf-8") as file:
        lines = file.readlines()

    start = next(
        i for i, line in enumerate(lines)
        if line.startswith("!series_matrix_table_begin")
    )

    end = next(
        i for i, line in enumerate(lines)
        if line.startswith("!series_matrix_table_end")
    )

    table_text = "".join(lines[start + 1:end])

    expression = pd.read_csv(
        io.StringIO(table_text),
        sep="\t",
        index_col=0
    )

    expression = expression.apply(pd.to_numeric, errors="coerce")

    print("Expression matrix shape:", expression.shape)

    return expression, lines


# ==========================================
# 3. READ SAMPLE METADATA
# ==========================================

def read_sample_metadata(lines):
    print("\nReading sample metadata...")

    metadata = {}

    for line in lines:

        if line.startswith("!Sample_geo_accession"):
            metadata["gsm"] = next(
                csv.reader([line], delimiter="\t")
            )[1:]

        elif line.startswith("!Sample_title"):
            metadata["title"] = next(
                csv.reader([line], delimiter="\t")
            )[1:]

        elif line.startswith("!Sample_characteristics_ch1"):
            values = next(
                csv.reader([line], delimiter="\t")
            )[1:]

            if any(
                "patient_id1:" in value.lower()
                for value in values
            ):
                metadata["patient_id1"] = values

    required = ["gsm", "title", "patient_id1"]

    for key in required:
        if key not in metadata:
            raise ValueError(f"Missing metadata: {key}")

    samples = pd.DataFrame(metadata)

    samples["patient_id"] = (
        samples["patient_id1"]
        .str.extract(
            r"patient_id1:\s*(\d+)[NT]?",
            expand=False
        )
    )

    samples["group"] = np.select(
        [
            samples["title"].str.contains(
                "adenocarcinoma",
                case=False,
                na=False
            ),
            samples["title"].str.contains(
                "nontumor",
                case=False,
                na=False
            )
        ],
        ["tumor", "normal"],
        default="unknown"
    )

    print("Sample groups:")
    print(samples["group"].value_counts())

    print("Unique patient IDs:", samples["patient_id"].nunique())

    return samples


# ==========================================
# 4. IDENTIFY MATCHED PATIENT PAIRS
# ==========================================

def identify_pairs(samples, expression):
    print("\nIdentifying matched patient pairs...")

    usable = samples[
        samples["group"].isin(["tumor", "normal"])
    ].copy()

    pairs = []

    for patient_id, group in usable.groupby("patient_id"):

        tumor = group[group["group"] == "tumor"]
        normal = group[group["group"] == "normal"]

        if len(tumor) == 1 and len(normal) == 1:

            tumor_gsm = tumor.iloc[0]["gsm"]
            normal_gsm = normal.iloc[0]["gsm"]

            if (
                tumor_gsm in expression.columns
                and normal_gsm in expression.columns
            ):
                pairs.append({
                    "patient_id": patient_id,
                    "tumor_gsm": tumor_gsm,
                    "normal_gsm": normal_gsm
                })

    pair_table = pd.DataFrame(pairs)

    if len(pair_table) < 2:
        raise ValueError("Not enough matched patient pairs found.")

    pair_table.to_csv(
        OUTPUT_DIR / "matched_patient_pairs.csv",
        index=False
    )

    print("Matched patient pairs:", len(pair_table))

    return pair_table


# ==========================================
# 5. READ PLATFORM ANNOTATION
# ==========================================

def read_annotation():
    print("\nReading platform annotation...")

    annotation = pd.read_csv(
        ANNOTATION_FILE,
        sep="\t",
        comment="#",
        low_memory=False
    )

    annotation = annotation[
        ["ID", "Symbol", "Definition"]
    ].copy()

    annotation = annotation.rename(
        columns={
            "ID": "probe_id",
            "Symbol": "gene_symbol",
            "Definition": "gene_description"
        }
    )

    annotation["probe_id"] = (
        annotation["probe_id"].astype(str)
    )

    return annotation


# ==========================================
# 6. STATISTICAL ANALYSIS
# ==========================================

def perform_analysis(expression, pair_table, annotation):

    print("\nPerforming paired statistical tests...")

    tumor_columns = pair_table["tumor_gsm"].tolist()
    normal_columns = pair_table["normal_gsm"].tolist()

    tumor_values = expression[
        tumor_columns
    ].to_numpy(dtype=float)

    normal_values = expression[
        normal_columns
    ].to_numpy(dtype=float)

    n_probes = expression.shape[0]

    rows = []

    for i in range(n_probes):

        tumor = tumor_values[i]
        normal = normal_values[i]

        valid = np.isfinite(tumor) & np.isfinite(normal)

        tumor = tumor[valid]
        normal = normal[valid]

        n = len(tumor)

        if n < 3:
            rows.append({
                "probe_id": str(expression.index[i]),
                "n_pairs": n,
                "mean_tumor": np.nan,
                "mean_normal": np.nan,
                "mean_difference_tumor_minus_normal": np.nan,
                "t_statistic": np.nan,
                "p_value": np.nan,
                "wilcoxon_statistic": np.nan,
                "wilcoxon_p_value": np.nan,
                "shapiro_p_value": np.nan
            })
            continue

        differences = tumor - normal

        mean_tumor = np.mean(tumor)
        mean_normal = np.mean(normal)
        mean_difference = np.mean(differences)

        t_result = ttest_rel(tumor, normal)

        # Wilcoxon signed-rank test
        # Handle all-zero paired differences separately.
        if np.allclose(differences, 0):
            w_statistic = 0.0
            w_pvalue = 1.0
        else:
            try:
                w_result = wilcoxon(
                    differences,
                    alternative="two-sided",
                    method="auto"
                )
                w_statistic = w_result.statistic
                w_pvalue = w_result.pvalue
            except ValueError:
                w_statistic = np.nan
                w_pvalue = np.nan

        # Shapiro-Wilk test on paired differences.
        # This is a diagnostic, not a significance filter.
        try:
            shapiro_p = shapiro(differences).pvalue
        except ValueError:
            shapiro_p = np.nan

        rows.append({
            "probe_id": str(expression.index[i]),
            "n_pairs": n,
            "mean_tumor": mean_tumor,
            "mean_normal": mean_normal,
            "mean_difference_tumor_minus_normal": mean_difference,
            "t_statistic": t_result.statistic,
            "p_value": t_result.pvalue,
            "wilcoxon_statistic": w_statistic,
            "wilcoxon_p_value": w_pvalue,
            "shapiro_p_value": shapiro_p
        })

    results = pd.DataFrame(rows)

    # Multiple-testing correction for paired t-tests.
    results["adjusted_p_value"] = np.nan

    valid_t = results["p_value"].notna()

    if valid_t.any():
        results.loc[
            valid_t, "adjusted_p_value"
        ] = multipletests(
            results.loc[valid_t, "p_value"],
            method="fdr_bh"
        )[1]

    # Separate multiple-testing correction for Wilcoxon tests.
    results["wilcoxon_adjusted_p_value"] = np.nan

    valid_w = results["wilcoxon_p_value"].notna()

    if valid_w.any():
        results.loc[
            valid_w, "wilcoxon_adjusted_p_value"
        ] = multipletests(
            results.loc[valid_w, "wilcoxon_p_value"],
            method="fdr_bh"
        )[1]

    results["significant_FDR_0.05"] = (
        results["adjusted_p_value"] < FDR_THRESHOLD
    )

    results["wilcoxon_significant_FDR_0.05"] = (
        results["wilcoxon_adjusted_p_value"] < FDR_THRESHOLD
    )

    results["both_tests_significant"] = (
        results["significant_FDR_0.05"]
        & results["wilcoxon_significant_FDR_0.05"]
    )

    # Add gene annotation.
    results = results.merge(
        annotation,
        on="probe_id",
        how="left"
    )

    results = results.sort_values(
        ["adjusted_p_value", "p_value"],
        na_position="last"
    )

    results.to_csv(
        OUTPUT_DIR / "differential_expression_results.csv",
        index=False
    )

    significant = results[
        results["significant_FDR_0.05"]
    ].copy()

    significant.to_csv(
        OUTPUT_DIR / "significant_probes_FDR_0.05.csv",
        index=False
    )

    wilcoxon_significant = results[
        results["wilcoxon_significant_FDR_0.05"]
    ].copy()

    wilcoxon_significant.to_csv(
        OUTPUT_DIR / "wilcoxon_significant_probes_FDR_0.05.csv",
        index=False
    )

    comparison = results[
        results["both_tests_significant"]
    ].copy()

    comparison.to_csv(
        OUTPUT_DIR / "results_significant_in_both_tests.csv",
        index=False
    )

    print("\nSTATISTICAL RESULTS")
    print("Total probes tested:", len(results))

    print(
        "Paired t-test significant probes:",
        len(significant)
    )

    print(
        "Wilcoxon significant probes:",
        len(wilcoxon_significant)
    )

    print(
        "Significant in both tests:",
        len(comparison)
    )

    return results, significant, wilcoxon_significant, comparison


# ==========================================
# 7. CREATE VOLCANO PLOT
# ==========================================

def create_volcano_plot(results):

    print("\nCreating volcano plot...")

    plot_data = results.dropna(
        subset=[
            "mean_difference_tumor_minus_normal",
            "adjusted_p_value"
        ]
    ).copy()

    plot_data["minus_log10_FDR"] = -np.log10(
        plot_data["adjusted_p_value"].clip(lower=1e-300)
    )

    significant = plot_data["significant_FDR_0.05"]

    plt.figure(figsize=(10, 7))

    plt.scatter(
        plot_data.loc[
            ~significant,
            "mean_difference_tumor_minus_normal"
        ],
        plot_data.loc[
            ~significant,
            "minus_log10_FDR"
        ],
        alpha=0.4,
        s=12,
        label="Not significant"
    )

    plt.scatter(
        plot_data.loc[
            significant,
            "mean_difference_tumor_minus_normal"
        ],
        plot_data.loc[
            significant,
            "minus_log10_FDR"
        ],
        alpha=0.7,
        s=15,
        label="FDR < 0.05"
    )

    plt.axhline(
        -np.log10(FDR_THRESHOLD),
        linestyle="--",
        label="FDR threshold"
    )

    plt.axvline(0, linestyle=":")

    plt.xlabel("Mean expression difference (tumor - normal)")
    plt.ylabel("-log10(adjusted p-value)")
    plt.title("GSE63459 Differential Expression Volcano Plot")

    plt.legend()
    plt.tight_layout()

    plt.savefig(
        OUTPUT_DIR / "volcano_plot.png",
        dpi=300
    )

    plt.close()


# ==========================================
# 8. GENERATE FINAL REPORT
# ==========================================

def generate_report(
    results,
    significant,
    wilcoxon_significant,
    comparison,
    pair_table
):

    print("\nGenerating final report...")

    report_path = OUTPUT_DIR / "final_report.txt"

    higher = (
        significant[
            significant["mean_difference_tumor_minus_normal"] > 0
        ]
    )

    lower = (
        significant[
            significant["mean_difference_tumor_minus_normal"] < 0
        ]
    )

    with open(
        report_path,
        "w",
        encoding="utf-8"
    ) as report:

        report.write(
            "PUBLIC DATASET BIOINFORMATICS CAPSTONE\n"
        )

        report.write("=" * 60 + "\n\n")

        report.write("Dataset: GSE63459\n")
        report.write("Organism: Homo sapiens\n")
        report.write("Platform: GPL6883\n\n")

        report.write("BIOLOGICAL QUESTION\n")

        report.write(
            "Which genes show different expression levels "
            "between Stage I lung adenocarcinoma tissue and "
            "adjacent non-tumor lung tissue?\n\n"
        )

        report.write("DATA AND METHODS\n")

        report.write(
            "Expression values were obtained from the GEO "
            "series matrix. GEO sample metadata identifies "
            "Genome Studio v2010.3 as the processing software. "
            "The expression values are described as "
            "RSN-normalized. No additional normalization or "
            "log transformation was applied.\n\n"
        )

        report.write(
            "Thirty-one matched patient pairs were analyzed. "
            "Paired t-tests were used as the primary analysis. "
            "The Wilcoxon signed-rank test was used as a "
            "sensitivity analysis. Benjamini-Hochberg FDR "
            "correction was applied separately to each test.\n\n"
        )

        report.write("RESULT SUMMARY\n")

        report.write(
            f"Matched patient pairs: {len(pair_table)}\n"
        )

        report.write(
            f"Probes tested: {len(results)}\n"
        )

        report.write(
            f"Paired t-test significant probes: "
            f"{len(significant)}\n"
        )

        report.write(
            f"Higher in tumor: {len(higher)}\n"
        )

        report.write(
            f"Lower in tumor: {len(lower)}\n"
        )

        report.write(
            f"Wilcoxon significant probes: "
            f"{len(wilcoxon_significant)}\n"
        )

        report.write(
            f"Significant in both tests: "
            f"{len(comparison)}\n\n"
        )

        report.write(
            "TOP 10 PAIRED T-TEST RESULTS\n"
        )

        report.write("-" * 60 + "\n")

        columns = [
            "probe_id",
            "gene_symbol",
            "mean_difference_tumor_minus_normal",
            "adjusted_p_value",
            "wilcoxon_adjusted_p_value"
        ]

        report.write(
            results[columns].head(10).to_string(index=False)
        )

        report.write("\n\nTOP 10 RESULTS SIGNIFICANT IN BOTH TESTS\n")

        report.write("-" * 60 + "\n")

        report.write(
            comparison[columns].head(10).to_string(index=False)
        )

        report.write("\n\nLIMITATIONS\n")

        report.write(
            "1. This is an observational microarray dataset.\n"
            "2. Adjacent non-tumor tissue is not equivalent "
            "to healthy lung tissue from unrelated individuals.\n"
            "3. Bulk tissue expression can be affected by "
            "cell-type composition and tumor purity.\n"
            "4. The analysis includes 31 matched patient pairs.\n"
            "5. Multiple probes can map to the same gene.\n"
            "6. Statistical associations do not establish "
            "causation or clinical usefulness.\n"
            "7. Paired t-tests assume approximately normal "
            "paired differences. The Wilcoxon test provides "
            "a complementary sensitivity analysis, but also "
            "has assumptions and does not remove all limitations.\n"
        )

    print("Report saved:", report_path)


# ==========================================
# 9. MAIN PROGRAM
# ==========================================

def main():

    print("=" * 60)
    print("GSE63459 DIFFERENTIAL EXPRESSION ANALYSIS")
    print("=" * 60)

    for path in [MATRIX_FILE, ANNOTATION_FILE]:

        if not path.exists():
            raise FileNotFoundError(
                f"Required file not found: {path}"
            )

    expression, lines = read_geo_matrix()

    samples = read_sample_metadata(lines)

    pair_table = identify_pairs(
        samples,
        expression
    )

    annotation = read_annotation()

    (
        results,
        significant,
        wilcoxon_significant,
        comparison
    ) = perform_analysis(
        expression,
        pair_table,
        annotation
    )

    create_volcano_plot(results)

    generate_report(
        results,
        significant,
        wilcoxon_significant,
        comparison,
        pair_table
    )

    print("\nAnalysis completed successfully!")
    print("Check the output folder for all results.")


if __name__ == "__main__":
    main()
