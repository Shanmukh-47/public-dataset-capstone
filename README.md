# Public Dataset Capstone: Lung Adenocarcinoma Gene Expression Analysis

## Project Overview

This project analyzes publicly available gene expression data from the NCBI Gene Expression Omnibus (GEO) dataset GSE63459.

The objective is to identify gene-expression differences between Stage I lung adenocarcinoma tumor tissue and matched adjacent non-tumor lung tissue.

## Biological Question

Which genes show different expression levels between Stage I lung adenocarcinoma tissue and adjacent non-tumor lung tissue?

## Dataset Information

- **GEO Accession:** GSE63459
- **Organism:** Homo sapiens
- **Platform:** GPL6883 – Illumina HumanRef-8 v3.0
- **Expression probes:** 24,526
- **Tumor samples:** 33
- **Adjacent non-tumor samples:** 32
- **Matched patient pairs analyzed:** 31

**Dataset:** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63459

## Tools and Libraries

- Python
- pandas
- NumPy
- SciPy
- statsmodels
- Matplotlib

## Analysis Workflow

1. Load the GEO series matrix expression data.
2. Extract sample metadata and patient identifiers.
3. Identify matched tumor and adjacent non-tumor samples.
4. Match expression probes with platform gene annotations.
5. Perform paired t-tests for each expression probe.
6. Perform Wilcoxon signed-rank tests as a sensitivity analysis.
7. Apply Benjamini-Hochberg false discovery rate (FDR) correction separately to both statistical tests.
8. Compare significant results between the two methods.
9. Generate CSV result files, a volcano plot, and a final report.

## Main Results

| Analysis | Significant probes (FDR < 0.05) |
|---|---:|
| Paired t-test | 7,398 |
| Wilcoxon signed-rank test | 7,501 |
| Significant in both tests | 7,087 |

Among the 7,087 probes significant in both tests:

- 3,785 showed higher expression in tumor tissue.
- 3,302 showed lower expression in tumor tissue.
- These probes mapped to 6,289 unique annotated gene symbols.

The agreement between the two methods provides a sensitivity check for many observed expression differences.

These counts represent expression probes, not unique genes.

## Output Files

The `output/` directory contains:

- `differential_expression_results.csv` – Complete paired statistical analysis.
- `significant_probes_FDR_0.05.csv` – Paired t-test significant probes.
- `wilcoxon_significant_probes_FDR_0.05.csv` – Wilcoxon significant probes.
- `results_significant_in_both_tests.csv` – Probes significant in both methods.
- `matched_patient_pairs.csv` – Matched patient sample information.
- `volcano_plot.png` – Volcano plot of paired t-test results.
- `final_report.txt` – Summary of methods, results, and limitations.

## How to Run

### 1. Clone the repository

```bash
git clone https://github.com/Shanmukh-47/public-dataset-capstone.git
cd public-dataset-capstone
```

### 2. Install dependencies

```bash
python -m pip install -r requirements.txt
```

### 3. Run the analysis

Ensure these two input files are present in the project root:

- `GSE63459_series_matrix.txt.gz`
- `GPL6883-11606.txt`

Then execute:

```bash
python analyze_expression.py
```

The generated files will be saved in the `output/` directory.

## Scientific Interpretation

The analysis identified thousands of expression probes with statistically significant differences between tumor and adjacent non-tumor lung tissue.

Many findings remained significant under both paired t-tests and Wilcoxon signed-rank tests. This provides a useful sensitivity check rather than proof that every result is biologically important.

Expression differences are reported in the units of the supplied processed expression data. They should not be interpreted directly as fold changes.

## Limitations

1. The study is observational and cannot establish causation.
2. Adjacent non-tumor tissue is not necessarily equivalent to healthy lung tissue.
3. Bulk tissue expression can be influenced by cell-type composition and tumor purity.
4. The analysis includes 31 matched patient pairs.
5. Multiple probes can map to the same gene.
6. Paired t-tests assume approximately normal paired differences.
7. The Wilcoxon test has its own assumptions and tests a different statistical feature.
8. Statistical significance does not automatically indicate clinical significance.

## Conclusion

This project demonstrates a reproducible bioinformatics workflow for analyzing public gene-expression data, identifying differential expression, correcting for multiple testing, and comparing complementary statistical methods.

The findings provide a starting point for further biological investigation of Stage I lung adenocarcinoma.

## Data Source and Acknowledgment

All expression data and platform annotations were obtained from the NCBI Gene Expression Omnibus (GEO).

- **Dataset:** GSE63459
- **Platform:** GPL6883
