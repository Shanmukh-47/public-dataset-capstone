# Lung Adenocarcinoma Gene Expression Analysis

### Bioinformatics Capstone Project

## About This Project

For this project, I worked with publicly available gene expression data to study lung adenocarcinoma.

My main goal was to identify genes that show differences in expression between Stage I lung adenocarcinoma tumor tissue and nearby non-tumor lung tissue.

I used Python to process the data, perform statistical tests, compare the results, and create visualizations.

## Dataset Details

I downloaded the dataset from the National Center for Biotechnology Information (NCBI) Gene Expression Omnibus (GEO).

- **GEO Accession:** GSE63459
- **Organism:** Homo sapiens
- **Platform:** GPL6883
- **Expression probes analyzed:** 24,526
- **Matched patient pairs:** 31

**Dataset link:** [GSE63459 – NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63459)

## Tools I Used

- Python
- Pandas – for handling and analyzing data
- NumPy – for numerical operations
- SciPy – for statistical testing
- Statsmodels – for multiple-testing correction
- Matplotlib – for creating plots
- Git and GitHub – for version control and project sharing

## What I Did

I followed these steps during the analysis:

1. Downloaded the gene expression dataset from GEO.
2. Loaded the expression data and sample information using Python.
3. Identified matched tumor and adjacent non-tumor samples from the same patients.
4. Matched expression probes with gene annotations.
5. Performed paired t-tests to identify differences in gene expression.
6. Used the Wilcoxon signed-rank test as an additional statistical analysis.
7. Applied Benjamini-Hochberg False Discovery Rate (FDR) correction separately to both tests.
8. Compared the significant results from both tests.
9. Generated CSV files, a volcano plot, and a final analysis report.

## Results

After analyzing 24,526 expression probes, I obtained the following results:

| Statistical Test | Significant Probes (FDR < 0.05) |
|---|---:|
| Paired t-test | 7,398 |
| Wilcoxon signed-rank test | 7,501 |
| Significant in both tests | 7,087 |

### What I Found

Among the 7,087 probes that were significant in both tests:

- 3,785 showed higher expression in tumor tissue.
- 3,302 showed lower expression in tumor tissue.
- These probes represented 6,289 unique annotated gene symbols.
- No gene symbols were missing in this shared significant group.

The results from both tests showed considerable agreement. This helped me understand how consistent the findings were across two different statistical approaches.

**Note:** These numbers represent expression probes, not individual genes. Multiple probes can correspond to the same gene.

## Volcano Plot

I created a volcano plot to visualize the differential expression results from the paired t-test.

The plot helps visualize the statistical significance and direction of expression differences between tumor and adjacent non-tumor tissue.

![Differential Expression Volcano Plot](./output/volcano_plot.png)

## Project Structure

Here is how I organized the project:

```text
public-dataset-capstone/
│
├── analyze_expression.py
├── README.md
├── requirements.txt
├── .gitignore
│
├── GSE63459_series_matrix.txt.gz
├── GPL6883-11606.txt
│
└── output/
    ├── differential_expression_results.csv
    ├── final_report.txt
    ├── matched_patient_pairs.csv
    ├── results_significant_in_both_tests.csv
    ├── significant_probes_FDR_0.05.csv
    ├── wilcoxon_significant_probes_FDR_0.05.csv
    └── volcano_plot.png
```

## How to Run This Project

If you want to run this project on your computer, follow these steps.

### Step 1: Clone the repository

```bash
git clone https://github.com/Shanmukh-47/public-dataset-capstone.git
cd public-dataset-capstone
```

### Step 2: Install the required libraries

```bash
python -m pip install -r requirements.txt
```

### Step 3: Run the Python script

Make sure the GEO expression dataset and platform annotation file are present in the project folder.

```bash
python analyze_expression.py
```

The analysis results will be generated inside the `output` folder.

## Limitations

While working on this project, I also considered some limitations:

1. The study uses observational data, so the results cannot establish cause and effect.
2. Adjacent non-tumor tissue may not be the same as completely healthy lung tissue.
3. Differences in cell types within tissue samples can affect gene expression measurements.
4. The analysis was performed using 31 matched patient pairs.
5. Multiple probes can represent the same gene.
6. Paired t-tests assume approximately normally distributed paired differences.
7. The Wilcoxon test has different assumptions and evaluates a different statistical feature.
8. Further biological experiments are needed to validate important findings.

## What I Learned

Through this project, I got practical experience working with a real public gene expression dataset.

I learned how to:

- Work with biological datasets using Python.
- Understand and match patient sample information.
- Perform paired statistical tests.
- Apply FDR correction.
- Compare results from different statistical methods.
- Create visualizations and interpret gene expression results.
- Organize and publish a bioinformatics project using GitHub.

## Conclusion

This project helped me understand how bioinformatics can be used to study differences in gene expression between cancer and adjacent non-tumor tissues.

It also gave me practical experience in Python programming, statistical analysis, biological data interpretation, and working with publicly available research datasets.

## Data Source

- **Database:** NCBI Gene Expression Omnibus (GEO)
- **GEO Accession:** GSE63459
- **Platform:** GPL6883

**Developed as part of my bioinformatics learning and capstone work.**
