# Breast cancer survival prediction using clinical and gene expression data

**Research question:** Does tumour gene expression improve the overall survival prediction beyond standard clinical predictors?

Using the METABRIC dataset, I compared six survival models combining clinical data with different representations of tumour gene expression. Adding expression data improved risk discrimination in several models, but the most consistent results were obtained by applying principal component analysis (PCA) to high-variance gene expression features. Improvements in five-year survival probability predictions were less conclusive.

## Motivation

I completed this project in November 2026 alongside my master's studies in Engineering Biology at Linköping University. Since June 2025, I have worked as a research intern at the Department of Biomedical Engineering, using mechanistic mathematical modelling and clinical trial data to investigate how biological variability among patients may influence drug exposure and treatment response. 

I wanted to complement this experience with a more data-driven approach to biomedical research. Through this project, I have developed practical skills in data processing, machine learning and statistical evaluation, broadening my experience in computational biology.

## Dataset and study design

The data were obtained from the [METABRIC breast cancer study](https://www.cbioportal.org/study/summary?id=brca_metabric) through cBioPortal. The final cohort consisted of 1979 patients with matched clinical data and microarray gene expression data as well as valid survival outcomes. The overall survival was modelled using observed survival time and event status, while accounting for right-censoring.

Five clinical predictors were selected: age at diagnosis, tumour size, histological grade, number of positive lymph nodes and estrogen receptor (ER) status measured by immunohistochemistry. The prediction setting was determined to be after histological assessment but before systemic treatment, such as chemotherapy.

| Cohort characteristic | Overall | Training | Test |
|---|---:|---:|---:|
| Patients | 1979 | 1583 | 396 |
| Age at diagnosis, median (years) | 61.8 | 61.9 | 61.2 |
| Deaths | 1143 (57.8%) | 914 (57.7%) | 229 (57.8%) |
| Right-censored | 836 (42.2%) | 669 (42.3%) | 167 (42.2%) |
| Observed time, median (months) | 116.5 | 117.6 | 111.8 |

[Full cohort characteristics](results/tables/cohort_characteristics.csv)

The dataset was divided into training (80%) and held-out test (20%) sets, stratified by event status (deceased vs censored). Model development was performed using five-fold stratified cross-validation on the training set. All data-dependent preprocessing and feature selection were performed using only the training data within each fold to prevent data leakage. The final models were refitted on the complete training set before evaluation on the held-out test set.

![Study design and modelling workflow](results/figures/study_design.png)

## Modelling approaches

All six models use ridge-penalized Cox proportional hazards regression with a penalizer of 0.1. Models B–F include the same five clinical predictors as Model A. By using the same regression method, clinical predictors and data splits across all models, we can focus the comparison on different approaches to incorporating gene expression data.

| Model | Expression representation | Additional features |
|---|---|---:|
| A – Clinical baseline | None | 0 |
| B – High-variance features + PCA | 2000 expression measurements selected by variance and reduced to principal components | 20 |
| C – PAM50 | Expression of the 50 genes from the published PAM50 panel | 50 |
| D – Cox screening | 50 genes ranked by a clinically adjusted Cox score test | 50 |
| E – Cox screening + PCA | The same supervised selection as Model D, followed by PCA | 20 |
| F – Hallmark pathways | Mean standardized expression of genes in each of the 50 MSigDB Hallmark gene sets | 50 |

The supervised screening approach in Models D and E uses a vectorized Cox score test to rank genes according to their association with survival. This was done after adjustment for the clinical predictors. Model C uses the PAM50 gene list as a predefined feature set, it does not reproduce the original subtype classifier or clinical risk score. Model F uses simple expression-based pathway scores rather than directly measuring pathway activity.

## Results

Models were evaluated using the concordance index (C-index), which measures risk ranking, and the five-year Brier score, which measures the prediction error of survival probability. Inverse probability of censoring weighting (IPCW) was used to account for censored patients. The five-year calibration was also assessed. Uncertainty was estimated using 2000 paired bootstrap resamples of the test patients, without refitting the models.

| Model | Mean CV C-index | Test C-index (95% CI) | Five-year Brier score (95% CI) |
|---|---:|---:|---:|
| A – Clinical baseline | 0.6581 | 0.6537 (0.6138–0.6932) | 0.1588 (0.1362–0.1831) |
| B – High-variance features + PCA | 0.6785 | 0.6776 (0.6405–0.7153) | 0.1556 (0.1334–0.1790) |
| C – PAM50 | 0.6675 | 0.6529 (0.6144–0.6917) | 0.1577 (0.1356–0.1819) |
| D – Cox screening | 0.6666 | 0.6784 (0.6421–0.7143) | 0.1589 (0.1361–0.1814) |
| E – Cox screening + PCA | 0.6674 | 0.6769 (0.6419–0.7131) | 0.1569 (0.1345–0.1799) |
| F – Hallmark pathways | 0.6742 | 0.6686 (0.6297–0.7062) | 0.1554 (0.1332–0.1789) |
| Kaplan–Meier reference | - | - | 0.1796 (0.1552–0.2044) |

A higher C-index and a lower Brier score indicate better performance. The Kaplan–Meier reference assigns all patients the same five-year survival probability estimated from the training cohort. [Full performance table](results/tables/model_performance_formatted.csv).

### Does gene expression improve survival discrimination?

![Paired differences in C-index and Brier score relative to the clinical baseline](results/figures/incremental_performance.png)

*Positive differences favour the expression-based model. Error bars show paired 95% bootstrap confidence intervals.*

Model B provided the most consistent evidence of improved discrimination, increasing the mean CV C-index from 0.6581 to 0.6785 and the test C-index from 0.6537 to 0.6776. The paired test improvement was 0.0238 (95% CI: 0.0049–0.0422). Model E also had a confidence interval narrowly excluding zero. Model D achieved the highest test C-index, but its improvement was less consistent between cross-validation and held-out evaluation. These results support a modest improvement in risk ranking but does not establish one expression model as superior to the others.

### Does the representation of gene expression matter?

The broad, unsupervised PCA approach performed well despite not selecting features based on survival. One possible explanation for this is that PCA captures coordinated expression patterns related to tumour subtype, proliferation and other biological differences between tumours. Some of this information may already be reflected in grade and ER status, potentially limiting the additional predictive value of expression data.

Models D and E achieved similar performance, suggesting that PCA can retain much of the predictive information in the screened genes while reducing the number of coefficients. However, gene selection was relatively unstable across folds, with only three genes consistently appearing in the top 50. This highlights the difficulty of identifying a robust individual gene signature in high-dimensional data.

Model F achieved the second-highest mean CV C-index. Several pathway scores, including hypoxia and mTORC1 signalling, had consistently positive Cox coefficients across folds. These are biologically plausible associations, but correlated gene sets and the observational design limit interpretation of individual coefficients. Model C's improvement in cross-validation was not reproduced in the test set, but this does not imply that PAM50 lacks clinical prognostic value.

### Does improved discrimination translate into better survival probabilities?

The clinical baseline improved the five-year Brier score relative to the Kaplan–Meier reference. Models B and F further reduced the point estimate, but none of the expression-based models had a paired 95% confidence interval for improvement excluding zero.

![Five-year survival calibration for all six models](results/figures/survival_calibration.png)

*Patients were divided into five groups based on predicted survival for each model. Observed survival was estimated using Kaplan–Meier, with 95% confidence intervals. The dashed line represents perfect calibration.*

Observed five-year survival was 76.5%, while mean predicted survival ranged from 77.3% to 78.0%. Models D, E and F showed good apparent agreement between predicted and observed survival across risk groups, particularly Model D. However, the calibration comparisons are descriptive and cannot establish one model as superior. Overall, the evidence for improved absolute survival predictions is weaker than that for improved discrimination.

## Comparison with previous research

Modest improvements from adding gene expression have also been reported in other METABRIC studies. [Neapolitan and Jiang (2015)](https://doi.org/10.1371/journal.pone.0117658) reported increases in C-index of 0.006–0.012 across five-, ten- and fifteen-year prediction horizons when comparing their best clinical-only and combined models. [Chowdhury et al. (2023)](https://doi.org/10.1186/s13058-023-01612-9) found no statistically significant improvements in discrimination when adding genomic risk scores to PREDICT for breast cancer-specific survival. Differences in endpoints, clinical predictors, models and validation methods prevent direct comparison, but both studies suggest that moderate improvements from adding gene expression data are not unusual.

## Limitations

- This is an internal validation within a single historical dataset. Performance in independent cohorts or under current treatment practices remains unknown.
- The clinical baseline is intentionally limited to five predictors and should not be regarded a validated clinical prognostic tool. The added value of expression data may differ with a more comprehensive clinical model.
- Overall survival includes deaths unrelated to breast cancer. Treatment effects and differences in timing between histological assessment and the start of survival follow-up were not explicitly accounted for.
- Cox regression assumes proportional hazards and a linear combination of predictors on the log-hazard scale. More complex relationships may therefore not be captured.
- The bootstrap confidence intervals do not account for uncertainty in model fitting and are not adjusted for multiple comparisons. The gene selection and pathway analyses are exploratory and do not establish causal relationships.

## Conclusion

Tumour gene expression provided modest additional discriminatory value beyond the selected clinical predictors in METABRIC. Summarizing high-dimensional expression through PCA produced the most consistent improvement, while supervised selection and pathway-based approaches offered alternative representations with promising performance. Improvements in five-year survival probability accuracy remain inconclusive. External validation would be needed to establish generalizability, and further evaluation would of course be required before any considerations of clinical use.

## Code and reproducibility

The analysis is implemented in Python using pandas, NumPy, scikit-learn, lifelines and scikit-survival.

| File | Purpose |
|---|---|
| `notebooks/1_data_exploration.ipynb` | Cohort definition, exploratory analysis and initial models |
| `notebooks/2_survival_modeling.ipynb` | Expression feature selection, model development and cross-validation |
| `notebooks/3_final_evaluation.ipynb` | Held-out evaluation, bootstrap confidence intervals, figures and tables |
| `scripts/utils.py` | Shared data loading, preprocessing, Cox screening and pathway scoring functions |
| `results/` | Final figures and tables |
| `pyproject.toml` | Project configuration and dependencies |
| `uv.lock` | Locked dependency versions |

### Reproduce the analysis


1. Clone the repository and create a `data/` directory in the repository root.
2. Download the [METABRIC dataset](https://www.cbioportal.org/study/summary?id=brca_metabric) and place the following files in the `data/` directory:
   - `data_clinical_patient.txt`
   - `data_clinical_sample.txt`
   - `data_mrna_illumina_microarray.txt`
3. Download the human Hallmark gene sets (version 2026.2.Hs, gene symbols) from [MSigDB](https://www.gsea-msigdb.org/gsea/msigdb/human/collections.jsp) and place `h.all.v2026.2.Hs.symbols.gmt` in the same directory.
4. Install dependencies from the repository root using [uv](https://docs.astral.sh/uv/): `uv sync --locked`.
5. Open the notebooks in VS Code with the Python and Jupyter extensions installed. Select the Python kernel from the project's `.venv/` directory and run the notebooks in numerical order.


The training/test split, cross-validation partitions and bootstrap resampling use a fixed random seed of 42.

## References and data sources

- Curtis et al. (2012). [The genomic and transcriptomic architecture of 2,000 breast tumours reveals novel subgroups](https://pubmed.ncbi.nlm.nih.gov/22522925/). *Nature*.
- Pereira et al. (2016). [The somatic mutation profiles of 2,433 breast cancers refines their genomic and transcriptomic landscapes](https://doi.org/10.1038/ncomms11479). *Nature Communications*.
- Parker et al. (2009). [Supervised risk predictor of breast cancer based on intrinsic subtypes](https://doi.org/10.1200/JCO.2008.18.1370). *Journal of Clinical Oncology*.
- Liberzon et al. (2015). [The Molecular Signatures Database (MSigDB) hallmark gene set collection](https://doi.org/10.1016/j.cels.2015.12.004). *Cell Systems*.
- Neapolitan and Jiang (2015). [Study of integrated heterogeneous data reveals prognostic power of gene expression for breast cancer survival](https://doi.org/10.1371/journal.pone.0117658). *PLOS ONE*.
- Chowdhury et al. (2023). [Evaluation and comparison of different breast cancer prognosis scores based on gene expression data](https://doi.org/10.1186/s13058-023-01612-9). *Breast Cancer Research*.

## Data licensing

This project contains information derived from the [METABRIC dataset](https://www.cbioportal.org/study/summary?id=brca_metabric), available under the [Open Database Licence (ODbL 1.0)](https://opendatacommons.org/licenses/odbl/1-0/).

The MSigDB Hallmark gene sets are available under the [MSigDB licence terms](https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp), including the Creative Commons Attribution 4.0 International Licence.

The source datasets are not distributed with this repository. The notebooks and scripts provide the methods required to reconstruct the processed data and reproduce the analyses.

