from pathlib import Path

import pandas as pd
from sklearn.compose import ColumnTransformer
from sklearn.pipeline import Pipeline
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import StandardScaler, OneHotEncoder
from sklearn.decomposition import PCA
import numpy as np
from lifelines import CoxPHFitter
from scipy.stats import norm
from statsmodels.stats.multitest import multipletests


def load_metabric_data(data_dir):
    """Load and align the METABRIC clinical, expression and survival data."""

    data_dir = Path(data_dir)

    expression_file = data_dir / "data_mrna_illumina_microarray.txt"
    patient_file = data_dir / "data_clinical_patient.txt"
    sample_file = data_dir / "data_clinical_sample.txt"

    for path in (expression_file, patient_file, sample_file):
        if not path.is_file():
            raise FileNotFoundError(f"Missing METABRIC file: {path}")


    # Reconstruct the same eligible cohort and clinical records as notebook 1.
    expression_samples = pd.read_csv(expression_file, sep="\t", nrows=0).columns[2:]
    patient_df = pd.read_csv(patient_file, sep="\t", comment="#")
    sample_df = pd.read_csv(sample_file, sep="\t", comment="#")

    matched_df = pd.DataFrame({"SAMPLE_ID": expression_samples})
    matched_df = matched_df.merge(
        sample_df[["SAMPLE_ID", "PATIENT_ID"]],
        on="SAMPLE_ID", how="left", validate="one_to_one"
    )
    matched_df = matched_df.merge(
        patient_df[["PATIENT_ID", "OS_MONTHS", "OS_STATUS"]],
        on="PATIENT_ID", how="left", validate="one_to_one"
    )
    matched_df["OS_MONTHS"] = pd.to_numeric(matched_df["OS_MONTHS"], errors="coerce")

    analysis_df = matched_df.loc[
        matched_df["OS_MONTHS"].gt(0)
        & matched_df["OS_STATUS"].isin(["0:LIVING", "1:DECEASED"])
    ].copy()

    clinical_df = analysis_df[["SAMPLE_ID", "PATIENT_ID", "OS_MONTHS", "OS_STATUS"]].merge(
        sample_df[["SAMPLE_ID", "PATIENT_ID", "TUMOR_SIZE", "GRADE"]],
        on=["SAMPLE_ID", "PATIENT_ID"], how="left", validate="one_to_one"
    ).merge(
        patient_df[[
            "PATIENT_ID", "AGE_AT_DIAGNOSIS",
            "LYMPH_NODES_EXAMINED_POSITIVE", "ER_IHC"
        ]],
        on="PATIENT_ID", how="left", validate="one_to_one"
    )

    assert clinical_df["SAMPLE_ID"].is_unique
    assert clinical_df["PATIENT_ID"].is_unique
    assert len(clinical_df) == 1979, "Cohort differs from the exploration notebook"

    # Preserve expression-row positions; identifiers will be mapped in step 2.
    expression_data = pd.read_csv(
        expression_file,
        sep="\t",
        usecols=clinical_df["SAMPLE_ID"].tolist(),
        dtype="float32"
    )
    X_expr = expression_data.T.reindex(clinical_df["SAMPLE_ID"])

    clinical_features = [
        "AGE_AT_DIAGNOSIS", "TUMOR_SIZE", "GRADE",
        "LYMPH_NODES_EXAMINED_POSITIVE", "ER_IHC"
    ]
    clinical_indexed = clinical_df.set_index("SAMPLE_ID")
    X_clin = clinical_indexed.loc[X_expr.index, clinical_features]

    y = pd.DataFrame({
        "time": clinical_indexed.loc[X_expr.index, "OS_MONTHS"],
        "event": clinical_indexed.loc[X_expr.index, "OS_STATUS"].map({
            "1:DECEASED": 1, "0:LIVING": 0
        })
    }, index=X_expr.index)

    assert X_clin.index.equals(X_expr.index) and y.index.equals(X_expr.index)
    assert not y.isna().any().any()
    assert X_clin.shape == (1979, 5)
    assert X_expr.shape == (1979, 20603)

    return X_clin, X_expr, y


def make_clinical_preprocessor():

    numeric_features = [
        "AGE_AT_DIAGNOSIS",
        "TUMOR_SIZE",
        "LYMPH_NODES_EXAMINED_POSITIVE"
    ]

    categorical_features = ["GRADE", "ER_IHC"]

    return ColumnTransformer([
        ("num", Pipeline([
            ("imputer", SimpleImputer(strategy="median")),
            ("scaler", StandardScaler())
        ]), numeric_features),
        ("cat", Pipeline([
            ("imputer", SimpleImputer(strategy="most_frequent")),
            ("encoder", OneHotEncoder(
                handle_unknown="ignore",
                sparse_output=False
            ))
        ]), categorical_features)
    ])


def make_expression_pipeline(n_pcs):
    return Pipeline([
        ("imputer", SimpleImputer(strategy="median")),
        ("scaler", StandardScaler()),
        ("pca", PCA(n_components=n_pcs, random_state=42))
    ])


def aggregate_gene_expression(X_expr, data_dir):
    """Map expression features to gene symbols and average duplicates."""

    gene_ids = pd.read_csv(
        Path(data_dir) / "data_mrna_illumina_microarray.txt",
        sep="\t",
        usecols=["Hugo_Symbol", "Entrez_Gene_Id"]
    )

    assert gene_ids.index.equals(X_expr.columns)

    X_expr_gene = X_expr.copy()
    X_expr_gene.columns = gene_ids["Hugo_Symbol"].values

    X_expr_gene = X_expr_gene.T.groupby(level=0).mean().T

    assert X_expr_gene.index.equals(X_expr.index)
    assert X_expr_gene.columns.is_unique
    assert set(X_expr_gene.columns) == set(gene_ids["Hugo_Symbol"])

    return X_expr_gene


def make_gene_preprocessor():
    return Pipeline([
        ("imputer", SimpleImputer(strategy="median")),
        ("scaler", StandardScaler())
    ])


def prepare_clinical_null(fit_ids, X_clin, y):

    null_preprocessor = make_clinical_preprocessor()
    null_preprocessor.set_params(cat__encoder__drop="first")

    # Fit and transform the clinical predictors
    clin_null = null_preprocessor.fit_transform(X_clin.loc[fit_ids])

    clin_null_df = pd.DataFrame(
        clin_null,
        index=fit_ids,
        columns=null_preprocessor.get_feature_names_out()
    )

    null_df = clin_null_df.copy()
    null_df[["time", "event"]] = y.loc[fit_ids, ["time", "event"]]

    # Initialize and fit the unpenalized Cox model
    null_model = CoxPHFitter(penalizer=0.0)
    null_model.fit(null_df, duration_col="time", event_col="event")

    # Extract clinical relative hazards as a NumPy array
    weights = null_model.predict_partial_hazard(X=clin_null_df).to_numpy()

    X_null = clin_null_df.to_numpy()

    times = y.loc[fit_ids, "time"].to_numpy()
    events = y.loc[fit_ids, "event"].to_numpy().astype(bool)

    # Recover clinical information matrix from lifelines
    I_bb = np.linalg.inv(
        null_model.variance_matrix_.to_numpy()
    )

    return X_null, times, events, weights, I_bb


def construct_weight_matrix(times, events, weights):

    event_times = np.unique(times[events])

    n_patients = len(times)
    n_events = events.sum()

    P = np.zeros((n_events, n_patients))

    row = 0

    for t in event_times:

        risk_set = times >= t
        deaths = (times == t) & events
        d = deaths.sum()

        w_risk = weights[risk_set]
        deaths_in_risk = deaths[risk_set]

        for j in range(d):

            fraction = j / d

            w_adjusted = w_risk.copy()
            w_adjusted[deaths_in_risk] *= (1 - fraction)

            # Normalize the adjusted weights
            w_normalized = w_adjusted / np.sum(w_adjusted)

            # Store the normalized weights
            P[row, risk_set] = w_normalized

            row += 1

    assert row == n_events
    assert np.allclose(P.sum(axis=1), 1)

    return P


def calculate_cox_scores(Z_genes, P, X_null, I_bb, events):

    # Identify finite, nonconstant predictors
    valid = (
        np.isfinite(Z_genes).all(axis=0)
        & (np.ptp(Z_genes, axis=0) > 0)
    )

    Z = Z_genes[:, valid].astype(np.float64)

    # Center and scale each gene
    Z = (Z - Z.mean(axis=0)) / Z.std(axis=0)

    # Reusable quantities
    total_weights = P.sum(axis=0)
    expected_X = P @ X_null
    expected_genes = P @ Z

    # Raw scores
    U = Z[events].sum(axis=0) - expected_genes.sum(axis=0)

    # Gene-specific information
    I_gg = (
        np.sum(total_weights[:, None] * Z ** 2, axis=0)
        - np.sum(expected_genes ** 2, axis=0)
    )

    # Clinical-gene cross-information
    I_bg = (
        X_null.T @ (total_weights[:, None] * Z)
        - expected_X.T @ expected_genes
    )

    # Efficient information
    I_eff = I_gg - np.sum(
        I_bg * np.linalg.solve(I_bb, I_bg),
        axis=0
    )

    # Identify numerically usable predictors.
    usable = (I_gg > 0) & (I_eff > 1e-10 * I_gg)

    # Calculate scores only for usable predictors
    scores = np.full(Z.shape[1], np.nan)
    scores[usable] = U[usable] / np.sqrt(I_eff[usable])

    # Restore original dimensions
    all_scores = np.full(Z_genes.shape[1], np.nan)
    all_scores[valid] = scores

    return all_scores


def rank_genes(fit_ids, X_expr_gene, X_clin, y, batch_size=5000):

    # Prepare clinical null model
    X_null, times, events, weights, I_bb = prepare_clinical_null(fit_ids, X_clin, y)

    # Construct Efron weight matrix
    P = construct_weight_matrix(times, events, weights)

    all_gene_names = X_expr_gene.columns
    score_batches = []

    for i in range(0, len(all_gene_names), batch_size):

        batch_genes = all_gene_names[i:i + batch_size]

        # Extract and impute expression
        expr_batch = X_expr_gene.loc[fit_ids, batch_genes]
        expr_batch = expr_batch.fillna(expr_batch.median())

        Z_batch = expr_batch.to_numpy(dtype=np.float64)

        # Calculate batch scores
        batch_scores = calculate_cox_scores(Z_batch, P, X_null, I_bb, events)

        score_batches.append(batch_scores)

    all_scores = np.concatenate(score_batches)

    # Construct gene ranking
    ranking = pd.DataFrame({
        "Gene": all_gene_names,
        "Score": all_scores
    })

    ranking = ranking.loc[
        np.isfinite(ranking["Score"])
    ].copy()

    # Calculate raw and adjusted p-values
    ranking["p_value"] = 2 * norm.sf(ranking["Score"].abs())

    ranking["p_adjusted"] = multipletests(
        ranking["p_value"],
        method="fdr_bh"
    )[1]

    ranking = ranking.sort_values("p_value").reset_index(drop=True)

    return ranking


def load_hallmark_gene_sets(hallmark_file, available_genes):
    """Load Hallmark gene sets and match them to available gene symbols."""

    hallmark_gene_sets = {}

    with Path(hallmark_file).open("r", encoding="utf-8") as file:
        for line in file:
            fields = line.strip().split("\t")

            pathway_name = fields[0]
            genes = fields[2:]

            hallmark_gene_sets[pathway_name] = genes

    available_genes = set(available_genes)

    hallmark_matched = {
        pathway: sorted(set(genes) & available_genes)
        for pathway, genes in hallmark_gene_sets.items()
    }

    assert len(hallmark_matched) == 50
    assert all(len(genes) > 0 for genes in hallmark_matched.values())

    return hallmark_matched


def prepare_pathway_scores(
    fit_ids, val_ids, X_expr_gene, hallmark_matched
):
    """Calculate pathway scores using training-fitted preprocessing."""

    hallmark_genes = sorted(set().union(*hallmark_matched.values()))

    # Extract expression data.
    expr_fit = X_expr_gene.loc[fit_ids, hallmark_genes]
    expr_val = X_expr_gene.loc[val_ids, hallmark_genes]

    # Impute and standardize gene expression.
    expr_pipeline = make_gene_preprocessor()

    expr_fit_processed = expr_pipeline.fit_transform(expr_fit)
    expr_val_processed = expr_pipeline.transform(expr_val)

    # Restore gene names and patient IDs.
    expr_fit_z = pd.DataFrame(
        expr_fit_processed,
        index=fit_ids,
        columns=hallmark_genes
    )

    expr_val_z = pd.DataFrame(
        expr_val_processed,
        index=val_ids,
        columns=hallmark_genes
    )

    # Calculate mean standardized expression per pathway.
    pathway_fit = pd.DataFrame(index=fit_ids)
    pathway_val = pd.DataFrame(index=val_ids)

    for pathway_name, genes in hallmark_matched.items():

        pathway_fit[pathway_name] = expr_fit_z[genes].mean(axis=1)
        pathway_val[pathway_name] = expr_val_z[genes].mean(axis=1)

    # Standardize pathway scores.
    pathway_scaler = StandardScaler()

    pathway_fit_processed = pathway_scaler.fit_transform(pathway_fit)
    pathway_val_processed = pathway_scaler.transform(pathway_val)

    return (
        pathway_fit_processed,
        pathway_val_processed,
        expr_pipeline,
        pathway_scaler
    )