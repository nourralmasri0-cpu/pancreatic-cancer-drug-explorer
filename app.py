
import streamlit as st
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

# ==========================================
# PAGE CONFIGURATION
# ==========================================

st.set_page_config(
    page_title="Pancreatic Cancer Drug Explorer",
    page_icon="ðŸ§¬",
    layout="wide"
)


st.success("Terms accepted. You may access the research explorer.")

st.title("Pancreatic Cancer Drug Sensitivity Explorer")
st.caption("Exploratory preclinical research | PRISM cell-line data")

st.warning(
    "RESEARCH DEMONSTRATION ONLY â€” This tool summarizes associations "
    "observed in cancer cell-line data. It is not clinically validated "
    "and must not be used to select or prescribe treatment for patients."
)

# ==========================================
# FILE PATHS
# ==========================================

APP_DIR = Path(__file__).resolve().parent

if (APP_DIR.parent / "03_Depmap").exists():
    PROJECT_DIR = APP_DIR.parent
else:
    PROJECT_DIR = APP_DIR

DATA_DIR = PROJECT_DIR / "03_Depmap"
TERMS_FILE = PROJECT_DIR / "TERMS_OF_USE.md"

STAT_FILE = DATA_DIR / "PRISM_Mutation_Drug_Sensitivity_Statistical_Results.csv"
ROBUST_FILE = DATA_DIR / "PRISM_Mutation_Drug_Sensitivity_R2_Robustness.csv"
POOLED_FILE = DATA_DIR / "PRISM_Mutation_Drug_Sensitivity_Pooled_Correction.csv"
MUTATION_FILE = DATA_DIR / "PRISM_Pancreatic_HTS002_Mutation_Analysis.csv"
TERMS_FILE = PROJECT_DIR / "TERMS_OF_USE.md"

# ==========================================
# TERMS OF USE AND VISITOR AGREEMENT
# ==========================================

st.header("Terms of Use")

if TERMS_FILE.exists():
    terms_text = TERMS_FILE.read_text(encoding="utf-8")

    with st.expander("Read the complete DepMap Terms of Use", expanded=False):
        st.markdown(terms_text)
else:
    st.error("Terms of Use document is missing.")
    st.stop()

accepted = st.checkbox(
    "I have read and agree to the DepMap Terms of Use. "
    "I will use this tool for non-commercial research purposes only."
)

if not accepted:
    st.info("Please accept the Terms of Use to access the research explorer.")
    st.stop()

st.success("Terms accepted. You may access the research explorer.")


# ==========================================
# LOAD DATA
# ==========================================

@st.cache_data
def load_data():

    stat = pd.read_csv(STAT_FILE)
    robust = pd.read_csv(ROBUST_FILE)
    pooled = pd.read_csv(POOLED_FILE)
    mutation = pd.read_csv(MUTATION_FILE)

    numeric_columns = [
        "AUC_difference", "P_value", "Gene_adjusted_p",
        "Global_adjusted_p", "Mutated_n", "No_record_n"
    ]

    for column in numeric_columns:
        if column in stat.columns:
            stat[column] = pd.to_numeric(stat[column], errors="coerce")

    for df in [robust, pooled]:
        for column in [
            "AUC_difference", "P_value", "Global_adjusted_p",
            "Gene_adjusted_p", "Pooled_adjusted_p",
            "Mutated_n", "No_record_n", "R2_threshold"
        ]:
            if column in df.columns:
                df[column] = pd.to_numeric(df[column], errors="coerce")

    for column in [
        "r2", "auc", "upper_limit", "lower_limit",
        "slope", "ec50", "ic50"
    ]:
        if column in mutation.columns:
            mutation[column] = pd.to_numeric(
                mutation[column], errors="coerce"
            )

    return stat, robust, pooled, mutation


try:
    results, robustness, pooled, mutation_data = load_data()

except Exception as error:
    st.error(f"Could not load research data: {error}")
    st.stop()


# ==========================================
# DATASET OVERVIEW
# ==========================================

st.header("Research dataset overview")

total = len(results)

negative = results[results["AUC_difference"] < 0]

gene_significant = results[
    (results["AUC_difference"] < 0) &
    (results["Gene_adjusted_p"] < 0.05)
]

global_significant = results[
    (results["AUC_difference"] < 0) &
    (results["Global_adjusted_p"] < 0.05)
]

c1, c2, c3, c4 = st.columns(4)

c1.metric("Associations", f"{total:,}")
c2.metric("Negative AUC differences", f"{len(negative):,}")
c3.metric("Gene-adjusted significant", len(gene_significant))
c4.metric("Globally significant", len(global_significant))

st.caption(
    "Negative AUC differences indicate lower median AUC in the "
    "mutation-bearing group. They represent an association, not "
    "proof of drug efficacy."
)

st.divider()


# ==========================================
# USER INPUT
# ==========================================

st.header("1. Enter molecular alterations")

genes = sorted(results["Gene"].dropna().unique())

selected_genes = st.multiselect(
    "Select mutated genes",
    options=genes,
    placeholder="For example: SMAD4, CDKN2A, TP53"
)

st.header("2. Display preferences")

direction = st.radio(
    "Which associations should be displayed?",
    [
        "Potentially greater sensitivity (negative AUC)",
        "All directions"
    ]
)

min_n = st.slider(
    "Minimum number of mutated cell lines",
    min_value=3,
    max_value=15,
    value=5
)

# ==========================================
# ANALYSIS
# ==========================================

if st.button("Analyze molecular profile", type="primary"):

    if not selected_genes:
        st.session_state["analysis_results"] = None
        st.info("Select at least one gene first.")

    else:

        filtered = results[
            results["Gene"].isin(selected_genes)
        ].copy()

        filtered = filtered[filtered["Mutated_n"] >= min_n]

        if direction.startswith("Potentially greater"):
            filtered = filtered[filtered["AUC_difference"] < 0]

        filtered = filtered.sort_values(
            ["P_value", "AUC_difference"],
            ascending=[True, True]
        )

        st.session_state["analysis_results"] = filtered


filtered = st.session_state.get("analysis_results")

if filtered is not None:

    st.header("3. Drug response explorer")

    if filtered.empty:

        st.info("No associations match your selected criteria.")

    else:

        with st.expander("All statistical results", expanded=False):
            st.write(f"Displaying **{len(filtered)}** associations.")
    
            for gene in selected_genes:
    
                gene_results = filtered[filtered["Gene"] == gene]
    
                if gene_results.empty:
                    continue
    
                st.subheader(gene)
    
                for _, row in gene_results.iterrows():
    
                    if row["AUC_difference"] < 0:
                        interpretation = "Direction suggests greater sensitivity"
                    elif row["AUC_difference"] > 0:
                        interpretation = "Direction suggests lower sensitivity"
                    else:
                        interpretation = "No observed difference"
    
                    adjusted = row["Gene_adjusted_p"]
    
                    if pd.notna(adjusted) and adjusted < 0.05:
                        evidence = "Significant after gene-level correction"
                    else:
                        evidence = "Not significant after gene-level correction"
    
                    with st.expander(
                        f"{row['Drug_name']} | {interpretation}"
                    ):
    
                        a, b, c = st.columns(3)
    
                        a.metric(
                            "AUC difference",
                            f"{row['AUC_difference']:.4f}"
                        )
    
                        b.metric(
                            "Raw p-value",
                            f"{row['P_value']:.4g}"
                        )
    
                        c.metric(
                            "Gene-adjusted p",
                            f"{adjusted:.4g}"
                            if pd.notna(adjusted) else "Unavailable"
                        )
    
                        st.write(
                            f"**Mutation group:** {int(row['Mutated_n'])} cell lines"
                        )
    
                        st.write(
                            f"**Comparison group:** {int(row['No_record_n'])} cell lines"
                        )
    
                        st.write(f"**Interpretation:** {interpretation}")
                        st.write(f"**Statistical evidence:** {evidence}")
    
                        global_p = row["Global_adjusted_p"]
    
                        st.write(
                            "**Global-adjusted p-value:** "
                            + (
                                f"{global_p:.4g}"
                                if pd.notna(global_p) else "Unavailable"
                            )
                        )
    
                        matching = robustness[
                            (robustness["Gene"] == row["Gene"]) &
                            (robustness["Drug_name"] == row["Drug_name"])
                        ].copy()
    
                        if not matching.empty:
    
                            matching = matching.sort_values("R2_threshold")
    
                            st.write("**RÂ² robustness analysis**")
    
                            st.dataframe(
                                matching[
                                    [
                                        "R2_threshold", "Mutated_n",
                                        "No_record_n", "AUC_difference",
                                        "P_value"
                                    ]
                                ],
                                hide_index=True,
                                use_container_width=True
                            )
    
                            negative_thresholds = matching[
                                matching["AUC_difference"] < 0
                            ]
    
                            if len(negative_thresholds) == 3:
                                st.info(
                                    "Negative AUC direction observed at "
                                    "all three RÂ² thresholds."
                                )
                            else:
                                st.info(
                                    "Negative AUC direction was not observed "
                                    "at all three RÂ² thresholds."
                                )
    
                        else:
                            st.caption("No corresponding RÂ² robustness records found.")
    
                        st.caption(
                            "All findings are exploratory and require "
                            "independent validation."
                        )
    
              # ==========================================
        # ==========================================
        # INTERACTIVE VISUALIZATIONS


        st.divider()
        st.subheader("Drug visualization")
      

        st.write(
            "Explore individual cell-line responses for a selected "
            "gene and drug."
        )

        # The original analysis uses the RÂ² >= 0.3 dataset.
        plot_r2_threshold = st.selectbox(
            "Minimum curve-fit RÂ² for visualization",
            options=[0.3, 0.5, 0.7],
            index=0,
            format_func=lambda x: f"RÂ² â‰¥ {x}"
        )

        available_genes = [
            gene for gene in selected_genes
            if gene in mutation_data.columns
        ]

        if not available_genes:

            st.warning(
                "Individual mutation-level visualizations are currently "
                "available for KRAS, TP53, CDKN2A, and SMAD4."
            )

        else:

            plot_gene = st.selectbox(
                "Choose gene for visualization",
                options=available_genes
            )

            gene_drugs = filtered[
                filtered["Gene"] == plot_gene
            ]["Drug_name"].dropna().unique().tolist()

            if not gene_drugs:

                st.info("No drugs are available for this gene under the current filters.")

            else:

                plot_drug = st.selectbox(
                    "Choose drug",
                    options=gene_drugs
                )

                # Find the selected drug in the cell-line dataset.
                plot_data = mutation_data[
                    mutation_data["name"].astype(str).str.casefold()
                    == str(plot_drug).casefold()
                ].copy()

                if plot_data.empty:

                    st.warning(
                        "No individual cell-line records were found "
                        "for this drug in the mutation dataset."
                    )

                else:

                    plot_data = plot_data[
                        plot_data["r2"] >= plot_r2_threshold
                    ].copy()

                    if plot_data.empty:

                        st.warning(
                            "No cell-line records pass the selected RÂ² threshold."
                        )

                    else:

                        plot_data = plot_data.drop_duplicates(
                            subset=["depmap_id"]
                        )

                        plot_data = plot_data.dropna(
                            subset=["auc", plot_gene]
                        )

                        plot_data[plot_gene] = pd.to_numeric(
                            plot_data[plot_gene], errors="coerce"
                        )

                        plot_data = plot_data[
                            plot_data[plot_gene].isin([0, 1])
                        ].copy()

                        mutated = plot_data[plot_data[plot_gene] == 1]
                        comparison = plot_data[plot_data[plot_gene] == 0]

                        if mutated.empty or comparison.empty:

                            st.warning(
                                "Both mutation-positive and comparison "
                                "cell lines are needed for these plots."
                            )

                        else:

                            st.caption(
                                f"{plot_gene} mutation-positive: {len(mutated)} | "
                                f"{plot_gene} mutation not recorded (0): "
                                f"{len(comparison)} | "
                                f"Total: {len(plot_data)}"
                            )

                            # ----------------------------------
                            # AUC BOXPLOT
                            # ----------------------------------

                            st.subheader("AUC comparison boxplot")

                            fig, ax = plt.subplots(figsize=(8, 5))

                            box_data = [
                                mutated["auc"].values,
                                comparison["auc"].values
                            ]

                            ax.boxplot(
                                box_data,
                                tick_labels=[
                                    f"{plot_gene} = 1",
                                    f"{plot_gene} = 0"
                                ],
                                patch_artist=False,
                                showfliers=True
                            )

                            rng = np.random.default_rng(42)

                            for position, values in enumerate(box_data, start=1):
                                jitter = rng.normal(
                                    0, 0.045, size=len(values)
                                )

                                ax.scatter(
                                    position + jitter,
                                    values,
                                    alpha=0.8,
                                    s=45
                                )

                            ax.set_ylabel("PRISM AUC")
                            ax.set_title(
                                f"{plot_drug}: AUC by {plot_gene} status"
                            )
                            ax.grid(axis="y", alpha=0.25)

                            st.pyplot(fig)
                            plt.close(fig)

                            st.caption(
                                "Each point represents one cell line. "
                                "The box shows the median and interquartile "
                                "range. Lower AUC is not automatically "
                                "equivalent to greater sensitivity unless "
                                "the assay's AUC direction is confirmed."
                            )

                            # ----------------------------------
                            # DOSE-RESPONSE FITTED CURVES
                            # ----------------------------------

                            st.subheader("Reconstructed fitted dose-response curves")

                            st.caption(
                                "These curves are reconstructed from the "
                                "reported upper limit, lower limit, slope, "
                                "and EC50. They are not raw experimental "
                                "measurements at individual concentrations."
                            )

                            required = [
                                "upper_limit", "lower_limit", "slope", "ec50"
                            ]

                            curve_data = plot_data.dropna(
                                subset=required
                            ).copy()

                            curve_data = curve_data[
                                (curve_data["ec50"] > 0) &
                                (curve_data["slope"] > 0)
                            ]

                            if curve_data.empty:

                                st.warning(
                                    "No valid fitted parameters are available "
                                    "for reconstructing dose-response curves."
                                )

                            else:

                                # Unitless concentration relative to EC50.
                                relative_dose = np.logspace(-2, 2, 150)

                                def fitted_curve(upper, lower, slope):
                                    return lower + (
                                        (upper - lower) /
                                        (1 + relative_dose ** slope)
                                    )

                                fig, ax = plt.subplots(figsize=(9, 5))

                                groups = [
                                    (1, f"{plot_gene} = 1"),
                                    (0, f"{plot_gene} = 0")
                                ]

                                for group_value, group_label in groups:

                                    group = curve_data[
                                        curve_data[plot_gene] == group_value
                                    ]

                                    if group.empty:
                                        continue

                                    fitted_curves = []

                                    for _, cell in group.iterrows():

                                        y = fitted_curve(
                                            cell["upper_limit"],
                                            cell["lower_limit"],
                                            cell["slope"]
                                        )

                                        fitted_curves.append(y)

                                        ax.plot(
                                            relative_dose,
                                            y,
                                            alpha=0.22,
                                            linewidth=1
                                        )

                                    # Group median fitted curve.
                                    median_upper = group["upper_limit"].median()
                                    median_lower = group["lower_limit"].median()
                                    median_slope = group["slope"].median()

                                    median_y = fitted_curve(
                                        median_upper,
                                        median_lower,
                                        median_slope
                                    )

                                    ax.plot(
                                        relative_dose,
                                        median_y,
                                        linewidth=2.8,
                                        label=f"{group_label} median fit"
                                    )

                                ax.set_xscale("log")
                                ax.set_xlabel(
                                    "Relative concentration (multiples of EC50)"
                                )
                                ax.set_ylabel("Fitted response")
                                ax.set_title(
                                    f"{plot_drug}: reconstructed fitted curves"
                                )
                                ax.legend()
                                ax.grid(alpha=0.25)

                                st.pyplot(fig)
                                plt.close(fig)

                                st.caption(
                                    "The horizontal axis is normalized to "
                                    "each curve's EC50 (EC50 = 1). Individual "
                                    "lines are cell-line fits; thicker lines "
                                    "represent curves calculated using group "
                                    "median parameters. These are exploratory "
                                    "reconstructions, not raw dose-response data."
                                )

                            # ----------------------------------
                            # CELL-LINE DATA TABLE
                            # ----------------------------------

                            with st.expander(
                                "View individual cell-line measurements"
                            ):

                                display_columns = [
                                    "depmap_id", "ccle_name", "auc",
                                    "r2", plot_gene
                                ]

                                st.dataframe(
                                    plot_data[display_columns].sort_values(
                                        "auc"
                                    ),
                                    hide_index=True,
                                    use_container_width=True
                                )

        st.divider()

        st.subheader("Download results")

        st.download_button(
            "Download displayed results (CSV)",
            data=filtered.to_csv(index=False).encode("utf-8"),
            file_name="pancreatic_exploratory_associations.csv",
            mime="text/csv"
        )


# ==========================================
# METHODOLOGY
# ==========================================

with st.expander("Research methodology and interpretation"):

    st.markdown("""
    **Data source:** PRISM drug-screening data from pancreatic cancer
    cell-line models.

    **AUC interpretation:**

    - Negative difference: lower median AUC in the mutation-bearing group.
    - Positive difference: higher median AUC in the mutation-bearing group.
    - AUC direction must be interpreted according to the assay's
      normalization and response definition.

    **Visualizations:**

    - AUC boxplots display individual cell-line observations.
    - Dose-response curves are reconstructed from fitted curve parameters.
    - The dose-response horizontal axis is expressed as multiples of EC50.
    - The curves are not raw experimental concentration measurements.

    **Statistical reporting:**

    - Raw p-values are unadjusted.
    - Gene-adjusted p-values account for multiple comparisons
      within the relevant gene analysis.
    - Global-adjusted p-values account for the global correction
      used in the original analysis.
    - RÂ² robustness analysis examines associations under
      different response-quality thresholds.

    **Limitations:**

    - Cell-line findings do not establish clinical efficacy.
    - A mutation flag of 0 represents no mutation recorded in the
      supplied dataset; it should not automatically be interpreted
      as experimentally confirmed wild type.
    - Small subgroup sizes may affect statistical reliability.
    - Independent experimental and clinical validation is required.
    """)

st.caption(
    "Pancreatic Cancer Drug Sensitivity Explorer | "
    "Research demonstration, not a clinical decision-support system."
)
