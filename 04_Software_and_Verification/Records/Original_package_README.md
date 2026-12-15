# Reproducibility guide

Start with [Tables S1–S5](../Supplementary_Tables_S1-S5.xlsx) for the reported results and [Supplementary Data 1](../Supplementary_Data_1.xlsx) for the records behind them. Select a sheet on either **Contents** page. Keep both workbooks and this folder beside the [manuscript](../Manuscript_MRSA_ST22_ST239.docx) and the [Word supplement](../Supplementary_Methods_and_Results.docx) so the links work.

## Where to find a result

The links in the first column open the full-precision source tables. Rows and columns follow the workbook order. The workbook uses descriptive headings.

| Source | One row represents | Reading the result |
|---|---|---|
| [D1 · SNP distances](02_Figure_Source_Data/Figure_1/pairwise_callable_snp_distances.tsv) | One within-lineage pair | The same assembly can occur in many pairs. These are the primary distances, not the regional ones. |
| [D2 · Year coverage](02_Figure_Source_Data/Figure_1/PH01_project_year_counts.tsv) | One BioProject and year under one date definition | Filter by date basis first. Original and curated records overlap. See the [date ledger](02_Figure_Source_Data/Figure_1/PH01_date_classification.tsv) and [eligibility summary](02_Figure_Source_Data/Figure_1/PH01_project_year_support.tsv). |
| [D3 · Fixed-size draws](02_Figure_Source_Data/Figure_1/PH02_fixed10_summary.tsv) | One of two sampling rules | These are the diamonds in Fig. 1c (PH02). The earlier exclusion result in Table S2 used a different seed. Percentiles describe the [draws](02_Figure_Source_Data/Figure_1/PH02_fixed10_draws.tsv.gz), not population uncertainty. |
| [D4 · Tree membership](02_Figure_Source_Data/Figure_2/Figure2_comparison_manifest.tsv) | One tip in a Fig. 2 panel | The regional and global comparisons share 99 Malaysian and 49 other assemblies. The [display key](02_Figure_Source_Data/Figure_2/Tip_display_key.tsv) distinguishes geographical labels from selection groups. |
| [D5 · Nearest neighbours](03_Statistical_Supporting_Data/Regional/malaysian_sea_nearest_neighbours.tsv) | One Malaysian assembly | Read D–F for all candidates, G–I for other BioProjects and J–K for other countries. The first two comparisons count all ties. The resampled results are in Table S2. |
| [D6 · Non-core counts](02_Figure_Source_Data/Figure_3/aggregate_counts.tsv) | One comparison, frequency class and project-support category | Use the means for Fig. 3b–d. Fig. 3a shows medians. The categories stay fixed across omissions. See the [assembly-quality checks](02_Figure_Source_Data/Figure_3/n50_diagnostics.tsv). |
| [D7 · Pairwise identity](03_Statistical_Supporting_Data/Modules_and_identity/beta_lactamase_pairwise_identity.tsv) | One pair of recovered intervals | These are fractions. Table S5 column H instead reports identity to a reference. See the separate [window summary](03_Statistical_Supporting_Data/Modules_and_identity/priority_locus_synteny_summary.tsv). |

## Checks and limitations

- **Lineage summary.** The [earlier reconstruction](04_Software_and_Verification/Records/distance_validation.tsv) matched 2,863 pairwise counts, not the entire ST239 alignment. See [callability](03_Statistical_Supporting_Data/Diversity/lineage_callability_summary.tsv) and the [tree and alignment summary](03_Statistical_Supporting_Data/Diversity/expanded_phylogeny_summary.tsv). The [cohort flow](04_Software_and_Verification/Records/cohort_flow_summary.tsv) includes a historical count of 387 typing calls without the complete supporting table.
- **Sampling checks.** Table S2 distinguishes [matched draws](03_Statistical_Supporting_Data/Diversity/Table_2_source_matched_resampling.tsv), [UKM subsets](03_Statistical_Supporting_Data/Diversity/Table_2_source_UKM_sensitivity.tsv), [project caps](02_Figure_Source_Data/Figure_1/bioproject_diversity_sensitivity.tsv) and [component checks](02_Figure_Source_Data/Figure_1/cluster_aware_diversity_sensitivity_recomputed.tsv). Its legacy sources S07 and S09 correspond to D1 and the [repertoire summary](03_Statistical_Supporting_Data/Diversity/cluster_aware_gene_count_summary.tsv), respectively.
- **Regional metadata.** [Group counts](03_Statistical_Supporting_Data/Regional/country_lineage_summary.tsv), [project contributions](03_Statistical_Supporting_Data/Regional/project_contributions.tsv), [omissions](03_Statistical_Supporting_Data/Regional/omission_summary.tsv) and [counts by group](03_Statistical_Supporting_Data/Regional/omission_by_cell.tsv) describe archive coverage, not verified recruiting sites. [Regional dates](03_Statistical_Supporting_Data/Regional/collection_date_availability.tsv) are separate from D2. The [field inventory](03_Statistical_Supporting_Data/Regional/documentation_availability.tsv) describes documentation, not per-assembly completeness. See also [regional clade counts](03_Statistical_Supporting_Data/Regional/supported_sea_clades.tsv).

## Figure files

| Figure | R script and recorded session | Source files and limits |
|---|---|---|
| [1](../Fig1_Sampling_Sensitivity.tiff) | [Script](01_Figure_Scripts/render_Figure1.R) and [session](04_Software_and_Verification/R_sessions/Figure1_R_session.txt) | [Sampling and coverage](02_Figure_Source_Data/Figure_1/), including [panel a–b data](02_Figure_Source_Data/Figure_1/Fig2_display_distances.tsv) and the [drawing helper](02_Figure_Source_Data/Figure_1/render_figure_1_preview.R). The original check also requires an earlier PNG proof, not included. |
| [2](../Fig2_Regional_Global_Phylogenies.tiff) | [Script](01_Figure_Scripts/render_Figure2.R) and [session](04_Software_and_Verification/R_sessions/Figure2_R_session.txt) | [Trees and labels](02_Figure_Source_Data/Figure_2/), including D4. The original check also requires the archived geographic metadata file, not included. |
| [3](../Fig3_Accessory_Counts.tiff) | [Script](01_Figure_Scripts/render_Figure3.R) and [session](04_Software_and_Verification/R_sessions/Figure3_R_session.txt) | [Counts and checks](02_Figure_Source_Data/Figure_3/), including D6 and the [source ledger](02_Figure_Source_Data/Figure_3/evidence_ledger.tsv). |
| [4](../Fig4_Malaysian_Trees_and_Modules.tiff) | [Script](01_Figure_Scripts/render_Figure4.R) and [session](04_Software_and_Verification/R_sessions/Figure4_R_session.txt) | [Malaysian trees and module fractions](02_Figure_Source_Data/Figure_4/). The filenames refer to former Figures S1 and 3. Use the tip indices in Table S1 and fractions in S5. |

## Technical records

[Supporting statistics](03_Statistical_Supporting_Data/) include the [regional records](03_Statistical_Supporting_Data/Regional/) and [sensitivity checks](03_Statistical_Supporting_Data/Diversity/). The [verification script](04_Software_and_Verification/Checks/verify_retained_results.py) uses retained inputs and the two adjacent source modules. The original verification environment was macOS with Python 3.13.13 and openpyxl 3.1.5. Only the file locations in this script and the Figure 1 script have changed. Earlier paths in the [claim-to-run record](04_Software_and_Verification/Records/claim_to_run.tsv) describe the original archive.

The package contains selected outputs, not the complete upstream workflows. Packaging checks cover file integrity, not independent replication. The [file manifest](04_Software_and_Verification/Artifact_Manifest.tsv) lists paths relative to the manuscript folder, file sizes and SHA-256 checksums.
