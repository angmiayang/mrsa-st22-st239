# Sampling and genomic diversity of MRSA ST22 and ST239 in Malaysia

[![Code: MIT](https://img.shields.io/badge/code-MIT-blue.svg)](LICENSE)
[![Data: CC BY 4.0](https://img.shields.io/badge/data-CC%20BY%204.0-lightgrey.svg)](LICENSE)
![R 4.6](https://img.shields.io/badge/R-4.6-276DC3.svg)
![Python 3.13](https://img.shields.io/badge/Python-3.13-3776AB.svg)

Source data, figure scripts and verification records for the manuscript
**"Sampling and genomic diversity of MRSA ST22 and ST239 in Malaysia: comparisons with Singapore and Thailand"**.

The study examines how uneven sampling across BioProjects affects comparisons of genomic diversity between methicillin-resistant *Staphylococcus aureus* sequence types 22 and 239, using 99 Malaysian assemblies from 29 BioProjects and regional comparisons with Singapore and Thailand. All genomes are public; accessions are given in the source tables.

<p align="center">
  <img src="figures/Fig2_Regional_Global_Phylogenies.png" width="85%" alt="Figure 2: regional and global phylogenies">
</p>

## Contents

| Folder | What it holds |
|---|---|
| [`01_Figure_Scripts/`](01_Figure_Scripts/) | R scripts that draw Figures 1–4 from the source tables |
| [`02_Figure_Source_Data/`](02_Figure_Source_Data/) | Full-precision tables behind each figure |
| [`03_Statistical_Supporting_Data/`](03_Statistical_Supporting_Data/) | Diversity, regional and module/identity results, including sensitivity analyses |
| [`04_Software_and_Verification/`](04_Software_and_Verification/) | Verification script, recorded R sessions, claim-to-run records and the file manifest |
| [`figures/`](figures/) | PNG previews of the four figures |

## Quick start

**Verify the retained results** (Python 3.13 with `openpyxl`):

```bash
cd 04_Software_and_Verification/Checks
python3 verify_retained_results.py
```

Expected output:

```
PASS PH01 and PH02: 99 Malaysian assemblies, 2,863 verified pair counts, 20,000 replayed draws.
PASS regional A, B (frozen dates), C: six country–lineage groups and all 34 whole-project omissions.
```

**Redraw a figure** (R 4.6 with `ragg`, `png`, `digest`, `jsonlite`, `systemfonts` and the Arial font). Each script checks its inputs' checksums and writes to a new output folder:

```bash
Rscript --vanilla 01_Figure_Scripts/render_Figure3.R 02_Figure_Source_Data/Figure_3 out_fig3
Rscript --vanilla 01_Figure_Scripts/render_Figure4.R 02_Figure_Source_Data/Figure_4 out_fig4
```

Figures 1 and 2 also need files that are not in this repository (an earlier PNG proof and the archived geographic metadata). Their source tables are included, so their values can still be checked.

## Where to find a result

The links in the first column open the full-precision source tables. Rows and columns follow the order of the supplementary workbooks.

| Source | One row represents | Reading the result |
|---|---|---|
| [D1 · SNP distances](02_Figure_Source_Data/Figure_1/pairwise_callable_snp_distances.tsv) | One within-lineage pair | The same assembly can occur in many pairs. These are the primary distances, not the regional ones. |
| [D2 · Year coverage](02_Figure_Source_Data/Figure_1/PH01_project_year_counts.tsv) | One BioProject and year under one date definition | Filter by date basis first. Original and curated records overlap. See the [date ledger](02_Figure_Source_Data/Figure_1/PH01_date_classification.tsv) and [eligibility summary](02_Figure_Source_Data/Figure_1/PH01_project_year_support.tsv). |
| [D3 · Fixed-size draws](02_Figure_Source_Data/Figure_1/PH02_fixed10_summary.tsv) | One of two sampling rules | These are the diamonds in Fig. 1c (PH02). The earlier exclusion result in Table S2 used a different seed. Percentiles describe the [draws](02_Figure_Source_Data/Figure_1/PH02_fixed10_draws.tsv.gz), not population uncertainty. |
| [D4 · Tree membership](02_Figure_Source_Data/Figure_2/Figure2_comparison_manifest.tsv) | One tip in a Fig. 2 panel | The regional and global comparisons share 99 Malaysian and 49 other assemblies. The [display key](02_Figure_Source_Data/Figure_2/Tip_display_key.tsv) distinguishes geographical labels from selection groups. |
| [D5 · Nearest neighbours](03_Statistical_Supporting_Data/Regional/malaysian_sea_nearest_neighbours.tsv) | One Malaysian assembly | Read D–F for all candidates, G–I for other BioProjects and J–K for other countries. The first two comparisons count all ties. The resampled results are in Table S2. |
| [D6 · Non-core counts](02_Figure_Source_Data/Figure_3/aggregate_counts.tsv) | One comparison, frequency class and project-support category | Use the means for Fig. 3b–d. Fig. 3a shows medians. The categories stay fixed across omissions. See the [assembly-quality checks](02_Figure_Source_Data/Figure_3/n50_diagnostics.tsv). |
| [D7 · Pairwise identity](03_Statistical_Supporting_Data/Modules_and_identity/beta_lactamase_pairwise_identity.tsv) | One pair of recovered intervals | These are fractions. Table S5 column H instead reports identity to a reference. See the separate [window summary](03_Statistical_Supporting_Data/Modules_and_identity/priority_locus_synteny_summary.tsv). |

## Figures

| Figure | R script and recorded session | Source files and limits |
|---|---|---|
| [1 · Sampling sensitivity](figures/Fig1_Sampling_Sensitivity.png) | [Script](01_Figure_Scripts/render_Figure1.R) and [session](04_Software_and_Verification/R_sessions/Figure1_R_session.txt) | [Sampling and coverage](02_Figure_Source_Data/Figure_1/), including [panel a–b data](02_Figure_Source_Data/Figure_1/Fig2_display_distances.tsv) and the [drawing helper](02_Figure_Source_Data/Figure_1/render_figure_1_preview.R). The original check also requires an earlier PNG proof, not included. |
| [2 · Regional and global phylogenies](figures/Fig2_Regional_Global_Phylogenies.png) | [Script](01_Figure_Scripts/render_Figure2.R) and [session](04_Software_and_Verification/R_sessions/Figure2_R_session.txt) | [Trees and labels](02_Figure_Source_Data/Figure_2/), including D4. The original check also requires the archived geographic metadata file, not included. |
| [3 · Accessory counts](figures/Fig3_Accessory_Counts.png) | [Script](01_Figure_Scripts/render_Figure3.R) and [session](04_Software_and_Verification/R_sessions/Figure3_R_session.txt) | [Counts and checks](02_Figure_Source_Data/Figure_3/), including D6 and the [source ledger](02_Figure_Source_Data/Figure_3/evidence_ledger.tsv). |
| [4 · Malaysian trees and modules](figures/Fig4_Malaysian_Trees_and_Modules.png) | [Script](01_Figure_Scripts/render_Figure4.R) and [session](04_Software_and_Verification/R_sessions/Figure4_R_session.txt) | [Malaysian trees and module fractions](02_Figure_Source_Data/Figure_4/). The filenames refer to former Figures S1 and 3. Use the tip indices in Table S1 and fractions in S5. |

## Checks and limitations

- **Lineage summary.** The [earlier reconstruction](04_Software_and_Verification/Records/distance_validation.tsv) matched 2,863 pairwise counts, not the entire ST239 alignment. See [callability](03_Statistical_Supporting_Data/Diversity/lineage_callability_summary.tsv) and the [tree and alignment summary](03_Statistical_Supporting_Data/Diversity/expanded_phylogeny_summary.tsv). The [cohort flow](04_Software_and_Verification/Records/cohort_flow_summary.tsv) includes a historical count of 387 typing calls without the complete supporting table.
- **Sampling checks.** Table S2 distinguishes [matched draws](03_Statistical_Supporting_Data/Diversity/Table_2_source_matched_resampling.tsv), [UKM subsets](03_Statistical_Supporting_Data/Diversity/Table_2_source_UKM_sensitivity.tsv), [project caps](02_Figure_Source_Data/Figure_1/bioproject_diversity_sensitivity.tsv) and [component checks](02_Figure_Source_Data/Figure_1/cluster_aware_diversity_sensitivity_recomputed.tsv). Its legacy sources S07 and S09 correspond to D1 and the [repertoire summary](03_Statistical_Supporting_Data/Diversity/cluster_aware_gene_count_summary.tsv), respectively.
- **Regional metadata.** [Group counts](03_Statistical_Supporting_Data/Regional/country_lineage_summary.tsv), [project contributions](03_Statistical_Supporting_Data/Regional/project_contributions.tsv), [omissions](03_Statistical_Supporting_Data/Regional/omission_summary.tsv) and [counts by group](03_Statistical_Supporting_Data/Regional/omission_by_cell.tsv) describe archive coverage, not verified recruiting sites. [Regional dates](03_Statistical_Supporting_Data/Regional/collection_date_availability.tsv) are separate from D2. The [field inventory](03_Statistical_Supporting_Data/Regional/documentation_availability.tsv) describes documentation, not per-assembly completeness. See also [regional clade counts](03_Statistical_Supporting_Data/Regional/supported_sea_clades.tsv).
- **Scope.** The repository contains selected outputs, not the complete upstream workflows. Packaging checks cover file integrity, not independent replication.

## Technical records

[Supporting statistics](03_Statistical_Supporting_Data/) include the [regional records](03_Statistical_Supporting_Data/Regional/) and [sensitivity checks](03_Statistical_Supporting_Data/Diversity/). The [verification script](04_Software_and_Verification/Checks/verify_retained_results.py) uses retained inputs and the two adjacent source modules. The original verification environment was macOS with Python 3.13.13 and openpyxl 3.1.5. Earlier paths in the [claim-to-run record](04_Software_and_Verification/Records/claim_to_run.tsv) describe the original archive.

The [file manifest](04_Software_and_Verification/Artifact_Manifest.tsv) lists SHA-256 checksums for the full collaborator package. Its paths are relative to the manuscript folder, so it also lists the manuscript, workbooks and TIFF figures, which are not in this repository. The package's original guide is kept unchanged as [Original_package_README.md](04_Software_and_Verification/Records/Original_package_README.md) and matches its manifest checksum.

## Citation

If you use these data or scripts, please cite the article (manuscript under review; the full citation will be added on publication). See [`CITATION.cff`](CITATION.cff).

## Contact

Dr Mia Yang Ang, Sunway University, Malaysia. Please use [GitHub Issues](../../issues) for questions about the data or code.

## Licence

Code (`.R`, `.py`) is released under the [MIT License](LICENSE). Data tables and figures are released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
