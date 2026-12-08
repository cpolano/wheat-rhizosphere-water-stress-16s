# Wheat rhizosphere bacteria under alternating water stress: 16S data and code

Data and code accompanying Polano et al. (manuscript under revision, *Frontiers in Microbiology*): 16S rRNA gene
profiling of the rhizosphere of wheat grown in three soils (A, B, C) in *Fusarium graminearum*-inoculated pots under
30 different alternating watering regimes, plus the three starting soils, and nanopore metagenomes of the starting soils.

## Experimental design in brief
3 soils × 3 inoculations (F, T, FT) × 30 watering series = 270 pots (*F. graminearum* ITEM124, *T. gamsii* T6085), one pot per combination.
**Only the F pots (30 series × 3 soils = 90 samples, named `Af01`…`Cf30`) and the three starting soils (`A0`, `B0`, `C0`) were
sequenced (93 samples).** There was no uninoculated control; `A0/B0/C0` are baseline soils sampled before planting and inoculation.
Sample `Af07` = soil A, *Fusarium* pot, watering series 7 (column `A07` in `watering_schedule.tsv`).

## Contents
| Path | Description |
|---|---|
| `data/metadata/sample_metadata.tsv` | One row per sequenced sample: soil, inoculation, watering series, read counts at each DADA2 step, extraction kit and date, SRA accessions |
| `data/metadata/watering_schedule.tsv` | Watering (1 = watered, 0 = not watered) per day for each of the 30 series in each soil |
| `data/metadata/random_watering_series_10000_classified.tsv`, `watering_series_selected.tsv` | The 10,000 random series with their stress classes, and the 30 series used |
| `data/metadata/climate.tsv` | Greenhouse temperature (°C) and relative humidity (%) |
| `data/16S/asv_table_taxonomy_silva.tsv` | ASV count table (93 samples) with SILVA 138.1 taxonomy and vsearch consensus support; `#OTU ID` = short ID, `QIIME2 ID` = DADA2 feature hash |
| `data/16S/asv_table_taxonomy_ncbi.tsv` | The same counts with taxonomy converted to NCBI nomenclature (input of the Rhea normalization and of the analyses) |
| `data/16S/silva_to_ncbi_mapping.tsv` | Every SILVA taxonomy string in the data with the NCBI string it was converted to, and the number of ASVs |
| `data/16S/tree_rooted.nwk`, `dada2_stats.tsv` | Rooted FastTree tree (short IDs); DADA2 read tracking per sample |
| `data/16S/binned_tables/` | Order- and class-level tables (% of normalized reads): `orders_percent_all_samples.csv`, `classes_percent_all_samples.csv` (taxon × sample, incl. A0/B0/C0), and the per-soil tables `order_A_table.csv` … `class_C_table.csv` (30 pots of one soil, tab-separated) used by the R scripts |
| `data/nanopore_qc/` | FastQC reports of the nanopore reads of A0, B0 and C0, and `seqkit stats` of the soil A0 assembly (ERR12507125) |
| `data/figures_krona/` | Krona charts of the taxonomic origin of the biosynthetic gene clusters detected by antiSMASH (soils A, B, C) |
| `code/qiime2/procedure16.sh` | QIIME2 workflow (import, q-score, DADA2, tree, vsearch taxonomy) |
| `code/helpers/` | Convert QIIME2 outputs into Rhea input (short IDs, 7-rank taxonomy) and relabel the tree |
| `code/taxonomy_conversion/` | Scripts and notes for the SILVA→NCBI conversion (see its README for caveats) |
| `code/rhea/*.R` | Rhea (Lagkouvardos et al., 2017) scripts as run: normalization, alpha and beta diversity, taxonomic binning |
| `code/diversity_figures/` | R scripts for the alpha-diversity (Shannon, Figure 6) and beta-diversity (Bray–Curtis PCoA, Figure 7) figures at order and class level |
| `code/neural_network/` | R scripts of the neural network (Figure 11): `NNFus-V4-recursiveForNeurons.R` (choice of hidden units), `NNFus-V4-single.R` (training and test), `NNFus-V4-print.R` (plots) |
| `code/watering_design/` | Generation of the 10,000 random watering series and their classification into classes A–J |
| `code/analysis/` | Python scripts for the tests reported in the paper (see below); results in `results/` |

## Pipeline
1. `procedure16.sh` (QIIME2 2022.2; q-score filter with default parameters, then one DADA2 run on all samples: trim-left 15, trunc-len 300, max-ee 3) → ASV table, representative sequences, tree, SILVA 138.1 taxonomy.
2. `otutable.py` and `QIIME2-Rhea-ID-parser.pl` → `OTUtable.tsv` (here `asv_table_taxonomy_silva.tsv`) and tree with short IDs.
3. SILVA→NCBI taxonomy conversion (`code/taxonomy_conversion/`, counts unchanged) → `asv_table_taxonomy_ncbi.tsv`.
4. Rhea: `Normalization.R` (scaling to the smallest library, 6,177 reads; no rarefaction), `Alpha-Diversity.R`, `Beta-Diversity.R` (generalized UniFrac, α = 0.5), `Taxonomic-Binning.R` → order- and class-level tables.

## Analyses in the paper (`code/analysis/`, run from any directory with Python 3, numpy, pandas, scipy)
| Script | Output | Paper |
|---|---|---|
| `soil_tests.py` | `results/soil_alpha_tests.csv` (Shannon by soil; PERMANOVA and dispersion tests printed) | Figure 6, soil effect |
| `rare110.py` | `results/soil_alpha_tests_rarefied110.csv` (order and class Shannon on 200 subsamples of 110 counts) | Figure 6 |
| `within_soil.py` | `results/within_soil_regime_tests.csv` (PERMANOVA by watering class and Mantel-type tests within each soil) | Results, watering regime |
| `depth_check.py` | printed: Shannon vs library size, ASV-level Shannon after subsampling to 6,177 reads, soil effect adjusted for library size | Results, diversity |

These four scripts were run on the files in this archive and reproduce the files in `results/`.

## Neural network
`NNFus-V4-single.R` trains, for each soil and taxonomic level (order, class), one feed-forward network (R package `neuralnet`, two hidden layers of 15 units, logistic output)
with all taxa as outputs. Inputs are the 36-event watering sequence or a cumulative stress function; 21 randomly chosen pots are used for training and 9 for testing; correlation,
regression p-value and mean absolute error of predicted against observed abundance are computed on the test pots (Figure 11).

## Not included
16S reads are in the NCBI SRA (BioProject `PRJNA1568354`). Nanopore reads and the assembly of starting soil A0 are in the ENA study PRJEB71855 (assembly ERZ23476923, run ERR12507125). MGnify analysis is study MGYS00006604.

## How to cite
See `CITATION.cff`. The taxonomy lookup adapts code by Zhao (2025; see `code/taxonomy_conversion/README.md`). Please also cite Rhea (Lagkouvardos et al., 2017, PeerJ 5:e2836, https://doi.org/10.7717/peerj.2836) and QIIME 2.

## Licence
Code: MIT. Data and metadata: CC BY 4.0.

## Notes
- `data/metadata/watering_schedule.tsv` lists the waterings given (1) or skipped (0).
- `sample_metadata.tsv`, column `dada2_filtered_reads`: reads passing the DADA2 filtering step (maximum expected errors 3, truncation at 300 bp).
