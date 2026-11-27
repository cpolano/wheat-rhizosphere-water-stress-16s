# Wheat rhizosphere bacteria under alternating water stress: 16S data and code

Data and code accompanying Polano et al. (manuscript under revision, *Frontiers in Microbiology*): 16S rRNA gene
profiling of the rhizosphere of wheat grown in three soils (A, B, C) in *Fusarium graminearum*-inoculated pots under
30 different alternating watering regimes, plus the three starting soils.

> **Status:** archive of the data and code behind the manuscript. Raw reads are in the NCBI SRA (BioProject: `PRJNA1568354`).

## Experimental design in brief
3 soils × 3 inoculations (F, T, FT) × 30 watering series = 270 pots (*F. graminearum* ITEM124, *T. gamsii* T6085).
**Only the F pots (30 series × 3 soils = 90 samples, named `Af01`…`Cf30`) and the three starting soils (`A0`, `B0`, `C0`) were
sequenced (93 samples).** There was no uninoculated control; `A0/B0/C0` are baseline soils sampled before planting and inoculation.
Sample `Af07` = soil A, *Fusarium* pot, watering series 7 (column `A07` in `watering_schedule.tsv`).

## Contents
| Path | Description |
|---|---|
| `data/metadata/sample_metadata.tsv` | One row per sequenced sample: soil, inoculation, watering series, read counts at each DADA2 step, empty columns for extraction kit/date and SRA accessions |
| `data/metadata/watering_schedule.tsv` | Watering (1 = watered, 0 = not watered) per day for each of the 30 series in each soil |
| `data/metadata/climate.tsv` | Greenhouse temperature (°C) and relative humidity (%) |
| `data/16S/asv_table_taxonomy_silva.tsv` | ASV count table (93 samples) with SILVA 138.1 taxonomy and vsearch consensus support; `#OTU ID` = short ID, `QIIME2 ID` = DADA2 feature hash |
| `data/16S/asv_table_taxonomy_ncbi.tsv` | The same counts with taxonomy converted to NCBI nomenclature (input of the Rhea normalization) |
| `data/16S/tree_rooted.nwk` | Rooted FastTree tree, tips named with the short IDs |
| `data/16S/dada2_stats.tsv` | DADA2 read tracking per sample |
| `code/qiime2/procedure16.sh` | QIIME2 workflow (import, q-score, DADA2, tree, vsearch taxonomy) |
| `code/helpers/otutable.py`, `QIIME2-Rhea-ID-parser.pl` | Convert QIIME2 outputs into Rhea input (short IDs, 7-rank taxonomy) and relabel the tree |
| `data/16S/silva_to_ncbi_mapping.tsv` | Every SILVA taxonomy string in the data with the NCBI string it was converted to, and the number of ASVs |
| `code/taxonomy_conversion/` | Scripts and notes for the SILVA→NCBI conversion (see its README for caveats) |
| `code/neural_network/` | Original R scripts: per-taxon stress-function optimisation (`findBestFun-single2.R`), stress–abundance regressions (`printCorrelationGraphs.R`), neural network (`NNFus-V4-*.R`) |
| `code/diversity_figures/` | Original R scripts for the alpha-diversity (Shannon) and beta-diversity (Bray–Curtis PCoA) figures at order and class level |
| `code/reanalysis/`, `data/reanalysis/` | Python scripts and results of the re-analysis done for the revision (permutation test of the stress tuning, pre-specified stress indices, soil tests) |
| `code/rhea/*.R` | Rhea (Lagkouvardos et al., 2017) scripts as run: normalization, alpha and beta diversity, taxonomic binning |

## Pipeline
1. `procedure16.sh` (QIIME2, one DADA2 run on all samples: trim-left 15, trunc-len 300, max-ee 3) → ASV table, representative sequences, tree, SILVA 138.1 taxonomy.
2. `otutable.py` and `QIIME2-Rhea-ID-parser.pl` → `OTUtable.tsv` (here `asv_table_taxonomy_silva.tsv`) and tree with short IDs.
3. SILVA→NCBI taxonomy conversion (`code/taxonomy_conversion/`, counts unchanged) → `asv_table_taxonomy_ncbi.tsv`.
4. Rhea: `Normalization.R` (scaling to the smallest library, 6,177 reads; no rarefaction), `Alpha-Diversity.R`, `Beta-Diversity.R` (generalized UniFrac, α = 0.5), `Taxonomic-Binning.R`.

The scripts contain absolute paths from the original machine (`setwd(...)`, `/mnt/d/...`); edit them before re-running.

## Not included
Raw reads (SRA) and nanopore metagenomes (SRA). The class- and order-level input tables of the R scripts (`order_*_table.csv`, `class_*_table.csv`) are to be added.

## How to cite
See `CITATION.cff`. The taxonomy lookup adapts code by Zhao (2025; see `code/taxonomy_conversion/README.md`). Please also cite Rhea (Lagkouvardos et al., 2017, PeerJ 5:e2836, https://doi.org/10.7717/peerj.2836) and QIIME 2.

## Licence
Code: MIT. Data and metadata: CC BY 4.0. (Confirm with co-authors before publishing.)

## Notes on corrections
- Watering series 18: the recorded schedule had runs of three and four consecutive skipped waterings, but the waterings on days 9, 19 and 61 were given during the trial. `data/metadata/watering_schedule.tsv` contains the corrected schedule; the reanalysis files in `data/reanalysis/` were recomputed with it, except the neural-network cross-validation (`nn_cv/`), which used the uncorrected series 18 (two values of one of 30 series per soil).
- `data/figures_krona/`: Krona charts of the taxonomic origin of antiSMASH clusters (soils A, B, C), without the earlier correlation colouring.
