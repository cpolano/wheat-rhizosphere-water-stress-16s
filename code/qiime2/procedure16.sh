#!/bin/bash

savedir="16S Qiime2"
classpath="/mnt/d/qiime2/classifiers/"
# SOP adapted from:
# https://docs.qiime2.org/2022.2/tutorials/moving-pictures/



if [ "$1" == "a" ] ; then
  echo "Importing FASTQ files..."
  # Import parameters for IonTorrent amplicons from:
  # https://github.com/merckey/microbiome_helper/wiki/IonTorrent-Amplicon-SOP-v1-%28qiime2%29
  
  qiime tools import \
    --type 'SampleData[SequencesWithQuality]' \
    --input-path ../manifest16.tsv \
    --input-format SingleEndFastqManifestPhred33V2 \
    --output-path demux.qza
  
  qiime quality-filter q-score \
     --i-demux demux.qza \
     --o-filter-stats filt_stats.qza \
     --o-filtered-sequences reads_trimmed_filt.qza
  
  qiime demux summarize \
    --i-data reads_trimmed_filt.qza \
    --o-visualization reads_trimmed_filt.qzv
  
  # qiime tools view reads_trimmed_filt.qzv
fi

if [ "$1" == "b" ] ; then
  read -p "Press enter to continue"
  echo "Sequence quality control & feature table construction..."

  qiime dada2 denoise-single \
    --i-demultiplexed-seqs reads_trimmed_filt.qza \
    --p-trunc-len 300 \
    --p-trim-left  15 \
    --p-max-ee      3 \
    --p-n-threads   4 \
    --output-dir 1_dada_denoise


  mkdir 1_dada_denoise 2_feature_data 3_phylogenetic_tree
  mkdir 5_alpha_diversity 6_PERMANOVA 7_PCoA 
  mkdir 8_alpha_rarefaction 10_ANCOM


  read -p "Press enter to continue"
  echo "FeatureTable and FeatureData summaries..."

  qiime feature-table summarize \
    --i-table         1_dada_denoise/table.qza \
    --o-visualization 2_feature_data/table.qzv

  qiime tools export \
    --input-path  1_dada_denoise/denoising_stats.qza \
    --output-path 2_feature_data

  mv 2_feature_data/stats.tsv                     2_feature_data/dada2_stats.tsv
  mv 1_dada_denoise/representative_sequences.qza 1_dada_denoise/rep-seqs.qza

  qiime feature-table tabulate-seqs \
    --i-data          1_dada_denoise/rep-seqs.qza \
    --o-visualization 1_dada_denoise/rep-seqs.qzv



  read -p "Press enter to continue"
  echo "Generate a tree for phylogenetic diversity analyses..."

  qiime phylogeny align-to-tree-mafft-fasttree \
    --i-sequences        1_dada_denoise/rep-seqs.qza \
    --o-alignment        3_phylogenetic_tree/aligned-rep-seqs.qza \
    --o-masked-alignment 3_phylogenetic_tree/masked-aligned-rep-seqs.qza \
    --o-tree             3_phylogenetic_tree/unrooted-tree.qza \
    --o-rooted-tree      3_phylogenetic_tree/rooted-tree.qza

fi

if [ "$1" == "c" ] ; then

  read -p "Press enter to continue"
  echo "Alpha and beta diversity core metrics..."

  qiime diversity core-metrics-phylogenetic \
    --i-phylogeny      3_phylogenetic_tree/rooted-tree.qza \
    --i-table          1_dada_denoise/table.qza \
    --p-sampling-depth 1000 \
    --m-metadata-file  FHB.16s.mapping.tsv \
    --output-dir       4_diversity_core_metrics
    


  read -p "Press enter to continue"
  echo "Richness and evenness metrics..."

  qiime diversity alpha-group-significance \
    --i-alpha-diversity 4_diversity_core_metrics/faith_pd_vector.qza \
    --m-metadata-file   FHB.16s.mapping.tsv \
    --o-visualization   5_alpha_diversity/faith-pd-group-significance.qzv

  qiime diversity alpha-group-significance \
    --i-alpha-diversity 4_diversity_core_metrics/evenness_vector.qza \
    --m-metadata-file   FHB.16s.mapping.tsv \
    --o-visualization   5_alpha_diversity/evenness-group-significance.qzv



  read -p "Press enter to continue"
  echo "PERMANOVA..."

  qiime diversity beta-group-significance \
    --i-distance-matrix 4_diversity_core_metrics/unweighted_unifrac_distance_matrix.qza \
    --m-metadata-file   FHB.16s.mapping.tsv \
    --m-metadata-column soil \
    --o-visualization   6_PERMANOVA/unweighted-unifrac-soil-significance.qzv \
    --p-pairwise

  qiime diversity beta-group-significance \
    --i-distance-matrix 4_diversity_core_metrics/unweighted_unifrac_distance_matrix.qza \
    --m-metadata-file   FHB.16s.mapping.tsv \
    --m-metadata-column watering \
    --o-visualization   6_PERMANOVA/unweighted-unifrac-watering-significance.qzv \
    --p-pairwise



  read -p "Press enter to continue"
  echo "Principal Coordinates Analysis..."

  qiime emperor plot \
    --i-pcoa          4_diversity_core_metrics/unweighted_unifrac_pcoa_results.qza \
    --m-metadata-file FHB.16s.mapping.tsv \
    --p-custom-axes   soilP \
    --o-visualization 7_PCoA/unweighted-unifrac-emperor-soil.qzv

  qiime emperor plot \
    --i-pcoa          4_diversity_core_metrics/bray_curtis_pcoa_results.qza \
    --m-metadata-file FHB.16s.mapping.tsv \
    --p-custom-axes   watering \
    --o-visualization 7_PCoA/bray-curtis-emperor-watering.qzv



  read -p "Press enter to continue"
  echo "Alpha rarefaction plotting..."

  qiime diversity alpha-rarefaction \
    --i-table         1_dada_denoise/table.qza \
    --i-phylogeny     3_phylogenetic_tree/rooted-tree.qza \
    --p-max-depth     4000 \
    --m-metadata-file FHB.16s.mapping.tsv \
    --o-visualization 8_alpha_rarefaction/alpha-rarefaction.qzv



  read -p "Press enter to continue"

fi

echo "Taxonomic analysis..."

qiime feature-classifier classify-consensus-vsearch \
  --i-reference-reads    "$classpath/silva-138.1-ssu-nr99-seqs.qza" \
  --i-reference-taxonomy "$classpath/silva-138.1-ssu-nr99-tax.qza" \
  --i-query              1_dada_denoise/rep-seqs.qza \
  --output-dir           9_taxonomy \
  --p-threads            2

#qiime feature-classifier   classify-sklearn \
#  --i-classifier           "$classpath/silva-138.1-ssu-nr99-classifier.qza" \
#  --i-reads                1_dada_denoise/rep-seqs.qza \
#  --output-dir             9_taxonomy

qiime metadata tabulate \
  --m-input-file    9_taxonomy/classification.qza \
  --o-visualization 9_taxonomy/classification.qzv

qiime taxa barplot \
  --i-table         1_dada_denoise/table.qza \
  --i-taxonomy      9_taxonomy/classification.qza \
  --m-metadata-file FHB.16s.mapping.tsv \
  --o-visualization 9_taxonomy/taxa-bar-plots.qzv


if [ "$1" == "ancom" ] ; then
  read -p "Press enter to continue"
  echo "Differential abundance testing with ANCOM..."
  
  qiime composition add-pseudocount \
    --i-table             1_dada_denoise/table.qza \
    --o-composition-table 10_ANCOM/comp-table.qza
  
  qiime composition ancom \
    --i-table           10_ANCOM/comp-table.qza \
    --m-metadata-file   FHB.16s.mapping.tsv \
    --m-metadata-column "inoculation" \
    --o-visualization   10_ANCOM/ancom-inoculation.qzv
  
  
  qiime taxa collapse \
    --i-table           1_dada_denoise/table.qza \
    --i-taxonomy        9_taxonomy/classification.qza \
    --p-level           6 \
    --o-collapsed-table 10_ANCOM/table-l6.qza
    
  qiime composition add-pseudocount \
    --i-table             10_ANCOM/table-l6.qza \
    --o-composition-table 10_ANCOM/comp-table-l6.qza
  
  qiime composition ancom \
    --i-table           10_ANCOM/comp-table-l6.qza \
    --m-metadata-file   FHB.16s.mapping.tsv \
    --m-metadata-column "soil" \
    --o-visualization   10_ANCOM/l6-ancom-soil.qzv
fi


read -p "Press enter to continue"
echo "Data conversions..."

qiime taxa collapse \
  --i-table    1_dada_denoise/table.qza \
  --i-taxonomy 9_taxonomy/classification.qza \
  --p-level    6 \
  --output-dir 11_conversions

qiime tools export --input-path 1_dada_denoise/table.qza --output-path 11_conversions

biom convert -i 11_conversions/feature-table.biom \
  -o 11_conversions/table.csv --to-tsv

qiime tools export --input-path 3_phylogenetic_tree/unrooted-tree.qza \
  --output-path 11_conversions

mv 11_conversions/tree.nwk 11_conversions/tree.unrooted.nwk

qiime tools export --input-path 3_phylogenetic_tree/rooted-tree.qza \
  --output-path 11_conversions

mv 11_conversions/tree.nwk 11_conversions/tree.rooted.nwk

qiime tools export --input-path 1_dada_denoise/table.qza \
  --output-path 11_conversions

qiime tools export --input-path 9_taxonomy/classification.qza \
  --output-path 11_conversions
