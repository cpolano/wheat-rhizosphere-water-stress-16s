# SILVA → NCBI taxonomy conversion

The QIIME2/vsearch classification uses SILVA 138.1 names. These were converted to NCBI Taxonomy nomenclature
(e.g. Firmicutes → Bacillota, Proteobacteria → Pseudomonadota) in these steps:

1. The taxonomy column of `FHB.16s.merged.table.taxa.tsv` was extracted, sorted and de-duplicated → `otu_table.unique.tsv`
   (to minimise the number of Entrez calls).
2. `taxa_replace_entrez.py` (needs `get_taxonomy_lineage.py`) looks up the NCBI equivalent of each entry of
   `otu_table.unique.tsv` through Entrez (if the genus is not found it tries the family, and so on) → `otu_table.unique.ncbi.csv`.
3. `taxa_corrections.sh` removes intermediate levels and informal groups (original output kept as `otu_table.unique.ncbi_orig.csv`).
4. (manual) The 2nd column of `otu_table.unique.ncbi.csv` was removed (this replaces kingdom names such as "Pseudomonadati" with the more general "Bacteria") and the header line
   `Kingdom;Phylum;Class;Order;Family;Genus` was added so the file has the same number of lines as `otu_table.unique.tsv`.
5. `taxa_merge_tables.py` generates `taxa_merge_tables.sh`, which turns the two unique tables into a series of `sed` commands.
6. `taxa_merge_tables.sh` copies `FHB.16s.merged.table.taxa.tsv` to `FHB.16s.merged.table.ncbi.tsv` and replaces all taxonomies.
7. Krona charts: last column of the NCBI table → `taxonomy_ncbi.tsv`, `;` converted to tab, then `ktImportText taxonomy_ncbi.tsv -o taxonomy_ncbi.html`.

## Notes and caveats
- The Entrez lookup was run in December 2025. Entrez is a live database, so results depend on the retrieval date.
- `get_taxonomy_lineage.py` and the lookup loop in `taxa_replace_entrez.py` are adapted from Zhao, X. (2025), *Retrieving Full Taxonomy Lineage from NCBI with Python*, https://davidzhao1015.github.io/blog/2025/retrieve-tax-lineage-API/ (the page invites reuse and adaptation and names no licence).
- Some manual corrections may have been applied to the script output besides those listed above; the original intermediate files do not reproduce the final table, which is why the mapping table is the authoritative record. The script takes the first taxonomy ID returned for a name, so homonyms are possible.
- Entries not found in NCBI keep their SILVA names. The family rank is blank for about half of the ASVs in the final table.
- **The authoritative record of the conversion is `data/16S/silva_to_ncbi_mapping.tsv`**, the SILVA string → NCBI string mapping read directly from the final tables.
