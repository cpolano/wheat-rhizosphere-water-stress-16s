#!/usr/bin/python3
# -*- coding: utf-8 -*-
import pandas as pd

with open('otu_table.unique.tsv') as text_file:
    silventries = text_file.readlines()

with open('otu_table.unique.ncbi.csv') as text_file:
    ncbientries = text_file.readlines()

taxatable = pd.DataFrame({'Silva':silventries})
taxatable['NCBI'] = ncbientries

taxatable['A'] = ' ; sed -i -e "s/'
taxatable['B'] = '/'
taxatable['C'] = '/g" ${CONVFILE}'

taxatable.insert(0, 'A', taxatable.pop('A'))
taxatable.insert(2, 'B', taxatable.pop('B'))

taxatable = taxatable.replace(r'\n','', regex=True)
taxatable.reset_index()

with open('taxa_merge_tables.sh', 'w') as taxabash:
    taxabash.write('#!/bin/bash\nORIGFILE="FHB.16s.merged.table.taxa.tsv"\nCONVFILE="FHB.16s.merged.table.ncbi.tsv"\ncp ${ORIGFILE} ${CONVFILE}\n\n')
    for index, row in taxatable.iterrows():
        row['Silva'].replace("/", "\\/")
        row['NCBI'].replace("/", "\\/")
        taxabash.write('echo ' + str(index) + row['A'] + row['Silva'] + row['B'] + row['NCBI'] + row['C'] + '\n')

#taxatable.to_csv(r'taxa_merge_tables.sh', header=None, index=None, quotechar='', sep='\t', mode='a')


