#!/usr/bin/env python
# -*- coding: utf-8 -*-

## Help section, invoked with the -h argument
import argparse
from argparse import RawTextHelpFormatter

parser = argparse.ArgumentParser(description="""
This script takes two tables from the Fusarium QIIME2 pipeline, table.csv and taxonomy.tsv, and process them to produce a table for further analysis with the Rhea pipeline, a combined OTU and taxonomy table with both the alfanumeric IDs from DADA, a shorter version with "OTU_1", "OTU_2", etc., and the taxonomy riformatted as needed by Rhea.
""", formatter_class=RawTextHelpFormatter)

parser.add_argument('-c', '--nocleanup', action='store_false', help="don't clean up taxon names, leave the taxon prefixes")
args = parser.parse_args()


## Check if the files are there
import sys, os.path
otutable = './table.csv'
taxonomy = './taxonomy.tsv'
file1 = os.path.isfile(otutable)
file2 = os.path.isfile(taxonomy)
if (file1 == False) and (file2 == True):
    sys.exit("'table.csv' not found. Make sure this script is in the same folder as 'table.csv' and 'taxonomy.tsv'.")
elif (file1 == True) and (file2 == False):
    sys.exit("'taxonomy.tsv' not found. Make sure this script is in the same folder as 'table.csv' and 'taxonomy.tsv'.")
elif (file1 == False) and (file2 == False):
    sys.exit("Files not found. Make sure this script is in the same folder as 'table.csv' and 'taxonomy.tsv'.")


## Required libraries
import pandas as pd
from natsort import natsort_keygen

## Import table.csv and taxonomy.tsv
otutable = pd.read_csv('table.csv', sep='\t', skiprows=1)
taxonomy = pd.read_csv('taxonomy.tsv', sep='\t')

## Add a column with values [OTU_1, OTU_2, ...]
# first create a column with the row numbers,
# then create a second column by prfixing the numbers with "OTU_"
# finally delete the number column
otutable =  otutable.assign(sort=range(1,len(otutable)+1))
otutable['IDs'] = 'OTU_' + otutable['sort'].astype(str)
otutable = otutable.drop('sort', axis=1)

## Sort both tables
otutable_sort = otutable.sort_values(by=['#OTU ID']).reset_index()
taxonomy_sort = taxonomy.sort_values(by=['Feature ID'])

## Merge the tables, then drop unneeded columns
# 'index' is created by reset_index()
otutable_merged = pd.concat([otutable_sort, taxonomy_sort], axis=1)
otutable_merged = otutable_merged.drop(['index', 'Feature ID'], axis=1)
otutable_merged = otutable_merged.sort_values(by=['IDs'], key=natsort_keygen()).reset_index()

## More cleanup: rename 'Taxon', then move 'IDs' to 2nd position
# another 'index' created by reset_index()
otutable_merged = otutable_merged.drop('index', axis=1)
otutable_merged.rename(columns={'Taxon': 'taxonomy'}, inplace=True)
otuids = otutable_merged.pop('IDs')
otutable_merged.insert(0, 'IDs', otuids)

## Two tables need to be exported, with different columns
## Also doing some cleanup of taxon names
otutable_print = otutable_merged
otutable_print.rename(columns={'#OTU ID': 'QIIME2 ID'}, inplace=True)
otutable_print.rename(columns={'IDs': '#OTU ID'}, inplace=True)

if args.nocleanup:
    otutable_print['taxonomy'] = otutable_print['taxonomy'].str.replace('d__','')
    otutable_print['taxonomy'] = otutable_print['taxonomy'].str.replace(' p__','')
    otutable_print['taxonomy'] = otutable_print['taxonomy'].str.replace(' c__','')
    otutable_print['taxonomy'] = otutable_print['taxonomy'].str.replace(' o__','')
    otutable_print['taxonomy'] = otutable_print['taxonomy'].str.replace(' f__','')
    otutable_print['taxonomy'] = otutable_print['taxonomy'].str.replace(' g__','')
    otutable_print['taxonomy'] = otutable_print['taxonomy'].str.replace(' s__','')

## Rhea needs the taxonomy column to have 7 colons in each row
# create a vector with a count of the existing colons
taxondivs = otutable_print.taxonomy.str.count(";")
# attach the taxonomy column
taxondivs = pd.concat([otutable_print['taxonomy'], taxondivs], axis=1)
# renaming the columns
taxondivs.columns.values[0] = 'taxonomy'
taxondivs.columns.values[1] = 'count'
# determine how many colons to be added per row
taxondivs['diff'] = 7 - taxondivs['count']
# iteratively add the missing colons to each row
for i in taxondivs.index:
    taxondivs.at[i, 'taxonomy'] = taxondivs.at[i, 'taxonomy'] + ';' * taxondivs.at[i, 'diff']

## Replace the taxonomy column in the export table, and save to file
otutable_print['taxonomy'] = taxondivs['taxonomy']
otutable_print.to_csv('OTUtable.tsv', sep='\t', index=False)

## Create the export ID table, rename a column, and save to file
idtable_print = otutable_merged.drop(otutable_merged.iloc[:, 2:],axis = 1)
idtable_print.rename(columns={'#OTU ID': '#OTU'}, inplace=True)
idtable_print.to_csv('OTU-IDs.tsv', sep='\t', index=False)
