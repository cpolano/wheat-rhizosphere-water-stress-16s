#!/usr/bin/python3
# -*- coding: utf-8 -*-
# source: https://davidzhao1015.github.io/blog/2025/retrieve-tax-lineage-API/
from get_taxonomy_lineage import *
from time import sleep
from math import isnan

otutable = pd.read_csv('otu_table.unique.tsv', delimiter=';')
otutable = otutable.fillna('')
otutable['Kingdom']=''
otutable.insert(1, 'Kingdom', otutable.pop('Kingdom'))

# Storing rank lists
oturanks  = otutable.columns.tolist()
ncbiranks = ['Domain', 'Kingdom', 'Phylum', 'Class', 'Order', 'Family', 'Genus']

# Initialising stat counters
nfound = nmissed = 0

# Saving entries line by line
output_file = 'otu_table.unique.ncbi.csv'
with open(output_file, 'w') as ncbitable:

    # Loop through each taxon and get the taxonomy lineage
    for trow in range(len(otutable)):         # range(233,248):
        n = 6
        uncultrows = []  # cells to add for multiple 'uncultured' entries
        nrank = ncbiranks[n]
        tname = otutable.iloc[trow][nrank]

        while n > 0:
            # if no results found for Genus try with Family, then with Order etc.
            if tname == '' or tname == 'uncultured':
                if tname == 'uncultured' and n < 6:
                    uncultrows.append('uncultured')
                n = n - 1
                nrank = ncbiranks[n]
                tname = otutable.iloc[trow][nrank]

            else:   
                print(f'Processing {nrank} {tname}')
                lineage = get_taxonomy_lineage(rank=nrank, taxon_name=tname)
                sleep(0.4)  # Sleep to avoid hitting NCBI's rate limits ~3 requests per second without API key
                break

        if type(lineage) != list:
            lineage = ['','','','','','','','','','']

        if len(uncultrows) < 1:
            uncultrows = ';'
        else:
            uncultrows = ';' + ';'.join(uncultrows) + ';'

        # Skip if lineage is None or does not belong to Bacteria
        if n == 0 or lineage[1] != 'Bacteria':
            print(f'Keeping row {trow} (no lineage found or not Bacteria)')
            nmissed = nmissed + 1
            outline = otutable.iloc[trow].tolist()
            ncbitable.write( ';'.join(outline) + '\r\n' )

        else:
            nfound = nfound + 1
            del lineage[0]
            ncbitable.write( ';'.join(lineage) + uncultrows + otutable.iloc[trow]['Genus'] + '\r\n' )
ncbitable.close()

# Print summary of successful retrievals
print(f'{nfound} out of {nfound+nmissed} taxa were successfully retrieved.')
