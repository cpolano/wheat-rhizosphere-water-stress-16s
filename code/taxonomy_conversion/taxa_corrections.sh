#!/bin/bash
ORIGFILE="otu_table.unique.ncbi_orig.csv"
CONVFILE="otu_table.unique.ncbi.csv"
cp ${CONVFILE} ${ORIGFILE}

echo  0 ; sed -i -e "s/Bacteroidota\/Chlorobiota group;//g"        ${CONVFILE}
echo  1 ; sed -i -e "s/Brucella\/Ochrobactrum group;//g"           ${CONVFILE}
echo  2 ; sed -i -e "s/Cyanobacteriota\/Melainabacteria group;//g" ${CONVFILE}
echo  3 ; sed -i -e "s/Erythrobacter\/Porphyrobacter group;//g"    ${CONVFILE}
echo  4 ; sed -i -e "s/Nitrospinota\/Tectimicrobiota group;//g"    ${CONVFILE}
echo  5 ; sed -i -e "s/Rhizobium\/Agrobacterium group;//g"         ${CONVFILE}
echo  6 ; sed -i -e "s/Sinorhizobium\/Ensifer group;//g"           ${CONVFILE}
echo  7 ; sed -i -e "s/Aneurinibacillus group;//g"                 ${CONVFILE}
echo  8 ; sed -i -e "s/Azotobacter group;//g"                      ${CONVFILE}
echo  9 ; sed -i -e "s/Chryseobacterium group;//g"                 ${CONVFILE}
echo 10 ; sed -i -e "s/FCB group;//g"                              ${CONVFILE}
echo 11 ; sed -i -e "s/PVC group;//g"                              ${CONVFILE}
echo 12 ; sed -i -e "s/Telluria group;//g"                         ${CONVFILE}
echo 13 ; sed -i -e "s/Chloroflexineae;//g"                        ${CONVFILE}
echo 14 ; sed -i -e "s/Cystobacterineae;//g"                       ${CONVFILE}
echo 15 ; sed -i -e "s/Rickettsieae;//g"                           ${CONVFILE}
echo 16 ; sed -i -e "s/Roseiflexineae;//g"                         ${CONVFILE}
echo 17 ; sed -i -e "s/Sphaerobacterineae;//g"                     ${CONVFILE}
echo 18 ; sed -i -e "s/Bacteria candidate phyla;//g"               ${CONVFILE}
echo 19 ; sed -i -e "s/unclassified Nostoc;//g"                    ${CONVFILE}
echo 20 ; sed -i -e "s/Nostoc;Nostoc_PCC-7524//g"                  ${CONVFILE}
