#!/usr/bin/env python3



#compute Fisher exact test for strand bias
#filter on non-significant pvalues

import sys
from tqdm import tqdm
import gzip

file = sys.argv[1]
output = sys.argv[2]

Fout = open(output, "w")

vcf_file="../../PKGen176.raw.snp.vcf.gz"
variants = {}
with gzip.open(vcf_file, "rt") as vcf:
    for line in vcf:
        if not line.startswith('#'):
            chrom = line.split("\t")[0].replace("chr","")
            pos = line.split("\t")[1]
            ref = line.split("\t")[3]
            alt = line.split("\t")[4]   
            
            for i in alt.split(","):
                varid = str(chrom) + ':' + str(pos) + ':' + str(ref) + ':' + str(i)
                variants[varid] = 1


with open(file, "r") as fh:
    for line in tqdm(fh):
        chrom = line.split("\t")[0]
        pos = line.split("\t")[1]
        ref = line.split("\t")[3]
        alt = line.split("\t")[4]     
        var = str(chrom) + ':' + str(pos) + ':' + str(ref) + ':' + str(alt)

        if not var in variants:
            Fout.write(line)
            
Fout.close()
