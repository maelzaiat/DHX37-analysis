#!/usr/bin/env python3



#compute Fisher exact test for strand bias
#filter on non-significant pvalues

import sys
from tqdm import tqdm
#python3 -m pip install scipy 
import scipy.stats as stats


file = sys.argv[1]
output = sys.argv[2]

Fout = open(output, "w")


##INFO=<ID=SRF,Number=1,Type=Integer,Description="Number of reference observations on the forward strand">
##INFO=<ID=SRR,Number=1,Type=Integer,Description="Number of reference observations on the reverse strand">
##INFO=<ID=SAF,Number=A,Type=Integer,Description="Number of alternate observations on the forward strand">
##INFO=<ID=SAR,Number=A,Type=Integer,Description="Number of alternate observations on the reverse strand">





with open(file, "r") as fh:
    for line in tqdm(fh):
        if line.startswith('#CHROM'):
            sample = line.split("\t")[9].rstrip('\r\n')
            Fout.write("varid\tensg\tenst\t" + str(sample) + "_ADref\t" + str(sample) + "_ADalt\n")
        else:

            chrom = line.split("\t")[0]
            pos = line.split("\t")[1]
            ref = line.split("\t")[3]
            alt = line.split("\t")[4]
            ensg = line.split("\t")[10]
            enst = line.split("\t")[11].rstrip('\r\n')

            info = line.split("\t")[7]
            #SRF
            ref_f = int(info.split(";")[37].replace("SRF=",""))
            #SRR
            ref_r = int(info.split(";")[39].replace("SRR=",""))
            #SAF
            alt_f = int(info.split(";")[34].replace("SAF=",""))
            #SAR
            alt_r = int(info.split(";")[36].replace("SAR=",""))
            data = [[ref_f, ref_r], [alt_f, alt_r]] 
            odd_ratio, p_value = stats.fisher_exact(data)
            
            
            geno = line.split("\t")[9].rstrip('\r\n')
            ad_ref,ad_alt = geno.split(":")[2].split(",")
            
            if p_value > 0.05:
                Fout.write(str(chrom) + ':' + str(pos) + ':' + str(ref) + ':' + str(alt) + '\t' + str(ensg) + '\t' + str(enst) + '\t' + str(ad_ref) + '\t' + str(ad_alt) + '\n')


Fout.close()
