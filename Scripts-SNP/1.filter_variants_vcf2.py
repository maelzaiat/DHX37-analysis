#! /usr/bin/env python3

import sys
import pandas as pd
from tqdm import tqdm

#script to merge vcfs & extract annotation
#individual filters
#retaining A -> G & T-> C

##INFO=<ID=EFF,Number=.,Type=String,Description="Predicted effects for this variant.Format: '
##Effect ( Effect_Impact | Functional_Class | Codon_Change | Amino_Acid_Change| Amino_Acid_length | 
##Gene_Name | Transcript_BioType | Gene_Coding | Transcript_ID | Exon_Rank  | Genotype [ | ERRORS | WARNINGS ] )' ">

#example annotation
#EFF=intron_variant(MODIFIER|||n.1254-21C>T||ENSE00001843071||NON_CODING|transcript:ENST00000488147|10|A)
#,non_coding_transcript_variant(MODIFIER|||||gene:ENSG00000227232|unprocessed_pseudogene|NON_CODING|ENST00000488147||A)
#,non_coding_transcript_variant(MODIFIER|||||gene:ENSG00000227232|unprocessed_pseudogene|NON_CODING|gene:ENSG00000227232||A)

vcf_file = sys.argv[1]
output = sys.argv[2]

Fout = open(output, "w")


gene_strands = pd.read_table("../genes_strand.txt", delimiter=';')



with open(vcf_file, "r") as fh:
    for line in tqdm(fh):
        if line.startswith('#CHROM'):
            Fout.write(line[:-1] + '\tENSG\tENST\n')

        if not line.startswith('#'):
            chrom = line.split("\t")[0]
            pos = line.split("\t")[1]
            ID = line.split("\t")[2]
            ref = line.split("\t")[3]
            alt = line.split("\t")[4]
            qual = line.split("\t")[5]
            filter = line.split("\t")[6]
            info = line.split("\t")[7]
            format = line.split("\t")[8]
            geno = line.split("\t")[9].rstrip('\r\n')
            
            dp = geno.split(":")[1]
            ab = info.split(';')[0].replace("AB=","")
        
            type_var = info.split("TYPE=")[1]
            if type_var.startswith("snp") and len(alt) < 2 and len(ref) < 2:
                anno = info.split("EFF=")[1].rstrip('\r\n')

                freq_editing = int(geno.split(":")[2].split(",")[1])/(int(geno.split(":")[2].split(",")[0])+int(geno.split(":")[2].split(",")[1]))
        
                #add other filters => QUAL, DP
                #add allelic balance for heterozygotes
                #computation of Fisher for strand balance?
                #remove set of variants identified in maeva's cells
                if float(qual) > 250 and float(dp) > 20 and len(alt.split(",")) < 2 and freq_editing > 0.2:
                    if geno.split(":")[0]=="0/1" and (float(ab) > 0.2 and float(ab) < 0.8):
                        for anno_sub in anno.split(","):
                            anno_sub=anno_sub.replace(")","(")
                            consequence = anno_sub.split("(")[0]
                    
                            if consequence != 'LOF=' and consequence != '':
                                details = anno_sub.split("(")[1]
            
                                Gene_Name = details.split("|")[5].replace("gene:","")
                                Transcript_ID = details.split("|")[8].split(".")[0]
                                #start filtration
                        	#if gene => + => retain only A -> G
                	        #if gene => - => retain only T -> C variants
                	        #keep only variants on MANE/Canonical transcripts
                                if Transcript_ID in gene_strands['ENST_to_be_kept'].tolist():
                                    strand = gene_strands.loc[gene_strands['ENST_to_be_kept']==Transcript_ID,'strand'].values[0]
                                    if strand == '+':		
                                        if ref == 'A' and alt == 'G':
                                            Fout.write(str(chrom) + '\t' + str(pos) + '\t' + str(ID) + '\t' + str(ref) + '\t' + str(alt) + '\t' + str(qual) + '\t' + str(filter) + '\t' + str(info) + '\t' + str(format) + '\t' + str(geno) + '\t' + str(Gene_Name) + '\t' + str(Transcript_ID)  + '\n')
                                    if strand == '-': 		
                                        if ref == 'T' and alt == 'C':
                                            Fout.write(str(chrom) + '\t' + str(pos) + '\t' + str(ID) + '\t' + str(ref) + '\t' + str(alt) + '\t' + str(qual) + '\t' + str(filter) + '\t' + str(info) + '\t' + str(format) + '\t' + str(geno) + '\t' + str(Gene_Name) + '\t' + str(Transcript_ID)  + '\n')
                            del consequence

                    if geno.split(":")[0]!="0/1":
                        for anno_sub in anno.split(","):
                            anno_sub=anno_sub.replace(")","(")
                            consequence = anno_sub.split("(")[0]
                
                            if consequence != 'LOF=' and consequence != '':
                                details = anno_sub.split("(")[1]
            
                                Gene_Name = details.split("|")[5].replace("gene:","")
                                Transcript_ID = details.split("|")[8].split(".")[0]
                                #start filtration
                                #if gene => + => retain only A -> G
                                #if gene => - => retain only T -> C variants
                	        #keep only variants on MANE/Canonical transcripts
                                if Transcript_ID in gene_strands['ENST_to_be_kept'].tolist():
                                    strand = gene_strands.loc[gene_strands['ENST_to_be_kept']==Transcript_ID,'strand'].values[0]
                                    if strand == '+':		
                                        if ref == 'A' and alt == 'G':
                                            Fout.write(str(chrom) + '\t' + str(pos) + '\t' + str(ID) + '\t' + str(ref) + '\t' + str(alt) + '\t' + str(qual) + '\t' + str(filter) + '\t' + str(info) + '\t' + str(format) + '\t' + str(geno) + '\t'  + str(Gene_Name) + '\t' + str(Transcript_ID)  + '\n')
                                    if strand == '-': 		
                                        if ref == 'T' and alt == 'C':
                                            Fout.write(str(chrom) + '\t' + str(pos) + '\t' + str(ID) + '\t' + str(ref) + '\t' + str(alt) + '\t' + str(qual) + '\t' + str(filter) + '\t' + str(info) + '\t' + str(format) + '\t' + str(geno) + '\t'  + str(Gene_Name) + '\t' + str(Transcript_ID)  + '\n')
                            del consequence
                del anno    
            del chrom,pos,ref,alt,qual,filter,info,format,geno,dp,ab,type_var
        
fh.close()
Fout.close()




