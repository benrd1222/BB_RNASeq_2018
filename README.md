Old RNAseq data. Investigating the  effects on gene expression of a standard 
mouse 
diet and a high fat diet. 

Data recovered with basecamp cli on the Great Lakes HPC cluster, converted to 
Fastq with bcl-convert, and then run through qc and annotation with the 
nfcore/rnaseq workflow with the most current mus musculus genome 
annotations, GRCmm39 and NCBI annotation.gtf

RNAseq was performed with DESeq2 with R. Analysis details can be found in the 
analysis.r file and details on packages and R version can be found in the renv 
lockfile.
