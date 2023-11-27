# Step 2: readthrough transcripts detection
A k-means clustering method is developed to detect readthrough transcripts.
## Requirements
BEDTools >= 2.27.1

R >= 3.6.0

seqtk >= 1.4

### 0. Data Preparation (input)
merged_rmpolya_rmsingle.bed: ISO-Seq annotations (merged, polyA removal, and single support removal, see [step 1](https://github.com/WengangXbio/JAAG/wiki/STEP1:-ISO%E2%80%90Seq-annotation))

Uniprot.fa: [Uniprot](https://www.uniprot.org/) protein sequences from close organisms.

### 1. Uniprot name extraction

Proteins, which are proved at either protein or transcript level, will be included, and those ‘LORF’, ‘cDNA’ or ‘Uncharacterized’ proteins will not be considered in the following annotation. 

In this pipeline, proved protein are blast to transcriptome firstly, then 'LORF, cDNA or Uncharacterized' proteins' hits will be removed from blast results.

To extract proved proteins, 

```
grep '^>' Uniprot.fa | grep -E 'PE=1||PE=2' | sed 's/^.//' |awk -F ' ' '{print $1}' > Uniprot.PE12.lst
seqtk subseq Uniprot.fa Uniprot.PE12.lst > Uniprot.PE12.fasta
```

To extract 'LORF, cDNA or Uncharacterized' proteins' names
```
grep '^>' Uniprot.PE12.fasta |grep -E 'LORF|cDNA|Uncharacterized' | sed 's/^.//' |awk -F ' ' '{print $1}' > Uniprot.PE12.uncharacterized_and_cDNA.name
```
### 1. Convert bed12 to bed6

```
bed12ToBed6 -i stdin 
```
