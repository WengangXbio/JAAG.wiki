The final step to forge gene model from Iso-Seq annotation and RNA-Seq annotation.

## Requirements
BEDOPS >= 2.4.41

BEDTools >= 2.27.1

R >= 3.6.0

diamond >= 2.1.8

### 0. Data Input
**ref.fa** : genome reference sequences (.fa)

**Uniprot.PE12.dmnd**: Index file generated in [Step 2](https://github.com/WengangXbio/JAAG/wiki/Step-2:-readthrough-transcripts-detection)

**merged_rmpolya_rmsingle_coding.readthrough_reassign.bed6** ： bed6 format annotation generated in [Step 3](https://github.com/WengangXbio/JAAG/wiki/STEP-3%3A-RNA%E2%80%90seq-annotation)

**merge.candi.gtf** : RNA-seq annotation obtained in [Step 3](https://github.com/WengangXbio/JAAG/wiki/STEP-3%3A-RNA%E2%80%90seq-annotation)

### 1. Pre-processing annotation
To generate BED6, BED12 and FASTA files for Iso-Seq and RNA-Seq annotations, 

**(a) start by converting them into BED6 format.**
```
convert2bed --input=gtf < gtf/merge.candi.gtf > merge.candi.bed10
grep 'exon' merge.candi.bed10 | awk 'BEGIN{OFS="\t"} {print $1,$2,$3,$4,$5,$6}' > merge.candi.bed6
awk -F'[;\t]' 'BEGIN{OFS="\t"} {print $1,$2,$3,$4,$6,$7}' gtf/merged_rmpolya_rmsingle_coding.readthrough_reassign.bed6 > merged_rmpolya_rmsingle_coding.readthrough_reassign.geneset.bed6
```
**(b) Subsequently, utilize the 'bed6_to_bed12.r' program to transform them into BED12 format.**
```
Rscript bed6_to_bed12.r [input.BED6] [output.BED12]
```
_input.BED6_: the name of input BED6 format file

_output.BED12_: the name of output BED12 format file

For example,
```
Rscript bed6_to_bed12.r merge.candi.bed6 merge.candi.bed
Rscript bed6_to_bed12.r merged_rmpolya_rmsingle_coding.readthrough_reassign.geneset.bed6 merged_rmpolya_rmsingle_coding.readthrough_reassign.geneset.bed
```
**(c) Get fasta file**

```
bedtools getfasta -name -split -s -fi ref.fa -bed merge.candi.bed -fo merge.candi.fasta
bedtools getfasta -name -split -s -fi ref.fa -bed merged_rmpolya_rmsingle_coding.readthrough_reassign.geneset.bed -fo merged_rmpolya_rmsingle_coding.readthrough_reassign.geneset.fasta
cat merge.candi.fasta merged_rmpolya_rmsingle_coding.readthrough_reassign.geneset.fasta > collection.geneset.fasta
```
**(d) Generate bed6 file**
```
cat merge.candi.bed merged_rmpolya_rmsingle_coding.readthrough_reassign.geneset.bed > collection.geneset.bed
bed12ToBed6 -i collection.geneset.bed > collection.geneset.bed6
```
### 2. Protein blast
```
diamond blastx --db Uniprot.PE12.dmnd \
--query collection.geneset.fasta --sensitive -f 6 \
--out collection_geneset.Uniprot_PE12.results --max-hsps 0 -c1 --strand plus
```
### 3. JAAG step
```
Rscript JAAG_V4.r [BED12] [BED6] [BLAST results] [remove protein names]
```
_BED12_: gene annotation file in BED12 format (collection.geneset.bed)

_BED6_: gene annotation file in BED6 format (collection.geneset.bed6)

_BLAST results_: BLAST results from the previous step (collection_geneset.Uniprot_PE12.results)

_remove protein names_: LORF, cDNA and Uncharacterized protein names from Uniprot ("Uniprot.PE12.uncharacterized_and_cDNA.name" from [step 1](https://github.com/WengangXbio/JAAG/wiki/STEP1:-ISO%E2%80%90Seq-annotation)).

For example,
```
Rscript JAAG_v4.r collection.geneset.bed collection.geneset.bed6 collection_geneset.Uniprot_PE12.results Uniprot.PE12.uncharacterized_and_cDNA.name
```

### 4.Output 
The annotation file called "JAAG.gtf" is created. The gtf format is as follow,
```
1       improve transcript      16882   51364   1000    -       .       gene_id MSTRG.3-T;
1       improve exon    16882   17228   1000    -       .       gene_id MSTRG.3-T; transcript_id MSTRG.3-T;
1       improve exon    17732   17831   1000    -       .       gene_id MSTRG.3-T; transcript_id MSTRG.3-T;
1       improve exon    48407   48473   1000    -       .       gene_id MSTRG.3-T; transcript_id MSTRG.3-T;
1       improve exon    48807   49315   1000    -       .       gene_id MSTRG.3-T; transcript_id MSTRG.3-T;
1       improve exon    51329   51364   1000    -       .       gene_id MSTRG.3-T; transcript_id MSTRG.3-T;
```