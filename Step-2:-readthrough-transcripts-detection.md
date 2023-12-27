# Step 2: readthrough transcripts detection
A k-means clustering method is developed to detect readthrough transcripts.
## Requirements
BEDTools >= 2.27.1

R >= 3.6.0

seqtk >= 1.4

diamond >= 2.1.8

### 0. Data Preparation (input)
_merged_rmpolya_rmsingle.bed_: ISO-Seq annotations (merged, polyA removal, and single support removal, see [step 1](https://github.com/WengangXbio/JAAG/wiki/STEP1:-ISO%E2%80%90Seq-annotation))

_ref.fa_: genome reference sequences

_Uniprot.fa_: [Uniprot](https://www.uniprot.org/) protein sequences from close organisms.

### 1. Uniprot data

Proteins, which are proved at either protein or transcript level, will be considered, and those ‘LORF’, ‘cDNA’ or ‘Uncharacterized’ proteins will not be included in the following annotation. 

In this pipeline, proved protein are blast to transcriptome firstly, then 'LORF, cDNA or Uncharacterized' proteins' hits will be removed from blast results.

To extract proved proteins, 

```
grep '^>' Uniprot.fa | grep -E 'PE=1||PE=2' | sed 's/^.//' |awk -F ' ' '{print $1}' > Uniprot.PE12.lst
seqtk subseq Uniprot.fa Uniprot.PE12.lst > Uniprot.PE12.fasta
```

To extract 'LORF, cDNA or Uncharacterized' proteins' names,
```
grep '^>' Uniprot.PE12.fasta |grep -E 'LORF|cDNA|Uncharacterized' | sed 's/^.//' |awk -F ' ' '{print $1}' > Uniprot.PE12.uncharacterized_and_cDNA.name
```

### 2. Protein blast
Convert the bed file into a fasta file,
```
bedtools getfasta -name -split -s -fi ref.fa -bed merged_rmpolya_rmsingle.bed -fo merged_rmpolya_rmsingle.fasta
```
Blast transcriptome sequence with Uniprot database using diamond software
```
diamond makedb --in Uniprot.PE12.fasta -d Uniprot.PE12
diamond blastx --db Uniprot.PE12 --query merge_rmpolya_rmsingle.fa  --sensitive -f 6 --out merge_rmpolya_rmsingle.Uniprot.PE12.results --max-hsps 0 -c1 --strand plus
```
### 3. Convert bed12 into bed6

```
bed12ToBed6 -i merged_rmpolya_rmsingle.bed > merged_rmpolya_rmsingle.bed6
```

### 4. readthrough detection
R packages 'splitstackshape', 'dplyr', 'TCseq', 'purrr', 'cluster', 'data.table' are installed before running scripts.

**Run 'JAAG_readthrough_1.r' firstly,**
```
Rscript JAAG_readthrough_1.r [TAMA bed6] [BLAST results] [remove protein names]
```
_TAMA bed6_ : Iso-Seq annotation file by TAMA in bed6 format ("merged_rmpolya_rmsingle.bed6" from step 3);

_BLAST results_ : BLAST results by diamond ("merge_rmpolya_rmsingle.Uniprot.PE12.results" from step 2);

_remove protein names_ : LORF, cDNA and Uncharacterized protein names from Uniprot ("Uniprot.PE12.uncharacterized_and_cDNA.name" from step 1).

Files called "merged_rmpolya_rmsingle_coding.readthrough.reassign" and "'merged_rmpolya_rmsingle_coding.readthrough.collection" will be generated after running 'JAAG_readthrough_1.r'.

**Then run 'JAAG_readthrough_2.r'** to create "merged_rmpolya_rmsingle_coding.readthrough_reassign.bed"
```
Rscript JAAG_readthrough_2.r [reassign] [TAMA bed] [BLAST results] [remove protein names]
```
_reassign_ : the readthrough "reassign" file generated above;

_TAMA bed_ : Iso-Seq annotation file by TAMA in bed12 format ("merged_rmpolya_rmsingle.bed6" from [TAMA step](https://github.com/WengangXbio/JAAG/wiki/STEP1:-ISO%E2%80%90Seq-annotation));

_BLAST results_ : BLAST results by diamond ("merge_rmpolya_rmsingle.Uniprot.PE12.results" from step 2);

_remove protein names_ : LORF, cDNA and Uncharacterized protein names from Uniprot ("Uniprot.PE12.uncharacterized_and_cDNA.name" from step 1).

For example,
```
Rscript JAAG_readthrough_1.r merged_rmpolya_rmsingle.bed6 merge_rmpolya_rmsingle.Uniprot.PE12.results Uniprot.PE12.uncharacterized_and_cDNA.name
Rscript JAAG_readthrough_2.r merged_rmpolya_rmsingle_coding.readthrough.reassign merged_rmpolya_rmsingle.bed merge_rmpolya_rmsingle.Uniprot.PE12.results Uniprot.PE12.uncharacterized_and_cDNA.name
```
A file called "merged_rmpolya_rmsingle_coding.readthrough_reassign.bed" will be generated after running 'JAAG_readthrough_2.r'.

### 5. Outputs
**1. "_merged_rmpolya_rmsingle_coding.readthrough.reassign_"**
```
G104;G104.1     G104_1;G104_1.1
G104;G104.2     G104_1;G104_1.2
G104;G104.3     G104_1;G104_1.3
G104;G104.14    G104_2;G104_2.14
G104;G104.15    G104_2;G104_2.15
G104;G104.16    G104_2;G104_2.16
G202;G202.1     G202_1;G202_1.1
G202;G202.2     G202_1;G202_1.2
G202;G202.3     G202_1;G202_1.3
G202;G202.14    G202_2;G202_2.14
G202;G202.15    G202_2;G202_2.15
G202;G202.16    G202_2;G202_2.16
```
**"XXX.readthrough.reassign"** file provides new transcript names that was wrongly assigned in TAMA.

The initial column represents the original names of transcripts obtained from TAMA annotations.

The second column signifies the newly assigned names in the readthrough step. 

_For instance, a transcript labeled as "G104;G104.1" originally associated with the gene "G104" and named "G104.1" presenting its transcript name. Subsequently, it becomes associated with the gene "G104_1," and its updated transcript name is designated as "G104_1.1. In this example, the gene "G104" undergoes a division, resulting in two independent genes: "G104_1" with three corresponding transcripts - "G104_1.1," "G104_1.2," and "G104_1.3," and "G104_2" with its own set of three transcripts - "G104_1.14," "G104_1.15," and "G104_1.16._

**2. "_merged_rmpolya_rmsingle_coding.readthrough.collection_"**
```
G104;G104.11    G104_readthrough;G104_readthrough.11
G104;G104.13    G104_readthrough;G104_readthrough.13
G202;G202.10    G202_readthrough;G202_readthrough.10
```
**"XXX.readthrough.collection"** file provides readthrough transcripts with their TAMA old names and new assigned names.

The initial column represents the original names of readthrough transcripts in TAMA.

The second column records the newly assigned names of readthrough transcripts in the readthrough step. 

_For instance, a readthrough transcript labeled as "G104;G104.11" is relabeled as "G104_readthrough;G104_readthrough.11" after readthrough step. So it is easy to recognize readthrough transcripts in the final output annotation file._

**3. "_merged_rmpolya_rmsingle_coding.readthrough_reassign.bed_"**

**"XXX.readthrough_reassign.bed"** is the bed format file with annotation information. It contains reassigned names that mis-merged transcripts have been corrected belonging to independent gene sets.
