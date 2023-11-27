# STEP3: RNA-seq annotation based on StringTie software
[StringTie](https://ccb.jhu.edu/software/stringtie/) is used to annotate gene model with RNA-seq data.

## Requirements
fastp >= 0.23.4

minimap2 >= 2.16

samtools >= 1.6

python >= 2.7.10

diamond >= 2.0.4

BEDTools >= 2.27.1

R >= 3.6.0



### 0. Data Preparation (input)
ref.fa : genome reference sequences (.fa)

X.fastq.gz: RNA-seq reads from different tissues


### 1. RNA-seq reads quality control
```
~/schoenebeck_group/WENGANG/WZ_software/fastp \
-i ${sample_name}_1.fastq.gz \
-I ${sample_name}_2.fastq.gz \
-o ${sample_name}_1.clean.fq.gz \
-O ${sample_name}_2.clean.fq.gz \
-h ${sample_name}.html \
-w 10
```

### 2. RNA-seq reads quality control
