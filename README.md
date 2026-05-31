# Gene Feature Sequence Extraction Pipeline



This repository contains a generic pipeline to extract gene-level sequence features from a reference genome FASTA and matching GFF3 annotation.



The pipeline can extract:



- Genomic gene sequence

- Exon sequences

- Intron sequences

- CDS sequences

- cDNA sequences

- Coordinate summary table

- Colored HTML sequence visualization for opening in Microsoft Word



## Input files required



Users must provide their own:



1. Reference genome FASTA file

2. Matching GFF3 annotation file

3. Gene ID list



Real gene IDs, FASTA files, GFF3 files, extracted sequences, coordinates, and result files are intentionally excluded from this repository.



## Example project structure



```text

project_run/

├── genome/

│   └── reference.fa

├── annotation/

│   └── annotation.gff3

├── gene_list/

│   └── gene_ids.txt

├── outputs/

└── scripts/

