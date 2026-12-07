Part 1: Validation code through simulated mutations

The code simulating SNPs and indels is written in Bath_masters_RP1B_submission/code/simulation/Sim_data_mutator.py

Simulations were initially run on a very short ~200 bp sequence mimicking a FASTA file with a reduced number of SNPs and indels to easily read through
the sequence and identify mutations written into the sequence using the validation code. Unlike later usage of the simulation code, an additional step
was implemented to write out the new mutated sequence to a .fasta file.

To create a truth record, the validation code writes a separate text file that states the number of SNPs created in a sequence, the number of indels, 
followed by a sorted list of the mutation position, the reference base, and the alternate base or indel created at that position. The format is   
intended to mimic that of a VCF file for ease of reading and aligning with later VCF files. However, the truth file does not explicitly state whether 
the created indel is an insertion or a deletion, but the nature of the indel can be inferred when reading the VCF file produced when mapping and 
aligning reads. 

The final version of the validation code produces a FASTQ file simulating Illumina data representing perfect 30x depth, with each read being 
100 bp long, rather than an additional FASTA file containing the full mutated sequence. The simulated reads were generated for two genomes: NC_037282.1 and E. coli K-12 MG-1655. Each FASTQ file was checked for proper formatting using bash to print the first 8 lines of each FASTQ:

``` bash
head -n 5 EcoliK12-MG1655_mutated.fastq | cat -A 
```
```
@read_1$
TTTGTAATCAAAAACCACTCAGGAGTCTGATATGGATGCCCTTAGCCGTTTGTTGATGCTTAACGCTCCACAAGGAACGATCGATAAGAATTGCGTGTTA$
+$
IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII$
@read_2$
TAGAGATCCGGCGGCAGGTTTAGCGAAACGTTAATCGCTGCTGGCTCAAGACCGCTGGATTGTAACTGTTCTTCATAGGTTTTCAGTTCGCCAAATGTGA$
+$
IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII$
```
And again for NC_037282:
``` bash
head -n 5 NC_037282.1_mutated.fastq | cat -A 
```
```
@read_1$
TTTTAAAAACTTATGTAAAAAGAAAAAAATGATGGAAAAGGAAAAACTTAAAAGTATTAGAGAATTAAAAAAAGATCTACTAAAAGCTAAATATACAATG$
+$
IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII$
@read_2$
CACTAACACAGGTCTTAATTTCAACTAACTTAGGTCTTAACTTAGCTAACATAGGTCTTCATTTAACTAAACTGAGACCTTACATTCACTAATATAGGTC$
+$
IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII$
```

The "$" at the end of each line indicates no blank spaces, and the number of quality scores printed for each read is as long as the read itself, 
thereby preventing errors when reading in the FASTQ file. The reads can then be passed 
