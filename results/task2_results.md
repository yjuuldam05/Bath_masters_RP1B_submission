Part 1: Validation code through simulated mutations

The validation code simulating SNPs and indels is written in Bath_masters_RP1B_submission/code/simulation/Sim_data_mutator.py. FASTA files were copied 
from the provided data set and placed in the same directory (Task_2_results/Part_1) on CLIMB). Bash commands were run in the following conda environment:

```
conda create -y -n varcall minimap2 samtools bcftools bedtools
```
```
conda activate varcall
```
```
pip install pandas matplotlib
```
Simulations were initially run on a very short ~200 bp sequence mimicking a FASTA file with a reduced number of SNPs and indels to easily read through
the sequence and identify mutations written into the sequence using the validation code. Unlike later usage of the simulation code, an additional step
was implemented to write out the new mutated sequence to a .fasta file.

To create a truth record, the validation code writes a separate text file that states the number of SNPs created in a sequence, the number of indels, 
followed by a sorted list of the mutation position, the reference base, and the alternate base or indel created at that position. The format is   
intended to mimic that of a VCF file for ease of reading and aligning with later VCF files. Insertions can be differentiated from deletions by the presence of the reference 
base in the alternate sequence, while deletions will be missing this 'anchoring' base. 

The final version of the validation code produces a FASTQ file simulating Illumina data representing perfect 30x depth, with each read being 
100 bp long, rather than an additional FASTA file containing the full mutated sequence. The simulated reads were generated for two genomes: NC_037282.1 and E. coli K-12 MG-1655. Each FASTQ file was checked for proper formatting using bash to print the first 8 lines of each FASTQ:

``` bash
head -n 5 EcoliK12-MG1655_mutated.fastq | cat -A 
```
```bash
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
```bash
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
preventing errors when reading in the FASTQ file. The reads can then be passed through minimap2, samtools, and bcftools to generate a BAM file, index the BAM file, and then generate a final VCF file:

```bash
conda activate varcall
```
```bash
minimap2 -a -x sr EcoliK12-MG1655.fasta EcoliK12-MG1655_mutated.fastq | samtools view -h -F 0x900 - | samtools sort -O bam > EcoliK12-MG1655_mapped_reads.bam

```
```
samtools index EcoliK12-MG1655_mapped_reads.bam
```
```
bcftools mpileup -Ou -f EcoliK12-MG1655_mapped_reads.bam  | bcftools call -vc -Ov > EcoliK12-MG1655_variants.vcf
```

The same was repeated for NC_037282.1:

```bash
minimap2 -a -x sr NC_037282.1.fasta NC_037282.1_mutated.fastq | samtools view -h -F 0x900 - | samtools sort -O bam > NC_037282.1_mapped_reads.bam

```
```
bcftools mpileup -Ou -f NC_037282.1_mapped_reads.bam  | bcftools call -vc -Ov > NC_037282.1_variants.vcf
```

The resulting VCF files can be read using bash:
```
less -S EcoliK12-MG1655_variants.vcf
```

A summary of the number of SNPs and indels recorded in a VCF was summarised using:

```
bcftools stats EcoliK12-MG1655_variants.vcf | grep "^SN"
[W::bcf_hdr_check_sanity] MQ should be declared as Type=Float
SN      0       number of samples:      1
SN      0       number of records:      315
SN      0       number of no-ALTs:      0
SN      0       number of SNPs: 296
SN      0       number of MNPs: 0
SN      0       number of indels:       19
SN      0       number of others:       0
SN      0       number of multiallelic sites:   0
SN      0       number of multiallelic SNP sites:       0
```
It can be observed that bcftools was able to record 315 of the 320 mutations that occurred in the EcoliK12-MG1655 simulated data, failing to identify 4 SNPs and only 1 
indel. When comparing the truth file, VCF, and visualisation of the aligned reads using samtools tview, it could be observed that regions containing numerous repeats 
frequently recorded misidentification of indels, either as false positives or by identifying SNPs as indels. For example, bcftools reports a deletion of AG -> A at position 
10841. However, according to the truth file, that position was actually a SNP of A -> G. The VCF similarly shows a slightly lower quality score of 102.457 compared to 
neighbouring sites that have quality scores ranging from 180-190. A similar situation was observed at position 1116117, which recorded an insertion while the truth file 
actually shows the insertion occurred at 1116122 and has an associated quality score of 166.458. Therefore, it can be seen that bcftools can call individual SNPs with 
reasonable accuracy but will struggle when interpreting highly repetitive regions containing both SNPs and indels. Moreover, bcftools is, on average, less confident when 
calling indels compared to SNPs

Part 2: Pipeline on simulated and real data

To set up the pipeline, a new environment must be created to host the snippy tool, as testing has produced some version conflicts when installed alongside bcftools:

```
conda create -n snippy -c conda-forge -c bioconda snippy
```
```
conda activate snippy
```
```
snippy --check
```

However, for the pipeline to function, it has to run in the previously defined "varcall" conda environment, as the pipeline assumes it is running in the varcall environment
and opens a separate snippy window instead:

```
conda deactivate
```
```
conda activate varcall
```

The pipeline was then run on the simulated data first to test that it functioned properly and produced the correct outputs (Part_2/Simulated_data on CLIMB). Input files
were placed in the same directory as the pipeline script for ease of use, though otherwise the path to each file must be stated.

```
python Varcall_pipeline.2.py --ref EcoliK12-MG1655.fasta --fq1 EcoliK12-MG1655_mutated.fastq -n EcoliK12-MG1655_sim
```
```
python Varcall_pipeline.2.py --ref NC_037282.1.fasta --fq1 NC_0373282.1_mutated.fastq -n NC_0373282.1_sim
```

The final output of the pipeline is the creation of individual VCF files for each genome from bcftools and snippy. The output of the bcftools pipeline is named as
"genome_bcftools.vcf", while the output for snippy in a new subdirectory (genome_snippy/snps.vcf). Additionally, the pipeline also merges the VCF outputs from both tools
into a single VCF that records whether a SNP or indel at a certain position was recorded by one, both, or neither tool. This pipeline does produce a significant number of
intermediary files that are written into the directory, but the most important output is the final genome_combined.vcf.gz file. Because the combined file is written in binary, it has to be viewed using a decompression tool:

```
bcftools view test_combined.vcf.gz | less -S
```

a more precise view of the most crucial information can be found using:

```
bcftools query -H -f '%POS\t%REF\t%ALT\t%QUAL[\t%GT]\n' test_combined.vcf.gz | column -t | less -S
```

Testing on real data only requires an additional step, that is to include an additional --fq2 argument that is otherwise optional, meant to represent paired-end reads and 
is placed after --fq1

```
python Varcall_pipeline.2.py --ref EcoliK12-MG1655.fasta --fq1 SRR25083113_1.fastq.gz --fq2 SRR25083113_2.fastq.gz -n EcoliK12-MG1655_real
```
