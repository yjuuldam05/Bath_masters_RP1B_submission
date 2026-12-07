import subprocess
import argparse

parser = argparse.ArgumentParser("Pipeline accepting Illumina read data and a reference genome to run bcftools and snippy")
parser.add_argument("--ref", required=True)
parser.add_argument("--fq1", required=True)
parser.add_argument("--fq2")
parser.add_argument("-n", required=True)
args = parser.parse_args()

if args.fq2 is None: # if there is only one set of reads
    snippy_reads = ["--se", args.fq1]
    minimap2_reads = [args.fq1]
else: # if there are two sets 
    snippy_reads = ["--R1", args.fq1, "--R2", args.fq2]
    minimap2_reads = [args.fq1, args.fq2]

# Snippy uses its own alignment and mapping tools, so it can run in the background
snippy_log = open(f"{args.n}_snippy.log", "w") 

snippy = subprocess.Popen(
    ["conda", "run", "-n", "snippy", "--no-capture-output",
     "snippy", "--cpus", "2", "--outdir", f"{args.n}_snippy", "--ref", args.ref, *snippy_reads, "--force"],
    stdout = snippy_log, stderr = subprocess.STDOUT,
)

# build a minimap2 | samtools view | samtools sort pipeline
minimap = subprocess.Popen(
    ["minimap2", "-a", "-x", "sr", args.ref, *minimap2_reads], 
    stdout = subprocess.PIPE, 
)

samtools1 = subprocess.Popen(
    ["samtools", "view", "-h", "-F", "0x900", "-"],
    stdin = minimap.stdout,
    stdout = subprocess.PIPE,
)
minimap.stdout.close() # output of minimap2 is no longer needed, close it to clear memory

with open(f"{args.n}.bam", "wb") as bam_file:
    samtools2 = subprocess.Popen(
        ["samtools", "sort", "-O", "bam"],
        stdin = samtools1.stdout,
        stdout = bam_file,
)
samtools1.stdout.close()

samtools2.wait()
samtools1.wait()
minimap.wait()

bam = f"{args.n}.bam"

for p in (minimap, samtools1, samtools2): # all are Popen() functions, so check that they returned an exit code
    if p.returncode != 0:
        raise subprocess.CalledProcessError(p.returncode, p.args) # otherwise, error

subprocess.run(
    ["samtools", "index", bam],
    check = True
)

# now run mpileup | call pipeline
mpileup = subprocess.Popen(
    ["bcftools", "mpileup", "-Ou", "-f", args.ref, bam], 
    stdout = subprocess.PIPE
)

with open(f"{args.n}_bcftools.vcf", "w") as vcf_file: # write the bcftools/samtools variant caller .vcf
    call = subprocess.Popen(
        ["bcftools", "call", "-vc", "-Ov"],
        stdin = mpileup.stdout, stdout = vcf_file,
)
mpileup.stdout.close()

call.wait()
mpileup.wait()
for p in (mpileup, call):
    if p.returncode != 0:
        raise subprocess.CalledProcessError(p.returncode, p.args)

snippy.wait() # 
snippy_log.close()
if snippy.returncode != 0:
    raise RuntimeError(f"Snippy failed, see log")

def vcf_compression(vcf_file, sample, prefix):
    """
    Renaming of a .vcf file's sample column to sample_name, normalises variants against the reference,
    produces a compressed and indexed copy for merging into a combined .vcf later
    """
    name_file = f"{prefix}_sample_name.txt"
    with open(name_file, "w") as f:
        f.write(sample + "\n")

    renamed = f"{prefix}_renamed.vcf"
    
    subprocess.run(
        ["bcftools", "reheader", "-s", name_file, "-o", renamed, vcf_file],
        check = True,
    )

    normalized = f"{prefix}_norm_vcf.gz"
    subprocess.run(["bcftools", "norm", "-f", args.ref, "-a", "-m", "-any", "-Oz", "-o", normalized, renamed],
    check = True,
    )

    subprocess.run(
        ["bcftools", "index", "-f", normalized], 
        check = True,
    )
    return normalized

bcftools_norm = vcf_compression(f"{args.n}_bcftools.vcf", "bcftools", f"{args.n}_bcftools")
snippy_norm = vcf_compression(f"{args.n}_snippy/snps.vcf", "snippy", f"{args.n}_snippy")

combined = f"{args.n}_combined.vcf.gz"

subprocess.run(
    ["bcftools", "merge", "-m", "none", "-Oz", "-o", combined, bcftools_norm, snippy_norm],
    check = True,
)

subprocess.run(
    ["bcftools", "index", "-f", combined], 
    check = True,
)