import random

def mutation_positions(seq_len, n_snps, n_indels):
    """
    Chooses positions that will be mutated in a genome sequence. Mutation positions are spaced
    at least 20 bases from each other to prevent overlap of SNPs within indels.

    seq_len = sequence length
    n_snps = the number of SNP positions that will be chosen
    n_indels = the number of indel positions that will be chosen
    """
    mut_positions = []
    min_gap = 20 # the minimum distance between mutations to prevent overlapping
    
    while len(mut_positions) < n_snps + n_indels:
        p = random.randrange(seq_len - 20) # 
        
        for q in mut_positions:
            if abs(p - q) < min_gap:
                break
        else:
            mut_positions.append(p)
    
    random.shuffle(mut_positions) # shuffle the order of positions to distribute SNPs and indels
    snp_positions = sorted(mut_positions[:n_snps]) # index n positions to be allocated for snps and sort 
    indel_positions = sorted(mut_positions[n_snps:]) # rest of the positions go to indels
    return snp_positions, indel_positions
        

def SNP_creator(sequence, positions):
    """
    Index previously defined positions in the sequence and substitute them with a random base to create SNPs.
    
    sequence = sequence in list form as strings are non-iterable
    positions = list of positions that should contain SNPs
    """ 
    bases = "GTAC"
    snp_record = {} # empty dictionary for position, ref, and alt records
    for pos in positions:
        ref = sequence[pos]
        alt = random.choice([b for b in bases if b != ref]) # random base to swap ref with, also check alt is not the same as ref
        sequence[pos] = alt
        snp_record[pos] = (ref, alt) # update dictionary
    return snp_record

def indel_creator(sequence, positions):
    """
    Index previously defined positions in the sequence and create 1-10 bp insertions or deletions.

    sequence = sequence in list form as strings are non-iterable
    positions = positions = list of positions that should contain indels 
    """
    indel_record = {} # empty dictionary
    bases = "GTAC"
    # indels are created in reverse order to maintain indel positions later in the sequence
    for pos in sorted(positions, reverse = True): 
        ref = sequence[pos]
        length = random.randint(1,10) # 1-10 bp indels
        if random.random() > 0.5: # 50/50 chance to create insertions or deletions
            insert = "".join(random.choices(bases, k = length))
            sequence[pos] = insert
            indel_record[pos] = (ref, ref + insert) # retain the ref in the insert, align truth record format w/ .vcf
        else: 
            deletion = "".join(sequence[pos + 1:pos + 1 + length]) # offset by 1 to account
            del sequence[pos + 1:pos + 1 + length]
            indel_record[pos] = (ref, deletion)
    return indel_record

def read_slicer(sequence, read_length):
    """
    Simulates Illumina reads of a specified length for a given sequence. Reads start at random positions
    in the sequence but cannot occur within 1 read length of the end. 

    sequence = mutated sequence; must be joined into a single string
    read_length = the desired length, in bp, of simulated reads
    """
    read_start = random.randrange(0, len(sequence) - read_length + 1)
    return sequence[read_start:read_start + read_length]

def mutate_genome(fasta_path, output_file_prefix, n_snps=300, n_indels=20):
    """
    Combines previously defined functions to produce a truth file containing all the mutations and a .fastq 
    file simulating 30x average depth for 100 bp reads of the mutated/variant genome

    fasta_path = path to reference genome .fasta file
    output_file_prefix = the prefix of each file, usually the species names
    Number of SNPs (n_snps) is 300 by default
    Number of indels (n_indels) is 20 by default
    """
    with open(fasta_path, "r") as f:
        header = f.readline().strip()
        seq = "".join(line.strip() for line in f if not line.startswith(">"))

        random.seed(287)

        seq_list = list(seq)
        selected_positions = mutation_positions(len(seq), n_snps, n_indels)
        snps = SNP_creator(seq_list, selected_positions[0])
        indels = indel_creator(seq_list, selected_positions[1])
        mutated_seq = "".join(seq_list)

        with open(f"{output_file_prefix}_truth.txt", "w") as tf:
            tf.write(f"SNPs: {len(snps)}\n")
            tf.write(f"Indels: {len(indels)}\n")
            tf.write(f"Position\tRef\tAlt\n")
            for pos, (ref, alt) in sorted({**snps, **indels}.items()):
                tf.write(f"{pos + 1}\t{ref}\t{alt}\n")

        number_of_reads = (30 * len(mutated_seq)) // 100

        with open(f"{output_file_prefix}_mutated.fastq", "w") as reads: 
            for num in range(1, number_of_reads):
                read = read_slicer(mutated_seq, 100)
                reads.write(f"@read_{num}\n")
                reads.write(f"{read}\n")
                reads.write("+\n")
                reads.write("I" * len(read) + "\n")

    return print("Done!")

mutate_genome("NC_037282.1.fasta", "NC_037282.1")
mutate_genome("EcoliK12-MG1655.fasta", "EcoliK12-MG1655")