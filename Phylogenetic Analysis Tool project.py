from Bio import SeqIO

fasta_file = "sequences.fasta"

sequences = list(SeqIO.parse(fasta_file,"fasta"))

print("PHYLOGENETIC ANALYSIS TOOL")
print("=" * 35)
print("Number of sequences :", len(sequences))
for record in sequences :
    print(f"{record.id} : {len(record.seq)} bp")
    print(record.seq)