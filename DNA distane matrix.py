from Bio import SeqIO
from itertools import combinations

sequence = list (SeqIO.parse("sequences.fasta","fasta"))

if len(sequence)< 2:
    raise ValueError("at least two DNA sequence are required.")

lengths = {len(record.seq) for record in sequence }

if len (lengths) != 1:
    raise ValueError("sequence have diffferent length."
                     "align them before calculating distance.")

print("DNA Distance MATRIX")
print("=" * 60)

names =[record.id for record in sequence]
matrix = {
    name:{other : 0.0 for other in names}
    for name in names
}
for seq1,seq2 in combinations(sequence,2):
    differences = sum (
        base1 !=base2
    for base1 , base2 in zip(seq1.seq,seq2.seq)
    )

    distance = differences / len(seq1.seq)

    matrix[seq1.id][seq2.id]=distance
    matrix[seq2.id][seq1.id] = distance

print(f"{'sequence': <12}", end = "")

for name in names :
    print(f"{name:>12}",end="")

print()

for name in names :
    print(f"{name:<12}",end="")

    for other in names:
        print(f"{matrix[name][other]:>12.3f}", end="")

    print()

