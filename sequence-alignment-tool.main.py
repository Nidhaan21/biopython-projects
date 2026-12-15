from Bio import SeqIO
from Bio import  Align



input_file1="sample1.fasta"
input_file2="sample2.fasta"

output_file="alignment_report.txt "

record1 = next(SeqIO.parse(input_file1,"fasta"))
record2 = next(SeqIO.parse(input_file2,"fasta"))

seq1 =str(record1.seq)
seq2 =str(record2.seq)

aligner =Align.PairwiseAligner()

aligner.mode="global"

aligner.match_score = 1
aligner.mismatch_score = -1
aligner.open_gap_score = -2
aligner.extend_gap_score = -1

alignments = aligner.align(seq1,seq2)

best = alignments[0]

aligned_seq1 = best[0]
aligned_sep2 = best[1]

matches =0
mismatches=0
gaps=0

for a , b in zip(aligned_seq1,aligned_sep2):
    if a == "-" or b == "-":
        gaps+= 1
    elif a==b :
        matches+=1
    else:
        mismatches+=1

alignment_length =len(aligned_seq1)
similarity = (matches/alignment_length)*100

print("=" * 60)
print("PAIRWISE DNA SEQUENCE ALIGNMENT")
print("=" * 60)

print("\nSequence 1")
print(record1.id)
print(seq1)

print("\nSequence 2")
print(record2.id)
print(seq2)

print("\nBest Alignment")
print(best)

print("-" * 60)

print(f"Alignment Score : {best.score}")
print(f"Alignment Length : {alignment_length}")
print(f"Matches          : {matches}")
print(f"Mismatches       : {mismatches}")
print(f"Gaps             : {gaps}")
print(f"DNA Similarity   : {similarity:.2f}%")

print("=" * 60)
with open(output_file,"w") as report :
    report.write("=" * 60 + "\n")
    report.write("PAIRWISE DNA SEQUENCE ALIGNMENT REPORT\n")
    report.write("=" * 60 + "\n\n")

    report.write(f"Sequence 1 ID : {record1.id}\n")
    report.write(f"Sequence 1    : {seq1}\n\n")

    report.write(f"Sequence 2 ID : {record2.id}\n")
    report.write(f"Sequence 2    : {seq2}\n\n")

    report.write("Best Alignment\n")
    report.write("-" * 60 + "\n")
    report.write(str(best))
    report.write("\n")

    report.write("-" * 60 + "\n")

    report.write(f"Alignment Score  : {best.score}\n")
    report.write(f"Alignment Length : {alignment_length}\n")
    report.write(f"Matches          : {matches}\n")
    report.write(f"Mismatches       : {mismatches}\n")
    report.write(f"Gaps             : {gaps}\n")
    report.write(f"DNA Similarity   : {similarity:.2f}%\n")

    report.write("\n")
    report.write("=" * 60)
    report.write("\nEnd of Report\n")

print("\nReport saved successfully!")
print(f"File Name :{output_file}")