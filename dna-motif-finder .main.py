from Bio import SeqIO

input_file="dna.fasta"
output_file="motif_report.txt"

record=next(SeqIO.parse(input_file,"fasta"))
sequence =  str(record.seq).upper()

motif = input("enter dna motif to search :").upper()

positions=[]
start = 0

while True:

    index = sequence.find(motif, start)

    if index == -1:
        break

    positions.append(index + 1)      # Convert to 1-based position

    start = index + 1

print("=" * 50)
print("DNA MOTIF FINDER")
print("=" * 50)

print(f"\nSequence ID : {record.id}")
print(f"Sequence Length : {len(sequence)}")

print(f"\nMotif : {motif}")

if len(positions)==0 :
    print("\n motif is not found ")
else:
    print("\nMotif Found!")

    print(f"Total Occurrences : {len(positions)}")

    print("\nPositions:")

    for position in positions:
        print(position)

with open(output_file,"w") as report:
    report.write("=" * 50 + "\n")
    report.write("DNA MOTIF FINDER REPORT\n")
    report.write("=" * 50 + "\n\n")

    report.write(f"Sequence ID : {record.id}\n")
    report.write(f"Sequence Length : {len(sequence)}\n\n")

    report.write(f"Motif : {motif}\n\n")

    if len(positions) == 0:

        report.write("Motif Not Found\n")

    else:

        report.write(f"Total Occurrences : {len(positions)}\n\n")

        report.write("Positions\n")

        for position in positions:
            report.write(f"{position}\n")

print("\nReport saved successfully!")
print(f"Output File : {output_file}")




