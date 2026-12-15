from Bio import AlignIO
from Bio.Align import MultipleSeqAlignment
import os

print("=" * 60)
print("MULTIPLE SEQUENCE ALIGNMENT ANALYZER")
print("=" * 60)

def load_alignment(filename):

    if  not os.path.exists(filename):
        print(f"Error: {filename} not found!")
        exit()

    alignment = AlignIO.read(filename,"fasta")

    return alignment
def display_alignment(alignment):

    print("\nMULTIPLE SEQUENCE ALIGNMENT")
    print("=" * 60)

    for record in alignment :

        print(f"{record.id:<15} {record.seq}")

def calculate_conservation(alignment):

    alignment_length = alignment.get_alignment_length()
    conserved_positions = 0
    for column in range(alignment_length):
        bases = []
        for record in alignment:
            bases.append(record.seq[column])
        if len(set(bases)) == 1:
            conserved_positions += 1
    conservation = (conserved_positions / alignment_length   ) * 100

    return conserved_positions, conservation

filename = "msa_sequences.fasta"
alignment = load_alignment(filename)

print("\nAlignment Information")
print("-" * 30)

print("Number of sequences :", len(alignment))
print("Alignment length    :", alignment.get_alignment_length())


display_alignment(alignment)


conserved_positions, conservation = calculate_conservation(alignment)

print("\nConservation Analysis")
print("-" * 30)

print("Conserved positions :", conserved_positions)
print(f"Conservation        : {conservation:.2f}%")

with open("msa_report.txt","w") as report :
    report.write("=" * 60 + "\n")
    report.write("MULTIPLE SEQUENCE ALIGNMENT REPORT\n")
    report.write("=" * 60 + "\n\n")

    report.write(
        f"Number of sequences : {len(alignment)}\n"
    )

    report.write(
        f"Alignment length    : "
        f"{alignment.get_alignment_length()} bp\n\n"
    )

    report.write("ALIGNMENT\n")
    report.write("-" * 60 + "\n")

    for record in alignment:
        report.write(
            f"{record.id:<15} {record.seq}\n"
        )

    report.write("\nCONSERVATION\n")
    report.write("-" * 60 + "\n")

    report.write(
        f"Conserved positions : {conserved_positions}\n"
    )

    report.write(
        f"Conservation        : {conservation:.2f}%\n"
    )

print("\nReport saved as msa_report.txt")

