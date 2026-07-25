from Bio import SeqIO
from Bio.SeqUtils import gc_fraction

from xyz import record, longest_length, longest_name

input_file = "sample.fasta"
output_file= "test.file"

total_sequences = 0
total_length = 0

Longest_Name =""
Longest_Length = 0

shortest_Name= ""
shortest_length =float("inf")

with open(output_file,"w") as report:
    report.write("---------------FASTA Analyse Report-----------------\n\n")

    for record in SeqIO.parse (input_file,"fasta"):
        total_sequences+=1
        sequence = record.seq.upper()
        length =len(sequence)
        total_length+=length

        if length>longest_length:
            longest_length=length
            longest_name = record.id
        if length<shortest_length:
           shortest_length=length
           shortest_Name= record.id

        gc=gc_fraction(sequence)*100

        a = sequence.count("A")
        t = sequence.count("T")
        g = sequence.count("G")
        c = sequence.count("C")

        reverse = sequence.reverse_complement()

        rna = sequence.transcribe()

        if length % 3 != 0:
            trimmed = sequence[:length - (length % 3)]
            protein = trimmed.translate()
        else:
            protein = sequence.translate()

            # Write report
            report.write(f"Sequence ID : {record.id}\n")
            report.write(f"Description : {record.description}\n")
            report.write(f"Length      : {length} bp\n")
            report.write(f"GC Content  : {gc:.2f}%\n")

            report.write("\nNucleotide Count\n")
            report.write(f"A : {a}\n")
            report.write(f"T : {t}\n")
            report.write(f"G : {g}\n")
            report.write(f"C : {c}\n")

            report.write("\nRNA Sequence\n")
            report.write(str(rna) + "\n")

            report.write("\nProtein Sequence\n")
            report.write(str(protein) + "\n")

            report.write("\nReverse Complement\n")
            report.write(str(reverse) + "\n")

            report.write("\n" + "-" * 50 + "\n\n")

        # Summary
        average_length = total_length / total_sequences

        report.write("\n========== SUMMARY ==========\n")
        report.write(f"Total Sequences : {total_sequences}\n")
        report.write(f"Average Length  : {average_length:.2f} bp\n")
        report.write(f"Longest Sequence: {longest_name} ({longest_length} bp)\n")
        report.write(f"Shortest Sequence: {shortest_Name=} ({shortest_length} bp)\n")

    print("Analysis completed successfully!")
    print(f"Report saved as '{output_file}'")