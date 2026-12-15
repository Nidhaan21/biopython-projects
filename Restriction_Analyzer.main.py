from Bio import SeqIO
from Bio.Restriction import EcoRI, BamHI, HindIII, NotI


input_file="sample.fasta2"
output_file="report2.txt"

enzymes = [EcoRI, BamHI, HindIII, NotI]

with open(output_file,"w") as report :
    report.write("-" * 50+"\n")
    report.write("RESTRICTION ENZYME ANALYSIS REPORT \n" )
    report.write("-" * 50+"\n\n")

    for record in SeqIO.parse(input_file,"fasta") :
         sequence= record.seq

         report.write(f"Sequence ID : {record.id}\n")
         report.write(f"Description : {record.description}\n")
         report.write(f"DNA Length  : {len(sequence)} bp\n")
         report.write(f"Sequence    :\n{sequence}\n\n")

         report.write("Restriction Enzyme Analysis\n")
         report.write("-" * 40 + "\n")


    for enzyme in enzymes:
        positions=enzyme.search(sequence)
        report.write(f"\nEnzyme : {enzyme.__name__}\n")
        report.write(f"Recognition Site : {enzyme.site}\n")

        if positions:
            report.write(f"Number of Cut Sites : {len(positions)}\n")
            report.write("Cut Positions : ")

            for p in positions:
                report.write(str(p)+"")
                report.write("\n")

        fragments = []
        previous = 0
        for p in positions:
            fragments.append(p-previous)
            previous = p

            fragments.append(len(sequence)-previous)
            report.write("Fragment Sizes : ")
        for fragment in fragments:
            report.write(str(fragment) + "bp")
            report.write("\n")
        else:
            report.write("No restriction site found.\n")

        report.write("\n")
        report.write("=" * 50)
        report.write("\n\n")

    print("Analysis Complete!")
    print(f"Report saved as '{output_file}'")


