from Bio import SeqIO
from Bio.Blast import NCBIWWW
from Bio.Blast import NCBIXML
import os
import sys
import time


print("=" * 70)
print("NCBI BLASTN SEARCH TOOL")
print("=" * 70)

def load_fasta(filename):
    if not os.path.exists(filename):
        print(f"\nError: {filename} not found!")
        print("Make sure the FASTA file is in the same folder as main.py.")
        sys,exit()
    try:
         record = SeqIO.read(filename,"fasta")

    except ValueError:
        print("\nError: FASTA file is empty or contains invalid data.")
        sys.exit()

    return record

def calculate_identity(hsp):

    if hsp.align_length == 0:
        return 0

    identity = (
        hsp.identities / hsp.align_length
    ) * 100

    return identity

def calculate_coverage(hsp,query_length):

    if query_length == 0:
        return 0
    coverage = (hsp.align_length/ query_length ) * 100

    return min(coverage, 100)

def display_hit(number,alignment,hsp,query_length):
    identity = calculate_identity(hsp)
    coverage = calculate_coverage(hsp,query_length)

    print(f"\nHit {number}")
    print("-" * 60)

    print("Description :", alignment.title)
    print("Accession   :", alignment.accession)

    print(
        f"Identity    : "
        f"{hsp.identities}/{hsp.align_length}"
    )

    print(
        f"Identity %  : "
        f"{identity:.2f}%"
    )

    print(
        f"Coverage %  : "
        f"{coverage:.2f}%"
    )

    print("E-value     :", hsp.expect)
    print("Bit score   :", hsp.bits)

def save_report(query,blast_record):
    with open("blast_record.txt","w") as report:
        report.write("=" * 70 + "\n")
        report.write(" NCBI BLASTN REPORT\n")
        report.write("=" * 70 + "\n\n")

        report.write(
            f"Query ID     : {query.id}\n"
        )

        report.write(
            f"Query Length : {len(query.seq)} bp\n\n"
        )

        report.write(
            "BLAST DATABASE : NCBI nt\n"
        )

        report.write(
            "PROGRAM        : BLASTN\n\n"
        )

        report.write("=" * 70 + "\n")
        report.write("BLAST HITS\n")
        report.write("=" * 70 + "\n")
        if not blast_record.alignments:
            report.write(
                "\nNo significant BLAST hits were found.\n"
            )

            return

        for number, alignment in enumerate(
                blast_record.alignments,
                start=1
        ):
            hsp = alignment.hsps[0]

            identity = calculate_identity(hsp)

            coverage = calculate_coverage(
                hsp,
                len(query.seq)
            )
            report.write(
                f"\nHit {number}\n"
            )

            report.write("-" * 60 + "\n")

            report.write(
                f"Description : "
                f"{alignment.title}\n"
            )

            report.write(
                f"Accession   : "
                f"{alignment.accession}\n"
            )

            report.write(
                f"Identity    : "
                f"{hsp.identities}/"
                f"{hsp.align_length}\n"
            )

            report.write(
                f"Identity %  : "
                f"{identity:.2f}%\n"
            )

            report.write(
                f"Coverage %  : "
                f"{coverage:.2f}%\n"
            )

            report.write(
                f"E-value     : "
                f"{hsp.expect}\n"
            )

            report.write(
                f"Bit score   : "
                f"{hsp.bits}\n"
            )

            report.write(
                f"Query start : "
                f"{hsp.query_start}\n"
            )

            report.write(
                f"Query end   : "
                f"{hsp.query_end}\n"
            )

            report.write(
                f"Subject start : "
                f"{hsp.sbjct_start}\n"
            )

            report.write(
                f"Subject end   : "
                f"{hsp.sbjct_end}\n"
            )

            report.write("\nQuery alignment:\n")

            report.write(
                f"{hsp.query}\n"
            )

            report.write("\nMatch line:\n")

            report.write(
                f"{hsp.match}\n"
            )

            report.write("\nSubject alignment:\n")

            report.write(
                f"{hsp.sbjct}\n"
            )

            report.write("\n")

query_file = "insulin.fasta"

query = load_fasta(query_file)


print("\nQuery Information")
print("-" * 30)

print("ID     :", query.id)
print("Length :", len(query.seq), "bp")

print("\nSequence:")
print(query.seq)

sequence = str(query.seq).upper()

valid_bases = set("ACGTN")

invalid_bases = set(sequence) - valid_bases

if invalid_bases:

    print(
        "\nWarning: Your sequence contains "
        "characters outside A, C, G, T and N:"
    )

    print(invalid_bases)

    print(
        "\nCheck your FASTA before continuing."
    )

    sys.exit()

print("\n" + "=" * 70)
print("Submitting sequence to NCBI BLASTN...")
print("This may take some time.")
print("=" * 70)

try:

    result_handle = NCBIWWW.qblast(
        program="blastn",
        database="nt",
        sequence=query.seq,
        hitlist_size=10,
        expect=10,
        format_type="XML"
    )

except Exception as error:

    print("\nBLAST submission failed.")

    print("Error:", error)

    sys.exit()


print("\nBLAST search completed.")

try:

    blast_record = NCBIXML.read(
        result_handle
    )

except Exception as error:

    print("\nCould not read BLAST result.")

    print("Error:", error)

    sys.exit()

print("\n")
print("=" * 70)
print("                     BLAST RESULTS")
print("=" * 70)

number_of_hits = len(
    blast_record.alignments
)

print(
    f"\nNumber of hits returned: "
    f"{number_of_hits}"
)


if number_of_hits == 0:

    print(
        "\nNo significant BLAST hits found."
    )

else:

    for number, alignment in enumerate(
        blast_record.alignments,
        start=1
    ):

        hsp = alignment.hsps[0]

        display_hit(
            number,
            alignment,
            hsp,
            len(query.seq)
        )

save_report(
    query,
    blast_record
)


print("\n" + "=" * 70)
print("Report saved as: blast_report.txt")
print("=" * 70)

print("\nProgram completed successfully.")