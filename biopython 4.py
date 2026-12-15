from Bio import Entrez

Entrez.email = "nidhaanpathak@gmail.com"

handle = Entrez.efetch(
    db="nucleotide",
    id="NM_000207",
    rettype="fasta",
    retmode="text"
)

sequence = handle.read()

print(sequence)

with open("insulin.fasta", "w") as file:
    file.write(sequence)

print("Sequence saved!")


from Bio import Entrez

Entrez.email = "nidhaanpathak@gmail.com"

handle = Entrez.esearch(
    db="nucleotide",
    term="Homo sapiens insulin"
)

record = Entrez.read(handle)

print(record["IdList"])
