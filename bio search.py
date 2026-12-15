from Bio import Entrez

Entrez.email = "nidhaanpathak@gmail.com"

handle = Entrez.esearch(
    db="nucleotide",
    term="Homo sapiens insulin"
)

record = Entrez.read(handle)

print(record["IdList"])