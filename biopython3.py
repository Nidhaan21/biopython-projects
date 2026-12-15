from Bio import Entrez

Entrez.email = "nidhaanpathak@gmail.com"

handle = Entrez.efetch(
    db="nucleotide",
    id="NM_001126112",
    rettype="fasta",
    retmode="text"
)

print(handle.read())

