from idlelib.searchengine import search_reverse
from traceback import print_tb

from Bio import Entrez , SeqIO
from Bio.SeqRecord import SeqRecord
from pathlib import Path
import time

Entrez.email = "nidhaanpathak@gmail.com"

output_folder = Path("sequence")
output_folder.mkdir(exist_ok=True)

species_list = [
    "Homo sapiens",
    "Pan troglodytes",
    "Pan paniscus",
    "Gorilla gorilla",
    "Pongo abelii",
    "Macaca mulatta",
    "Macaca fascicularis",
    "Papio anubis"
]

records = []

for species in species_list:
 print(f"\nSearching NCBI for :  {species}")

 query = (
     f'"{species}"[Organism] AND '
     f'COX1[Gene] AND mitochondrion[filter]'
 )

 try:
     with Entrez.esearch(
         db="nucleotide",
         term=query,
         retmax=10
     ) as handle :
         search_result=Entrez.read(handle)

     ids = search_result["IdList"]

     if not ids:
         print("No record found for this search .")
         continue

     found_record=False

     for record_id in ids :
         with Entrez.efetch(
             db="nucleotide",
             id=record_id,
             rettype="gb",
             retmode="text"
         ) as handle :
            gb_record=SeqIO.read(handle,"genbank")

         for feature in gb_record.features:
             if feature. type != "CDS":
                 continue
             gene = feature.qualifiers.get("gene",[""])[0].upper()
             product =  feature.qualifiers.get("product",[""])[0].lower()

             if gene != "COX1" and "cytochrome c oxidase subunit i" not in product:
                 continue
             dna = feature.extract(gb_record.seq)

             if not 500 <= len(dna) <= 2000:
                continue
             new_record = SeqRecord(
                 dna,
                 id=species.replace(" ","_"),
                 description=f"COX1 from NCBI record {gb_record.id}"
             )

             records.append(new_record)
             print(
                 f"Downloaded : {species} | "
                 f"Record : {gb_record.id} | "
                 f"length : {len(dna)} bp "
             )

             found_record = True
             break
         if found_record:
            break

         if not found_record:
          print("No suitable annotated COX1 coding sequence found . ")

         time.sleep(0.4)

 except Exception as error:
         print(f"could not retrieve {species}: {error}")

 if records :
     output_file = output_folder/ "primates_coi.fasta"
     SeqIO.write(records,output_file,"fasta")

     print("\nsequence retrieval finished .")
     print("sequence saved : " , output_file )
 else:
     print("\nNo sequence were retrieved .Check the search or network")




