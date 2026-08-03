from logging import exception

from Bio import  SeqIO
import os


def basic_information(record):
 print("="*60)
 print(" Genbank Explorer ")
 print("=" * 60)

file_name=input("enter the name of genbank file (eg - xyz.gb) :  ")
if not os.path.exists(file_name):
    print("file is not found ")
    exit()

record = SeqIO.read(file_name,"genbank")

print("\nbasic information ")
print("-"*60)
print("ID : " , record.id)
print("Name : " , record.name)
print("Description : " , record.description )
organism = record.annotations.get("organism","unknow")

print("Organism : " , organism)

print("Sequence Length :",len(record.seq),"bp")

try:
  print("\nFirst 100 Bases ")
  print(record.seq[:100])
except Exception:
    print("\nsequence data is not available in this genbank file")


def feature_summery(record):

 print("\n" + "="  * 60)
 print("FEATURE SUMMARY")
 print("=" * 80 )

feature_count={}
for feature in record.features :
    feature_type = feature.type

    if feature_type in feature_count:
        feature_count[feature_type]+=1
    else:
        feature_count[feature_type]=1
for feature_type , count in feature_count.items():
    print(f"{feature_type :20} : {count}")

print(" \ntotal Feature ")
print(len(record.features))


gene_count = 0
for feature in record.features:
    if feature.type == "gene":
        gene_count += 1
    if gene_count < 20 :
        break
def gene_informatin(recod):
 print("\n" + "=" * 60)
print("GENE INFORMATION")
print("="*60)

gene_count = 0
for feature in record.features :
    if feature.type == "gene" :
        gene_count+=1

        gene_name= feature.qualifiers.get("gene",["unknow"])[0]
        print(f"\nGene : {gene_count}")
        print(f"\nGene Name : {gene_name}")
        print(f"Location : {feature.location}")

if feature.location.strand == 1:
        print("Strand  : forward (+) ")
elif feature.location.strand == -1 :
        print("Strand  : Reverse (-) ")
else:
        print("Stand Unknown ")



protein_count = 0
for feature in record.features:
    if feature.type == "CDS":
        protein_count += 1
    if protein_count < 20 :
        break
def show_protein (record):
 print("\n" + "=" * 60)
print("PROTEIN INFORMATION")
print("="*60)

protein_count = 0
for feature in record.features :
    if feature.type == "CDS" :
        protein_count+=1

        protein= feature.qualifiers.get("product",["unknow"])[0]
        print(f"\nProtein : {protein_count}")
        print(f"\nProtein Name : {protein}")
        print(f"Location : {feature.location}")


def search_gene(record):

    print("\n" + "=" * 60)
    print("GENE SEARCH")
    print("=" * 60)

gene_to_search =input("Enter the Gene Name : ").strip()

found = False

for feature in record.features:
    if feature.type == "gene":
        gene_name=feature.qualifiers.get("gene",[""])[0]
        if gene_name.lower()== gene_to_search.lower():

            found = True
            print("\nGene Found!")
            print("Gene Name :", gene_name)

            start = int(feature.location.start)
            end = int(feature.location.end)

            print("Start     :", start)
            print("End       :", end)

            if feature.location.strand == 1:
                print("Strand    : Forward (+)")
            elif feature.location.strand == -1:
                print("Strand    : Reverse (-)")
            else:
                print("Strand    : Unknown")

            break
if not found:
        print("Gene Not Found ")

def calculate_gc(record):

 print("\n" + "=" * 60)
print("GC CONTENT")
print("=" * 60)

try:
    sequence =str(record.seq).upper()
    g = sequence.count("g")
    c = sequence.count("c")
    gc= ((g+c)/len(sequence))*100

    print("G Count :", g)
    print("C Count :", c)
    print(f"GC Content : {gc:.2f}%")

except Exception:
    gc= None

def save_report(report):

 output_file = os.path.splitext(file_name)[0] + "genbankreport.txt"

 with open(output_file, "w") as report:

    report.write("=" * 60 + "\n")
    report.write("GENBANK EXPLORER REPORT\n")
    report.write("=" * 60 + "\n\n")

    report.write(f"ID : {record.id}\n")
    report.write(f"Name : {record.name}\n")
    report.write(f"Description : {record.description}\n")
    report.write(f"Organism : {organism}\n")

    try:
        report.write(f"Sequence Length : {len(record.seq)} bp\n")
    except:
        report.write("Sequence Length : Not Available\n")

    report.write("\nFEATURE SUMMARY\n")
    report.write("-" * 40 + "\n")

    for feature_type, count in feature_count.items():
        report.write(f"{feature_type:20} : {count}\n")

    report.write("\n")

    if gc is not None:
        report.write(f"GC Content : {gc:.2f}%\n")

    report.write(f"Total Features : {len(record.features)}\n")
    report.write(f"Genes Displayed : {gene_count}\n")
    report.write(f"Proteins Displayed : {protein_count}\n")

    print("\n" + "=" * 60)
    print("REPORT SAVED SUCCESSFULLY")
    print("Output File :", output_file)
    print("=" * 60)


##record = load_genbank()
basic_information(record)
feature_summery(record)
gene_informatin(record)
show_protein(record)
search_gene(record)
calculate_gc(record)
save_report(record)