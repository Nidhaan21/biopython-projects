from Bio.Seq import Seq
dna=Seq("ATGCGATCGATCGATCGATCGATCGATCG")
print(len(dna))
## fro no of ATGC
print(dna.count("A"))
print(dna.count("T"))
print(dna.count("G"))
print(dna.count("C"))
##for GC%
gc= dna.count("G")+dna.count("C")/len(dna)*100
print(gc)
#FOR AT%
at= dna.count("A")+dna.count("T")/len(dna)*100
print(at)
##print r dna
rdna=dna.reverse_complement()
print(rdna)
##Convert DNA → RNA
rna=dna.transcribe()
print(rna)
##Convert DNA → protein
protein=dna.translate()
print(protein)
with open("result.txt","w") as file:

    file.write("DNA Analysis\n")

    file.write(f"Length : {len(dna)}\n")

    file.write(f"A : {dna.count('A')}\n")

    file.write(f"T : {dna.count('T')}\n")

    file.write(f"G : {dna.count('G')}\n")

    file.write(f"C : {dna.count('C')}\n")

    file.write(f"GC% : {gc}\n")

    file.write(f"AT% : {at}\n")

    file.write(f"RNA : {rna}\n")

    file.write(f"Protein : {protein}\n")

