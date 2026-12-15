##from itertools import count

from Bio.Seq import Seq
dnas=Seq("agccctccaggacaggctgcatcagaagaggccatcaagcagatcactgtccttctgccatggccctgtggatgcgcctcctgcccctgctggcgctgctggccctctggggacctgacccagccgcagcctttgtgaaccaacacctgtgcggctcacacctggtggaagctctctacctagtgtgcggggaacgaggcttcttctacacacccaagacccgccgggaggcagaggacctgcaggtggggcaggtggagctgggcgggggccctggtgcaggcagcctgcagcccttggccctggaggggtccctgcagaagcgtggcattgtggaacaatgctgtaccagcatctgctccctctaccagctggagaactactgcaactagacgcagcccgcaggcagccccacacccgccgcctcctgcaccgagagagatggaataaagcccttgaaccagc")
def biopython():
    print("Enter 1 for total length of sequence ")
    print("Enter 2 for get the no of A T G C in the  sequence ")
    print("Enter 3 for GC% in  sequence ")
    print("Enter 4 for AT% in  sequence ")
    print("Enter 5 for reverce the copliment in a sequence ")
    print("Enter 6 for convert dna into rna in a sequence ")
    print("Enter 7 for convert dna into protein in a sequence ")
    print("Enter 8 for finding molecular weight in a sequence ")
    print("Enter 9 for Codon counting in a sequence ")
    ch=int(input("enter the no =  "))
    if ch== 1:
       print(len(dnas))
    elif ch == 2:
        print("A =", dnas.count("a"))
        print("T =", dnas.count("t"))
        print("G =", dnas.count("g"))
        print("C =", dnas.count("c"))
    elif ch == 3:
       CS=(dnas.count("g")+dnas.count("c")/len(dnas)*100)
       print(CS)
    elif ch== 4:
        AT=dnas.count("a")+dnas.count("t")/len(dnas)*100
        print(AT)
    elif ch==5:
        Rcdnas = dnas.reverse_complement()
        print(Rcdnas)
    elif ch ==6:
        rna =dnas.transcribe()
        print(rna)
    elif ch == 7:
        protein= dnas.translate()
        print(protein)
    elif ch== 8:
        from Bio.SeqUtils import molecular_weight
        ms= molecular_weight(dnas)
        print(ms)
    elif ch == 9 :
        for i in range(0,len(dnas),3):
            codon = dnas[i:i+3]
            print(codon)

    else:
         print("invalid")


biopython()