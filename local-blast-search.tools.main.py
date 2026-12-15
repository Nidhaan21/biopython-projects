from Bio import SeqIO
import os
print("current folder")
print(os.getcwd())

print("=" * 60 )
print("Local Blast -like search tool")
print("=" * 60)

def load_fasta(filename):

    if not os.path.exists(filename):
        print(f"Error :{filename} not found ! ")
        exit()

    record = SeqIO.read(filename,"fasta")
    return record

def calculate_similarity(seq1 ,seq2) :

    matches = 0
    mismatches = 0
    for a ,b in zip(seq1 ,seq2 ):
        if a==b:
            matches+=1
        else:
            mismatches+=1
    similarity =(matches/ len(seq1))*100
    return matches,mismatches,similarity

def search_sequence(database , query ):
    db =str(database.seq).upper()
    q = str(query .seq).upper()

    best_similarity = 0
    best_position = -1
    best_sequence = " "
    best_matches = 0
    best_mismatches = 0

    for i in range(len(db) - len (q) + 1):
        window = db[i:i + len(q)]
        matches,mismatche,similarity = calculate_similarity(window ,q)

        if similarity > best_similarity :
            best_similarity = similarity
            best_position =i+1
            best_sequence =window
            best_matches = matches
            best_mismatches = mismatche

    return (
        best_position,
        best_sequence,
        best_matches,
        best_mismatches,
        best_similarity
    )

def save_report (databases , query ,result ) :

    position,sequence,matches ,mismatches , similarity = result
    with open ("blast_report.txt","w") as report :
        report.write("=" * 60 +"\n")
        report.write("Local Blast Report \n")
        report.write("=" * 60 +"\n\n")
        report.write(f"Database ID : {databases.id}\n")
        report.write(f"Database length : {len(databases.seq)}\n")
        report.write((f"Query ID : {query.id}\n"))
        report.write(f"Query length : {len(query.seq)}\n")
        report.write(f"Best Position : {position}\n ")
        report.write(f" Matches : {matches}\n")
        report.write(f"Mismatches : {mismatches}\n")
        report.write(f"Similarity : {similarity : .2f}%\n")

database = load_fasta("database.fasta")
query = load_fasta("query.fasta")
print("\nDatabase Information ")
print("-" * 30)
print("ID :",database .id)
print("Length :", len(database.seq),"bp")

print("\nquery Information ")
print("-" * 30)
print("ID :",query .id)
print("Length :", len(query.seq),"bp")

print("Searching.......")

result = search_sequence(database,query)
position ,sequence ,matches , mismatches ,similarity = result

print("\nBest Match Found ")
print("-" * 30)
print("Position :", position)
print("Matched Sequence :", sequence)
print("Matches :", matches)
print("Mismatches :", mismatches)
print(f"Similarity : {similarity:.2f}%")

save_report(database, query, result)

print("\nReport saved as blast_report.txt")
print("=" * 60)

