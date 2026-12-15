from copyreg import constructor

from Bio import SeqIO,Phylo
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.TreeConstruction import (
DistanceCalculator,
DistanceTreeConstructor,
)
from pathlib import Path
import matplotlib.pyplot as plt


BASE_DIR = Path(__file__).resolve().parent
FASTA_FILE = BASE_DIR / "sequences.fasta"
OUTDUT_DIR = BASE_DIR / "output"


OUTDUT_DIR.mkdir(exist_ok=True)

sequence = list(SeqIO.parse(FASTA_FILE,"fasta"))

if len(sequence) < 3:
    raise ValueError("Please provide at least 3 sequence.")

if len({len(record.seq) for record in sequence }) != 1:
    raise ValueError(
        "sequence must have equal length and be aligned first."
    )

print("PHYLOGENETIC ANALySIS TOOL")
print("=" * 45)
print("sequences loaded:", len(sequence))

alignment = MultipleSeqAlignment(sequence)

calculator = DistanceCalculator("identity")
distance_matrix = calculator.get_distance(alignment)

print("\nDistance Matrix ")
print(distance_matrix)

constructor = DistanceTreeConstructor(method="nj")
tree = constructor.nj(distance_matrix)

print("\nPHYLOGENETIC TREE")
Phylo.draw_ascii(tree)

tree_file = OUTDUT_DIR /"phylogenetic_tree.nmk"
Phylo.write(tree, tree_file,"newick")

for clade in tree.get_nonterminals():
    clade.name = None

Phylo.draw(tree)

image_file = OUTDUT_DIR/"phylogenetic tree.png"

fig = plt.figure(figsize=(11,14))
Phylo.draw(tree, do_show=False)
plt.title("Neighbor-Joining Phylogenetic Tree")
plt.tight_layout()
plt.savefig(image_file, dpi=300, bbox_inches="tight")
plt.close(fig)

print("\nAnalysis completed successfully!")
print("tree file:",tree_file)
print("Tree image", image_file)
