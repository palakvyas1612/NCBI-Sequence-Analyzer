from Bio import Entrez, SeqIO
from Bio.SeqUtils import gc_fraction

# Apna email likho
Entrez.email = "palakvyas1612@gmail.com"

# NCBI accession number
accession = input("Enter sequence id: ")

# Sequence fetch karna
handle = Entrez.efetch(
    db="nucleotide",
    id=accession,
    rettype="fasta",
    retmode="text"
)

record = SeqIO.read(handle, "fasta")

print("\nSequence ID:", record.id)
print("Length:", len(record.seq))

# GC Content
gc = gc_fraction(record.seq) * 100
print(f"GC Content: {gc:.2f}%")

# Reverse Complement
rev_comp = record.seq.reverse_complement()
print("\nReverse Complement (first 100 bases):")
print(rev_comp[:100])

# Motif Search
motif = input("Enter motif to search: ")

positions = []

for i in range(len(record.seq) - len(motif) + 1):
    if record.seq[i:i+len(motif)] == motif:
        positions.append(i + 1)

print("\nMotif ATG found at positions:")
print(positions[:20])

# Translation
protein = record.seq.translate()

print("\nProtein Sequence (first 100 amino acids):")
print(protein[:100])