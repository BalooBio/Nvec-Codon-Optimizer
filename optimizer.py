import sys
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Data import CodonTable
from collections import Counter
import gzip
import requests

"""
Python code to generate a codon optimized gene for translation in Nematostella vectensis.
Uses the most frequent codon for each amino acid, derived from transcriptome data using supporting functions in codon_frequency.py
Trascriptome data sourced from https://nematostella.jgi.doe.gov/
"""

freq_codons = {
    "M": "ATG", # Methionine
    "V": "GTG", # Valine
    "S": "TCA", # Serine
    "N": "AAC", # Asparagine
    "T": "ACA", # Threonine
    "E": "GAG", # Glutamic Acid
    "A": "GCA", # Alanine
    "F": "TTT", # Phenylalanine
    "P": "CCA", # Proline
    "D": "GAT", # Aspartic Acid
    "I": "ATC", # Isoleucine
    "L": "CTG", # Leucine
    "R": "AGA", # Arginine
    "G": "GGA", # Glycine
    "Q": "CAA", # Glutamine
    "K": "AAA", # Lysine
    "Y": "TAC", # Tyrosine
    "C": "TGT", # Cysteine
    "W": "TGG", # Tryptophan
    "H": "CAC", # Histidine
    "*": "TGA"  # Stop
}

# Read protein sequence from FASTA
def read_protein_fasta(filepath):
    # SeqIO.parse retruns a generator, so need to make it into a list
    records = list(SeqIO.parse(filepath, "fasta"))
    if not records:
        raise ValueError("No records found in FASTA file")
    if len(records) > 1:
        print("Warning: More that one sequence record in file. Useing the first.")
    return str(records[0].seq)

# Back-translate
def back_translate(protein_seq, freq_codons):
    return ''.join([freq_codons[aa] for aa in protein_seq])

# Check that optimized sequence creates original protien
def check_seq(seq, original_protein):
    # Convert seq to Seq object to use translate method
    seq = Seq(seq)
    protein = seq.translate(to_stop=False)

    # Cannot call Seq object, so need to extract string
    str_protein = str(protein)
    for aa in range(len(protein)):
        assert str_protein[aa] == original_protein[aa], f"Mismatch at position {aa}, for {str_protein[aa]} → {original_protein[aa]}"


#Main execution
if __name__ == "__main__":
    # Make sure file name was provided in the command line
    if len(sys.argv) < 3:
        print("Usage: python optimizer.py protien_seq.fa output_file_name")

    input = sys.argv[1]
    output_name = sys.argv[2]

    # Get protein sequence you want to optimize
    protein_seq = read_protein_fasta(input)

    # Back translate using optimized codon table
    dna_seq = back_translate(protein_seq, freq_codons)

    # Check that optimized sequence creates original protien
    check_seq(dna_seq, protein_seq)

    # Print optimized sequence and save as new fasta file
    fasta_str = f">{input} optimied\n" + dna_seq
    print(fasta_str)
    with open(output_name, "w") as fasta_file:
        fasta_file.write(fasta_str)
