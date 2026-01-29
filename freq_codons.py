from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Data import CodonTable
from collections import Counter
import gzip
import requests
import json

"""
Python code to generate a dictionary of the most recent codons used in Nematostella vectensis,
derived from recent transcriptome data. Trascriptome data sourced from https://nematostella.jgi.doe.gov/
"""

def freq_codons():
    """ Returns dictionary (best_codon) containing the most freqeuently used codon for each amino acid based on recent
    transcriptome data from Nematostalla vectensis.

    :param: none
    :type: N/A
    :return: Most freqeuently used codon for each aa in N. vectensis
    :rtype: best_codon[aa][codon], dict
    """

    # Generate dict paring codons with corresponding amino acids
    codon_table = {
        "UUU": "F", "UUC": "F", "UUA": "L", "UUG": "L",
        "UCU": "S", "UCC": "S", "UCA": "S", "UCG": "S",
        "UAU": "Y", "UAC": "Y", "UAA": "*", "UAG": "*",
        "UGU": "C", "UGC": "C", "UGA": "*", "UGG": "W",
        "CUU": "L", "CUC": "L", "CUA": "L", "CUG": "L",
        "CCU": "P", "CCC": "P", "CCA": "P", "CCG": "P",
        "CAU": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
        "CGU": "R", "CGC": "R", "CGA": "R", "CGG": "R",
        "AUU": "I", "AUC": "I", "AUA": "I", "AUG": "M",
        "ACU": "T", "ACC": "T", "ACA": "T", "ACG": "T",
        "AAU": "N", "AAC": "N", "AAA": "K", "AAG": "K",
        "AGU": "S", "AGC": "S", "AGA": "R", "AGG": "R",
        "GUU": "V", "GUC": "V", "GUA": "V", "GUG": "V",
        "GCU": "A", "GCC": "A", "GCA": "A", "GCG": "A",
        "GAU": "D", "GAC": "D", "GAA": "E", "GAG": "E",
        "GGU": "G", "GGC": "G", "GGA": "G", "GGG": "G",
    }

    if not check_table(codon_table):
        return

    # Get codon usage data on N vectensis from transcriptome using new_codon_counts function
    codon_counts = new_codon_counts()

    # Creat new dictionry for codon frequencies
    codon_freqs = {}
    total_codons = sum(codon_counts.values())
    for codon, count in codon_counts.items():
        codon_freqs[codon] = count/total_codons


    # Build most common codon for each amino acid in N vectensis data
    best_codon = {}
    for codon, freq in codon_freqs.items():
        aa = codon_table.get(codon.replace('T', 'U'))
        if aa is None:
            continue
        if aa not in best_codon or freq > codon_freqs[best_codon[aa]]:
            best_codon[aa] = codon

    number = 0
    for _ in best_codon:
        number += 1
    print(best_codon)
    print(number)

    return best_codon

def check_table(codon_table):
    """ Prints mistakes in codon table (table)

    :param: A codon table pairing RNA codons (ex: "UUU") with corresponding amino acids (ex: "K")
    :type: dict
    :return: Prints any mismatches found in codon table. Returns False mismatches found, else returns True
    :rtype: bool
    """
        # Get codon table object from bio.data
    standard_table = CodonTable.unambiguous_rna_by_name["Standard"]

    # Make a copy of the forward_table dictionary attribute, which has no stop codons
    bio_codon_table = standard_table.forward_table.copy()

    # Add stop codons to the bio_codon_table dictionary
    for stop in standard_table.stop_codons:
        bio_codon_table[stop] = '*'

    # Compare your codon_table to the biophython codon table (bio_codon_table)

    mismatches = 0

    for codon, aa in codon_table.items():
        try:
            assert bio_codon_table[codon] == aa, f"Mismatch for {aa} → {codon}"
        except AssertionError:
            mismatches += 1

    if mismatches == 0:
        return True
    else:
        return False

def new_codon_counts():
    """ Returns the codon count for Nematostalla vectensis based on transcriptome data.

    :param: none
    :type: none
    :return: Count for each codon
    :rtype: codon_freqs[codon][count]
    """
    # Initialize transcriptome fasta - downloaded from https://nematostella.jgi.doe.gov/
    fasta_path = "transcripts.Nemve1FilteredModels1.fasta.gz"

    # Initialize codon_counter
    codon_counts = Counter()

    # Iterate through records in file to get codon counts for each transcript. Record counts in codon_counts
    with gzip.open(fasta_path, "rt") as handle:
        count = 0
        for record in SeqIO.parse(handle, "fasta"):
            count += 1
            seq = str(record.seq).upper()
            for i in range(0, len(seq) - 2, 3):
                codon = seq[i:i+3]
                if len(codon) == 3 and "N" not in codon:
                    codon_counts[codon] += 1

        print(f"Total Transcripts: {count}")

    return codon_counts


#Main execution
if __name__ == "__main__":
    # Make optimized codon table for most feq codons used by N. vectensis
    codon_table = freq_codons()

    with open("frequent_codons.json", "w") as f:
        json.dump(codon_table, f, indent=4)
