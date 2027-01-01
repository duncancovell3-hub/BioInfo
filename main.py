from dataclasses import dataclass

@dataclass
class Findings:
    codon_position: int
    base_position: int
    amino_acid_1: str
    amino_acid_2: str
    base_1: str
    base_2: str


CODON_TABLE = {
    "AAA": "K", "AAC": "N", "AAG": "K", "AAT": "N",
    "ACA": "T", "ACC": "T", "ACG": "T", "ACT": "T",
    "AGA": "R", "AGC": "S", "AGG": "R", "AGT": "S",
    "ATA": "I", "ATC": "I", "ATG": "M", "ATT": "I",
    "CAA": "Q", "CAC": "H", "CAG": "Q", "CAT": "H",
    "CCA": "P", "CCC": "P", "CCG": "P", "CCT": "P",
    "CGA": "R", "CGC": "R", "CGG": "R", "CGT": "R",
    "CTA": "L", "CTC": "L", "CTG": "L", "CTT": "L",
    "GAA": "E", "GAC": "D", "GAG": "E", "GAT": "D",
    "GCA": "A", "GCC": "A", "GCG": "A", "GCT": "A",
    "GGA": "G", "GGC": "G", "GGG": "G", "GGT": "G",
    "GTA": "V", "GTC": "V", "GTG": "V", "GTT": "V",
    "TAA": "*", "TAC": "Y", "TAG": "*", "TAT": "Y",
    "TCA": "S", "TCC": "S", "TCG": "S", "TCT": "S",
    "TGA": "*", "TGC": "C", "TGG": "W", "TGT": "C",
    "TTA": "L", "TTC": "F", "TTG": "L", "TTT": "F",
}

AMINO_TABLE = {
    "F": "Phe", "L": "Leu", "I": "Ile", "M": "Met", "V": "Val",
    "S": "Ser", "P": "Pro", "T": "Thr", "A": "Ala", "Y": "Tyr",
    "*": "Ter", "H": "His", "Q": "Gln", "N": "Asn", "K": "Lys",
    "D": "Asp", "E": "Glu", "C": "Cys", "W": "Trp", "R": "Arg",
    "G": "Gly"
}

def input_validation(SEQ_1, SEQ_2):
    shortest_codons = 0

    SEQ_1 = SEQ_1.upper().strip()
    SEQ_2 = SEQ_2.upper().strip()

    if not set(SEQ_1) <= {'A','G','T','C','N'}:
        raise ValueError(f"{set(SEQ_1) - {'A','G','T','C','N'}} is/are not (a) valid character(s)")

    if not set(SEQ_2) <= {'A','G','T','C','N'}:
        raise ValueError(f"{set(SEQ_2) - {'A','G','T','C','N'}} is/are not (a) valid character(s)")

    base_length_SEQ_1 = len(SEQ_1)
    base_length_SEQ_2 = len(SEQ_2)
    codon_length_SEQ_1 = base_length_SEQ_1 // 3
    codon_length_SEQ_2 = base_length_SEQ_2 // 3

    if base_length_SEQ_1 < 3 or base_length_SEQ_2 < 3:
        print("Both DNA sequences must be 3 bases or more.\n")
        return

    if codon_length_SEQ_1 != codon_length_SEQ_2:
        print("DNA sequences are of unequal length. Algorithm will only go up to the DNA with the smallest codon length. ")

    if codon_length_SEQ_1 <= codon_length_SEQ_2:
        shortest_codons = codon_length_SEQ_1

    else:
        shortest_codons = codon_length_SEQ_2

    return shortest_codons

def dna_to_protein(SEQ_1, SEQ_2, shortest_codons):
    seq_1_amino_acids = ""
    seq_2_amino_acids = ""

    for i in range(0, shortest_codons):
        seq_1_bases = ""
        seq_2_bases = ""

        for j in range(3):
            pos = i*3+j
            # if SEQ_1[pos] == 'N' or SEQ_2[pos] == 'N':

            seq_1_bases += SEQ_1[pos]
            seq_2_bases += SEQ_2[pos]

        seq_1_amino_acids += CODON_TABLE[seq_1_bases]
        seq_2_amino_acids += CODON_TABLE[seq_2_bases]

    return seq_1_amino_acids, seq_2_amino_acids

def reporting(SEQ_1, SEQ_2, seq_1_amino_acids, seq_2_amino_acids):
    any_diff = False

    for i in range(len(seq_1_amino_acids)):
        bases_diff_loc = []
        bases_diff_one = []
        bases_diff_two = []
        base_diff = False

        for j in range(3):
            pos = i*3+j

            if SEQ_1[pos] != SEQ_2[pos]:
                base_diff = True
                any_diff = True
                bases_diff_loc.append(pos)      #Zero based indexing
                bases_diff_one.append(SEQ_1[pos])
                bases_diff_two.append(SEQ_2[pos])

        amino_diff = seq_1_amino_acids[i] != seq_2_amino_acids[i]
        if base_diff:
            if amino_diff:
                print(f"Sequence one and two have bases that differ in the same location, resulting in a different amino acid.\n")

            else:
                print(f"Sequence one and two have bases that differ in the same location, not resulting in a different amino acid.\n")

            for k in range(len(bases_diff_loc)):
                print(f"Sequence 1 & 2 Location: {bases_diff_loc[k]}\nSequence 1 Base: {bases_diff_one[k]}\nSequence 2 Base: {bases_diff_two[k]}\n")
            print(f"Sequence 1 & 2 Amino Acid Location: {i}\nSequence 1 Amino Acid: {AMINO_TABLE[seq_1_amino_acids[i]]}\nSequence 2 Amino Acid: {AMINO_TABLE[seq_2_amino_acids[i]]}\n")

        if seq_1_amino_acids[i] == "*" or seq_2_amino_acids[i] == "*":
            print(f"Stop codon at location {i} has been reached ending translation.")
            if amino_diff:
                if seq_1_amino_acids[i] == "*":
                    print("Sequence 1 has a mutation that has caused a premature stop codon")
                else:
                    print("Sequence 2 has a mutation that has caused a premature stop codon")      
            break
    if not any_diff:
        print("Both DNA are identical")

def main(SEQ_1, SEQ_2):
    shortest_codons = input_validation(SEQ_1, SEQ_2)

    dna_to_protein(shortest_codons)


HBB_DNA_1 = "ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTAAGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAGGGCACCTTTGCCACACTGAGTGAGCTGCACTGTGACAAGCTGCACGTGGATCCTGAGAACTTCAGGCTCCTGGGCAACGTGCTGGTCTGTGTGCTGGCCCATCACTTTGGCAAAGAATTCACCCCACCAGTGCAGGCTGCCTATCAGAAAGTGGTGGCTGGTGTGGCTAATGCCCTGGCCCACAAGTATCACTAA"

HBB_DNA_2 = "ATGGTGCATCTGACTCCTGTGGAGAAGTCTGCCGTTACTGCCCTGTAAGGCAAGGTGAACGTGGATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTCTACCCTTGGACCCAGAGGTTCTTTGAGTCCTTTGGGGATCTGTCCACTCCTGATGCTGTTATGGGCAACCCTAAGGTGAAGGCTCATGGCAAGAAAGTGCTCGGTGCCTTTAGTGATGGCCTGGCTCACCTGGACAACCTCAAGGGCACCTTTGCCACACTGAGTGAGCTGCACTGTGACAAGCTGCACGTGGATCCTGAGAACTTCAGGCTCCTGGGCAACGTGCTGGTCTGTGTGCTGGCCCATCACTTTGGCAAAGAATTCACCCCACCAGTGCAGGCTGCCTATCAGAAAGTGGTGGCTGGTGTGGCTAATGCCCTGGCCCACAAGTATCACTA"

main(HBB_DNA_1, HBB_DNA_2)
