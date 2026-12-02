"""Basic sequence helpers: reverse complement, codon table, 96 trinucleotide channels.

Every function here is small enough to check by eye, and each one is exercised in
tests/test_genetics.py.
"""

COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}

BASES = "TCAG"
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {a + b + c: AMINO[16 * i + 4 * j + k]
               for i, a in enumerate(BASES)
               for j, b in enumerate(BASES)
               for k, c in enumerate(BASES)}


def revcomp(seq):
    return "".join(COMP[b] for b in reversed(seq))


def translate(cds):
    return "".join(CODON_TABLE[cds[i:i + 3]] for i in range(0, len(cds) - 2, 3))


# The 96 channels in the usual pyrimidine-centred notation, e.g. "ACG>T"
# (trinucleotide on the strand where the mutated base is C or T, then the new base).
CHANNELS = [f5 + ref + f3 + ">" + alt
            for ref in "CT"
            for alt in "ACGT" if alt != ref
            for f5 in "ACGT"
            for f3 in "ACGT"]
CHANNEL_INDEX = {c: i for i, c in enumerate(CHANNELS)}


def channel(trinuc, alt):
    """Channel index (0-95) of a substitution, given the forward-strand trinucleotide
    around the mutated base and the forward-strand alternative base.
    Returns None if the context contains anything other than A/C/G/T."""
    trinuc = trinuc.upper()
    if any(b not in "ACGT" for b in trinuc) or alt not in "ACGT" or alt == trinuc[1]:
        return None
    if trinuc[1] in "AG":                      # purine: report on the other strand
        trinuc, alt = revcomp(trinuc), COMP[alt]
    return CHANNEL_INDEX[trinuc + ">" + alt]


def snv_class(codon, pos_in_codon, new_base):
    """Consequence of changing one base of a codon (all on the coding strand).
    Returns 'synonymous', 'missense', 'nonsense' or 'stop_lost'."""
    new_codon = codon[:pos_in_codon] + new_base + codon[pos_in_codon + 1:]
    before, after = CODON_TABLE[codon], CODON_TABLE[new_codon]
    if before == after:
        return "synonymous"
    if before == "*":
        return "stop_lost"
    if after == "*":
        return "nonsense"
    return "missense"
