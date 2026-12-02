"""Gene models from the MANE Select GTF, and the mutational opportunities of each gene.

For every gene we need three things:
  1. its coding sequence (CDS, including the stop codon), as a list of genomic positions;
  2. its introns: the transcript span minus every MANE exon (of any gene) +/- EXON_FLANK bp;
  3. "opportunities": how many possible substitutions of each of the 96 trinucleotide
     channels fall in each class (synonymous / missense / nonsense) or in the introns.

Coordinates are 1-based and inclusive throughout, as in GTF and VCF.
`genome` is anything with a pysam.FastaFile-style method fetch(chrom, start0, end0)
(0-based, end-exclusive).
"""
import gzip
import re
from collections import Counter

import numpy as np

from .genetics import COMP, channel, snv_class, translate

EXON_FLANK = 10          # bp either side of an exon excluded from introns (splice sites)
CLASSES = ["synonymous", "missense", "nonsense"]
PRIMARY_CHROM = re.compile(r"^chr([0-9]+|X|Y)$")   # MANE also places some genes on alt/fix patches


def read_mane_gtf(path):
    """Read the MANE GTF. Returns
    transcripts: {gene_name: {"chrom", "strand", "start", "end", "cds": [(s, e), ...]}}
    exons:       {chrom: [(s, e), ...]}  every MANE Select exon, used to mask introns.
    Only MANE_Select transcripts on chr1-22, X, Y are used (not MANE Plus Clinical,
    not the copies on alt/fix patch contigs, which would overwrite the primary entry)."""
    transcripts, exons = {}, {}
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            chrom, _, feature, start, end, _, strand, _, attrs = line.rstrip("\n").split("\t")
            if 'tag "MANE_Select"' not in attrs or not PRIMARY_CHROM.match(chrom):
                continue
            start, end = int(start), int(end)
            name = re.search(r'gene_name "([^"]+)"', attrs).group(1)
            if feature == "transcript":
                transcripts[name] = {"chrom": chrom, "strand": strand,
                                     "start": start, "end": end, "cds": []}
            elif feature == "exon":
                exons.setdefault(chrom, []).append((start, end))
            elif feature in ("CDS", "stop_codon"):
                transcripts[name]["cds"].append((start, end))
    return transcripts, exons


def cds_positions(tx):
    """Genomic positions of the CDS in coding order (5' to 3' of the transcript)."""
    pos = sorted({p for s, e in tx["cds"] for p in range(s, e + 1)})
    return pos if tx["strand"] == "+" else pos[::-1]


def cds_sequence(tx, genome):
    """Coding-strand CDS sequence."""
    pos = cds_positions(tx)
    lo, hi = min(pos), max(pos)
    region = genome.fetch(tx["chrom"], lo - 1, hi).upper()
    seq = "".join(region[p - lo] for p in pos)
    if tx["strand"] == "-":
        seq = "".join(COMP[b] for b in seq)        # positions already reversed
    return seq


def check_cds(seq):
    """A usable CDS starts with ATG, is a whole number of codons, and has exactly one stop,
    at the end."""
    protein = translate(seq)
    return (len(seq) % 3 == 0 and seq[:3] == "ATG"
            and protein.endswith("*") and "*" not in protein[:-1])


def coding_sites(tx, genome):
    """Every possible coding SNV of the gene: one row per (position, alternative base).
    Returns a list of dicts with genomic pos/ref/alt, channel (0-95) and class."""
    pos = cds_positions(tx)
    seq = cds_sequence(tx, genome)
    rows = []
    for i, p in enumerate(pos):
        codon = seq[3 * (i // 3): 3 * (i // 3) + 3]
        tri = genome.fetch(tx["chrom"], p - 2, p + 1).upper()     # forward strand, p-1..p+1
        for alt in "ACGT":
            if alt == tri[1]:
                continue
            coding_alt = alt if tx["strand"] == "+" else COMP[alt]
            rows.append({"chrom": tx["chrom"], "pos": p, "ref": tri[1], "alt": alt,
                         "channel": channel(tri, alt),
                         "class": snv_class(codon, i % 3, coding_alt)})
    return rows


def subtract_intervals(start, end, holes):
    """The parts of [start, end] not covered by any (s, e) in holes."""
    out, cur = [], start
    for s, e in sorted(holes):
        if e < cur or s > end:
            continue
        if s > cur:
            out.append((cur, s - 1))
        cur = max(cur, e + 1)
    if cur <= end:
        out.append((cur, end))
    return out


def intron_intervals(tx, all_exons):
    """Transcript span minus every MANE exon on the chromosome (+/- EXON_FLANK)."""
    holes = [(s - EXON_FLANK, e + EXON_FLANK) for s, e in all_exons.get(tx["chrom"], [])
             if e + EXON_FLANK >= tx["start"] and s - EXON_FLANK <= tx["end"]]
    return subtract_intervals(tx["start"], tx["end"], holes)


def intron_opportunities(chrom, intervals, genome):
    """Possible substitutions per channel (length-96 array) over the intron intervals."""
    tri_counts = Counter()
    for s, e in intervals:
        seq = genome.fetch(chrom, s - 2, e + 1).upper()     # 1 bp padding each side
        tri_counts.update(seq[i:i + 3] for i in range(len(seq) - 2))
    opp = np.zeros(96)
    for tri, n in tri_counts.items():
        for alt in "ACGT":
            ch = channel(tri, alt)          # None for alt == ref or N in context
            if ch is not None:
                opp[ch] += n
    return opp


def coding_opportunities(sites):
    """Possible substitutions per channel for each class, from the coding_sites() rows.
    Returns {class: length-96 array}. stop_lost sites are not counted."""
    opp = {c: np.zeros(96) for c in CLASSES}
    for r in sites:
        if r["class"] in opp and r["channel"] is not None:
            opp[r["class"]][r["channel"]] += 1
    return opp
