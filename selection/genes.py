"""Gene models from the MANE Select GTF, and the mutational opportunities of each gene.

For every gene we need three things:
  1. its coding sequence (CDS, including the stop codon), as a list of genomic positions;
  2. its introns: the transcript span minus every MANE exon (of any gene) +/- EXON_FLANK bp;
  3. "opportunities": how many possible substitutions of each of the 96 trinucleotide
     channels fall in each class (synonymous / missense / nonsense) or in the introns;
     and, for indels, how many homopolymer runs of each length class start in the CDS or
     in the introns (see run_opportunities).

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
MAX_RUN = 8              # homopolymer run-length classes 1, 2, ..., 7 and >= 8
RUN_CLASSES = [f"run{n}" for n in range(1, MAX_RUN + 1)]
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
    """A usable CDS is a whole number of codons and has exactly one stop, at the end.
    The start codon is not required to be ATG: MANE uses non-AUG (CUG) starts for e.g. MYC,
    VEGFA and WT1. A change at the start codon is classed like any other codon change."""
    protein = translate(seq)
    return (len(seq) % 3 == 0 and len(seq) >= 6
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


# ------------------------------------------------------------------------- indel context
# Indel rates depend strongly on the homopolymer run they occur in (polymerase slippage),
# and introns contain many more long runs than coding sequence. So, as SNVs have 96
# trinucleotide channels, indels have run-length classes: a run is a maximal stretch of one
# base (length 1 = an ordinary base), classed 1..7 or >= 8 (class index 0..7).
# VCF indels are left-aligned, so an indel in a run is placed at the run's first base
# (POS + 1). Each run is therefore one opportunity, counted where it starts. Runs are read
# on the forward strand, so a gene and its reverse complement have the same opportunities.

def homopolymer_runs(seq):
    """(start offsets, lengths) of the maximal single-base runs of seq."""
    a = np.frombuffer(seq.encode(), dtype=np.uint8)
    if len(a) == 0:
        return np.array([], int), np.array([], int)
    starts = np.r_[0, np.flatnonzero(a[1:] != a[:-1]) + 1]
    return starts, np.diff(np.r_[starts, len(a)])


def run_opportunities(chrom, intervals, genome):
    """Length-MAX_RUN array: homopolymer runs, by length class, whose first base lies in
    the (1-based inclusive) intervals. Run lengths are measured on the genome, so a run may
    extend beyond its interval. Runs of N are not counted."""
    opp = np.zeros(MAX_RUN)
    for s, e in merge_intervals(intervals):
        lo = max(1, s - MAX_RUN)                                   # padding: see a run's
        seq = genome.fetch(chrom, lo - 1, e + MAX_RUN).upper()    # true start and length
        starts, lengths = homopolymer_runs(seq)
        pos = starts + lo
        keep = (pos >= s) & (pos <= e) & (np.frombuffer(seq.encode(), np.uint8)[starts] != ord("N"))
        opp += np.bincount(np.minimum(lengths[keep], MAX_RUN) - 1, minlength=MAX_RUN)
    return opp


def run_class(genome, chrom, pos):
    """Run-length class index (0 = length 1, ..., MAX_RUN-1 = length >= MAX_RUN) of the
    homopolymer run containing 1-based pos."""
    lo = max(1, pos - MAX_RUN)
    seq = genome.fetch(chrom, lo - 1, pos + MAX_RUN).upper()
    i = pos - lo
    left = i
    while left > 0 and seq[left - 1] == seq[i]:
        left -= 1
    right = i
    while right < len(seq) - 1 and seq[right + 1] == seq[i]:
        right += 1
    return min(right - left + 1, MAX_RUN) - 1


def merge_intervals(intervals):
    """Sorted, merged (s, e) intervals; touching intervals are joined."""
    out = []
    for s, e in sorted(intervals):
        if out and s <= out[-1][1] + 1:
            out[-1] = (out[-1][0], max(e, out[-1][1]))
        else:
            out.append((s, e))
    return out
