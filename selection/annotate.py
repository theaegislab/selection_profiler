"""Assign observed mutations to a class within one gene.

A mutation table has one row per mutation with columns chrom, pos, ref, alt (VCF style).
Labels:
  synonymous / missense / nonsense / stop_lost   SNV in the CDS (from the coding-site table)
  frameshift                                     indel in the CDS, length not a multiple of 3
  inframe                                        indel in the CDS, length a multiple of 3 (unused)
  intron_snv / intron_indel                      in the gene's introns
  (no label)                                     anything else, e.g. UTR or splice region

The position of an indel is taken as POS + 1: for a deletion, the first deleted base; for
an insertion, the base right after the insertion point. (VCF indels carry one unmutated
anchor base at POS.)
"""
import numpy as np
import pandas as pd


def is_snv(df):
    return (df["ref"].str.len() == 1) & (df["alt"].str.len() == 1)


def in_intervals(positions, intervals):
    """Boolean array: is each position inside one of the sorted, non-overlapping
    1-based inclusive intervals?"""
    positions = np.asarray(positions)
    if len(intervals) == 0:
        return np.zeros(len(positions), bool)
    starts = np.array([s for s, _ in intervals])
    ends = np.array([e for _, e in intervals])
    i = np.searchsorted(starts, positions, side="right") - 1
    return (i >= 0) & (positions <= ends[np.clip(i, 0, None)])


def label_mutations(muts, coding_sites, introns):
    """Label the mutations of one gene (muts already restricted to its chromosome).

    coding_sites: DataFrame with columns pos, alt, class (from genes.coding_sites)
    introns:      list of (start, end)
    Returns a copy of muts with a 'label' column (NaN = not counted)."""
    muts = muts.copy()
    if muts.empty:                      # a gene with no mutations in its span
        return muts.assign(label=pd.Series(dtype=object), indel_length=pd.Series(dtype=int))
    snv = is_snv(muts).to_numpy()
    site = np.where(snv, muts["pos"], muts["pos"] + 1)
    label = pd.Series(np.nan, index=muts.index, dtype=object)

    # coding SNVs: look up (pos, alt) in the table of all possible coding SNVs
    lookup = dict(zip(zip(coding_sites["pos"], coding_sites["alt"]), coding_sites["class"]))
    coding_label = [lookup.get((p, a)) for p, a in zip(muts["pos"], muts["alt"])]
    label[snv] = np.array(coding_label, dtype=object)[snv]

    # coding indels
    indel_len = (muts["ref"].str.len() - muts["alt"].str.len()).abs().to_numpy(dtype=int)
    in_cds = np.isin(site, coding_sites["pos"].to_numpy())
    label[~snv & in_cds & (indel_len % 3 != 0)] = "frameshift"
    label[~snv & in_cds & (indel_len % 3 == 0)] = "inframe"

    # introns
    intronic = in_intervals(site, introns)
    label[snv & intronic] = "intron_snv"
    label[~snv & intronic] = "intron_indel"

    muts["label"] = label.to_numpy()
    muts["indel_length"] = np.where(snv, 0, indel_len)
    return muts
