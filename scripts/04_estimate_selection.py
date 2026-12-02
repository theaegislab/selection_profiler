"""Step 4. Label the mutations of each gene, estimate the neutral background of each cohort,
and run both models for every gene and cohort.

Writes:
  work/labelled_mutations.tsv.gz      every counted mutation, with gene and label (for checking)
  results/selection_all_genes.tsv     gene, cohort, model, class, observed, expected, ratio,
                                      ci_low, ci_high, p_value, reference, observed_reference
  results/cohorts.tsv                 number of tumours per cohort (after exclusion)
  results/excluded_hypermutated.tsv   tumours above config.MAX_MUTATIONS_PER_MB
"""
import glob
import sys
from pathlib import Path

import pandas as pd
import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config
from selection.annotate import label_mutations
from selection.estimate import estimate_all, hypermutated
from selection.genes import run_class
from selection.genetics import channel
from selection.vcf import merge_regions


def load_mutations():
    """All parts of step 3, checking that each sample was processed exactly once."""
    done = [s for f in sorted(glob.glob(str(config.WORK / "mutations" / "*.done")))
            for s in Path(f).read_text().split()]
    samples = pd.read_csv(config.ROOT / "reference" / "tcga_samples.tsv", sep="\t")
    assert sorted(done) == sorted(samples["sample"]), \
        "step 3 incomplete or run twice with different --of: check work/mutations/"
    parts = sorted(glob.glob(str(config.WORK / "mutations" / "*.tsv.gz")))
    return pd.concat([pd.read_csv(p, sep="\t") for p in parts], ignore_index=True), samples


def main():
    genes = pd.read_csv(config.WORK / "genes.tsv", sep="\t")
    sites = pd.read_csv(config.WORK / "coding_sites.tsv.gz", sep="\t")
    introns = pd.read_csv(config.WORK / "introns.tsv", sep="\t")
    opportunities = pd.read_csv(config.WORK / "opportunities.tsv", sep="\t")
    indel_opportunities = pd.read_csv(config.WORK / "indel_opportunities.tsv", sep="\t")
    muts, samples = load_mutations()
    print(f"{len(muts)} mutations in {muts['sample'].nunique()} of {len(samples)} tumours")

    # exclude hypermutated tumours (burden measured over the gene spans step 3 extracted)
    span_bp = sum(e - s + 1 for _, s, e in
                  merge_regions(zip(genes.chrom, genes.start - 1, genes.end)))
    hyper = hypermutated(muts, span_bp, config.MAX_MUTATIONS_PER_MB)
    hyper = hyper.merge(samples[["sample", "project", "cohort"]], on="sample")
    config.RESULTS.mkdir(exist_ok=True)
    hyper.to_csv(config.RESULTS / "excluded_hypermutated.tsv", sep="\t", index=False)
    print(f"excluded {len(hyper)} hypermutated tumours (> {config.MAX_MUTATIONS_PER_MB:g} "
          f"mutations/Mb over {span_bp / 1e6:.1f} Mb), carrying "
          f"{muts['sample'].isin(hyper['sample']).mean():.0%} of all mutations: "
          f"{hyper.groupby('cohort').size().to_dict()}")
    muts = muts[~muts["sample"].isin(hyper["sample"])]
    samples = samples[~samples["sample"].isin(hyper["sample"])]

    labelled = []
    for g in genes.itertuples():
        m = muts[(muts.chrom == g.chrom) & (muts.pos >= g.start - 1) & (muts.pos <= g.end)]
        lab = label_mutations(m, sites[sites.gene == g.gene],
                              list(introns.loc[introns.gene == g.gene, ["start", "end"]]
                                   .itertuples(index=False, name=None)))
        labelled.append(lab.dropna(subset=["label"]).assign(gene=g.gene))
    labelled = pd.concat(labelled, ignore_index=True)

    # trinucleotide channel of each intronic SNV (coding SNVs need none: their expected
    # counts come from the opportunities, not from the observed channels)
    genome = pysam.FastaFile(str(config.REFERENCE_FASTA))
    is_intron_snv = labelled.label == "intron_snv"
    labelled["channel"] = pd.NA
    labelled.loc[is_intron_snv, "channel"] = [
        channel(genome.fetch(c, p - 2, p + 1), a)
        for c, p, a in zip(labelled.chrom[is_intron_snv], labelled.pos[is_intron_snv],
                           labelled.alt[is_intron_snv])]
    n_bad = int((is_intron_snv & labelled.channel.isna()).sum())
    labelled = labelled[~(is_intron_snv & labelled.channel.isna())]      # N in context
    print(f"dropped {n_bad} intronic SNVs with an N in their trinucleotide context")

    # homopolymer run-length class of each indel, at its first affected base (POS + 1);
    # used for intronic indels (the background), kept for coding ones for checking
    is_indel = labelled.label.isin(["intron_indel", "frameshift", "inframe"])
    labelled["run_class"] = pd.NA
    labelled.loc[is_indel, "run_class"] = [
        run_class(genome, c, p + 1)
        for c, p in zip(labelled.chrom[is_indel], labelled.pos[is_indel])]
    labelled.to_csv(config.WORK / "labelled_mutations.tsv.gz", sep="\t", index=False)
    print(labelled.groupby(["cohort", "label"]).size().unstack().to_string())

    results = estimate_all(labelled, genes, opportunities, indel_opportunities)
    results.to_csv(config.RESULTS / "selection_all_genes.tsv", sep="\t", index=False)
    samples.groupby("cohort").size().rename("n_tumours") \
        .to_csv(config.RESULTS / "cohorts.tsv", sep="\t")

    focus = results[results.gene == config.FOCUS_GENE]
    print(focus.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
