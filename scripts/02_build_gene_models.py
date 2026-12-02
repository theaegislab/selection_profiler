"""Step 2. Gene models and mutational opportunities for KMT2C, the IMPACT-468 genes and TTN.

Writes to work/:
  genes.tsv          one row per gene: chrom, strand, transcript span, CDS length, intron bp
  coding_sites.tsv.gz every possible coding SNV: gene, chrom, pos, ref, alt, channel, class
  introns.tsv        intron intervals per gene (1-based, inclusive)
  opportunities.tsv  per gene and type (synonymous/missense/nonsense/intron), the number of
                     possible substitutions in each of the 96 channels
  indel_opportunities.tsv  per gene and type (cds/intron), the number of homopolymer runs
                     starting there, by run length (run1 .. run7, run8 = 8 or longer)
"""
import sys
from pathlib import Path

import pandas as pd
import pysam

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config
from selection import genes as G
from selection.genetics import CHANNELS


def gene_list():
    line = [l for l in open(config.IMPACT_PANEL) if l.startswith("gene_list:")][0]
    impact = line.split(":", 1)[1].split()
    return sorted(set(impact) | {config.FOCUS_GENE, *config.CONTROL_GENES})


def main():
    config.WORK.mkdir(exist_ok=True)
    genome = pysam.FastaFile(str(config.REFERENCE_FASTA))
    transcripts, all_exons = G.read_mane_gtf(config.MANE_GTF)

    wanted = gene_list()
    not_in_mane = [g for g in wanted if g not in transcripts]
    print(f"{len(wanted)} genes requested; not in MANE Select (skipped): {not_in_mane}")

    gene_rows, site_rows, intron_rows, opp_rows, run_rows, bad_cds = [], [], [], [], [], []
    for name in wanted:
        if name not in transcripts:
            continue
        tx = transcripts[name]
        if not G.check_cds(G.cds_sequence(tx, genome)):
            bad_cds.append(name)
            continue
        sites = G.coding_sites(tx, genome)
        introns = G.intron_intervals(tx, all_exons)
        coding_opp = G.coding_opportunities(sites)
        intron_opp = G.intron_opportunities(tx["chrom"], introns, genome)
        for kind, intervals in [("cds", tx["cds"]), ("intron", introns)]:
            runs = G.run_opportunities(tx["chrom"], intervals, genome)
            run_rows.append({"gene": name, "type": kind, **dict(zip(G.RUN_CLASSES, runs))})

        gene_rows.append({"gene": name, "chrom": tx["chrom"], "strand": tx["strand"],
                          "start": tx["start"], "end": tx["end"],
                          "cds_length": len(sites) // 3,
                          "intron_bp": sum(e - s + 1 for s, e in introns)})
        site_rows += [{"gene": name, **r} for r in sites]
        intron_rows += [{"gene": name, "chrom": tx["chrom"], "start": s, "end": e} for s, e in introns]
        for kind, v in {**coding_opp, "intron": intron_opp}.items():
            opp_rows.append({"gene": name, "type": kind, **dict(zip(CHANNELS, v))})

    print(f"skipped, CDS does not translate cleanly: {bad_cds}")
    genes = pd.DataFrame(gene_rows)
    genes.to_csv(config.WORK / "genes.tsv", sep="\t", index=False)
    pd.DataFrame(site_rows).to_csv(config.WORK / "coding_sites.tsv.gz", sep="\t", index=False)
    pd.DataFrame(intron_rows).to_csv(config.WORK / "introns.tsv", sep="\t", index=False)
    pd.DataFrame(opp_rows).to_csv(config.WORK / "opportunities.tsv", sep="\t", index=False)
    pd.DataFrame(run_rows).to_csv(config.WORK / "indel_opportunities.tsv", sep="\t", index=False)

    print(f"{len(genes)} gene models written to {config.WORK}")
    print(genes[genes.gene.isin([config.FOCUS_GENE, *config.CONTROL_GENES])].to_string(index=False))
    sites = pd.DataFrame(site_rows)
    print(sites[sites.gene == config.FOCUS_GENE]["class"].value_counts().to_string())


if __name__ == "__main__":
    main()
