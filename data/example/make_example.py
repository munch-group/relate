"""
Simulate the small example data set in this folder with msprime.

Two populations, P1 and P2 (10 diploid individuals each), split 2,000
generations ago from an ancestral population. Two chromosomes: chr1 (1 Mb)
and chrX (0.5 Mb). On chrX, half of each population's individuals are
"males": their genotypes are written as haploid calls (one allele), as in
the 1000 Genomes chrX VCF. Writes, per chromosome:

- <chrom>.vcf.gz: phased genotypes (gzip)
- <chrom>.ancestor.fa.gz: ancestral sequence (REF is the ancestral allele)
- <chrom>.mask.fa.gz: accessibility mask (P passes, N is masked)
- <chrom>.map: genetic map in Relate's format (1 cM/Mb)

and poplabels.txt (Relate's format: sample population group sex).
Rerun with:

    pixi exec -c conda-forge --spec "msprime=1.3" \\
        python data/example/make_example.py data/example
"""

import gzip
import random
import sys
from pathlib import Path

import msprime

SEED = 5
RECOMBINATION_RATE = 1e-8  # per base per generation: 1 cM per Mb
MUTATION_RATE = 1.25e-8
CHROMOSOMES = {"chr1": 1_000_000, "chrX": 500_000}
N_INDIVIDUALS = 10  # per population
MASKED = (200_001, 250_000)  # a masked stretch on every chromosome


def demography():
    d = msprime.Demography()
    d.add_population(name="P1", initial_size=10_000)
    d.add_population(name="P2", initial_size=5_000)
    d.add_population(name="ANC", initial_size=10_000)
    d.add_population_split(time=2_000, derived=["P1", "P2"], ancestral="ANC")
    return d


def write_fasta(path, name, seq):
    with gzip.open(path, "wt") as f:
        print(f">{name}", file=f)
        for i in range(0, len(seq), 60):
            print(seq[i:i + 60], file=f)


def main(outdir):
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(SEED)
    pops = {"P1": N_INDIVIDUALS, "P2": N_INDIVIDUALS}
    names = [f"{pop}i{i + 1:02d}" for pop, n in pops.items() for i in range(n)]
    sexes = {name: 1 if int(name[-2:]) % 2 else 2 for name in names}

    for k, (chrom, length) in enumerate(CHROMOSOMES.items()):
        ts = msprime.sim_ancestry(
            samples=pops, demography=demography(), sequence_length=length,
            recombination_rate=RECOMBINATION_RATE, random_seed=SEED + k)
        ts = msprime.sim_mutations(ts, rate=MUTATION_RATE, random_seed=SEED + k,
                                   model=msprime.BinaryMutationModel())

        ancestor = [rng.choice("ACGT") for _ in range(length)]
        with gzip.open(out / f"{chrom}.vcf.gz", "wt") as f:
            print("##fileformat=VCFv4.2", file=f)
            print(f"##contig=<ID={chrom},length={length}>", file=f)
            print('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', file=f)
            print("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
                  "FORMAT", *names, sep="\t", file=f)
            last = 0
            for variant in ts.variants():
                pos = int(variant.site.position) + 1
                if pos <= last:
                    continue
                last = pos
                ref = ancestor[pos - 1]
                alt = rng.choice([b for b in "ACGT" if b != ref])
                g = variant.genotypes
                calls = []
                for i, name in enumerate(names):
                    a, b = g[2 * i], g[2 * i + 1]
                    haploid = chrom == "chrX" and sexes[name] == 1
                    calls.append(f"{a}" if haploid else f"{a}|{b}")
                print(chrom, pos, ".", ref, alt, ".", "PASS", ".", "GT", *calls,
                      sep="\t", file=f)

        write_fasta(out / f"{chrom}.ancestor.fa.gz",
                    f"ANCESTOR_for_chromosome:example:{chrom}", "".join(ancestor))
        mask = ["P"] * length
        mask[MASKED[0] - 1:MASKED[1]] = ["N"] * (MASKED[1] - MASKED[0] + 1)
        write_fasta(out / f"{chrom}.mask.fa.gz", chrom, "".join(mask))

        # Relate's format: position, rate (cM/Mb), cumulative cM; header line
        with open(out / f"{chrom}.map", "w") as f:
            print("pos COMBINED_rate Genetic_Map", file=f)
            for pos in range(1, length + 1, 50_000):
                print(pos, 1.0, round((pos - 1) * RECOMBINATION_RATE * 100, 4), file=f)
            print(length, 1.0, round(length * RECOMBINATION_RATE * 100, 4), file=f)

    with open(out / "poplabels.txt", "w") as f:
        print("sample population group sex", file=f)
        for name in names:
            print(name, name[:2], "example", sexes[name], file=f)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).parent)
