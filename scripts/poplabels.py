"""
Population labels for the samples of a VCF, and the samples to remove from
one Relate run.

    python poplabels.py labels VCF POPLABELS [--haploid] > labels.txt

writes Relate's poplabels (sample population group sex) for the samples in
the VCF, in its order. POPLABELS lists individuals; a VCF sample <id>_1 or
<id>_2 that is not itself listed takes the labels of <id> (see
haploid_vcf.py). Relate reads the sex column as ploidy (1: haploid), so it
is written as 1 for every sample with --haploid, and as NA otherwise; the
sex column of POPLABELS is not used.

    python poplabels.py remove LABELS [--population P] [--exclude FILE] > remove.txt

writes the samples of LABELS (as written above) to leave out of a run: those
of other populations than P, and the individuals listed in FILE (one per
line) with their haplotypes.
"""

import argparse
import gzip
import sys


def _open(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def vcf_samples(path):
    with _open(path) as f:
        for line in f:
            if line.startswith("#CHROM"):
                return line.rstrip("\n").split("\t")[9:]
    sys.exit(f"{path}: no #CHROM header line")


def read_poplabels(path):
    labels = {}
    with open(path) as f:
        header = f.readline().split()
        if header[:2] != ["sample", "population"]:
            sys.exit(f"{path}: the first line must be the header "
                     f"'sample population group sex'")
        for n, line in enumerate(f, 2):
            fields = line.split()
            if not fields:
                continue
            if len(fields) < 2:
                sys.exit(f"{path}:{n}: expected sample population [group [sex]]")
            sample, population = fields[:2]
            group = fields[2] if len(fields) > 2 else population
            labels[sample] = (population, group)
    return labels


def individual(sample, known):
    if sample in known:
        return sample
    if sample[-2:] in ("_1", "_2") and sample[:-2] in known:
        return sample[:-2]
    return None


def labels(args):
    known = read_poplabels(args.poplabels)
    missing = []
    print("sample population group sex")
    for sample in vcf_samples(args.vcf):
        ind = individual(sample, known)
        if ind is None:
            missing.append(sample)
            continue
        population, group = known[ind]
        print(sample, population, group, 1 if args.haploid else "NA")
    if missing:
        sys.exit(f"{len(missing)} VCF sample(s) not in {args.poplabels}: "
                 f"{', '.join(missing[:10])}")


def remove(args):
    excluded = set()
    if args.exclude:
        with open(args.exclude) as f:
            excluded = {line.split()[0] for line in f if line.strip()}
    with open(args.labels) as f:
        f.readline()
        rows = [line.split() for line in f if line.strip()]
    if args.population and not any(r[1] == args.population for r in rows):
        sys.exit(f"no samples of population {args.population!r} in {args.labels}")
    for sample, population, *_ in rows:
        haplotype_of = sample[:-2] if sample[-2:] in ("_1", "_2") else None
        if (args.population and population != args.population) \
                or sample in excluded or haplotype_of in excluded:
            print(sample)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("labels")
    p.add_argument("vcf")
    p.add_argument("poplabels")
    p.add_argument("--haploid", action="store_true")
    p.set_defaults(func=labels)
    p = sub.add_parser("remove")
    p.add_argument("labels")
    p.add_argument("--population")
    p.add_argument("--exclude")
    p.set_defaults(func=remove)
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
