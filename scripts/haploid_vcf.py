"""
Split the individuals of a phased VCF into haploid samples.

Each individual with only diploid calls becomes two samples, <id>_1 and
<id>_2, one per haplotype. An individual with any haploid call (e.g. a male
on the X chromosome) becomes one sample, <id>, with the first allele of its
diploid calls (in the pseudo-autosomal regions). Relate then treats every
sample as haploid.

usage: python haploid_vcf.py input.vcf[.gz] output.vcf.gz
"""

import gzip
import sys


def _open(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def haploid_individuals(path):
    """Individuals with at least one haploid (single-allele) call."""
    haploid = set()
    with _open(path) as f:
        for line in f:
            if line.startswith("##"):
                continue
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                samples = fields[9:]
                continue
            for name, call in zip(samples, fields[9:]):
                gt = call.split(":", 1)[0]
                if "|" not in gt and "/" not in gt:
                    haploid.add(name)
    return haploid


def main(path, output):
    haploid = haploid_individuals(path)
    with _open(path) as f, gzip.open(output, "wt") as out:
        for line in f:
            if line.startswith("##"):
                out.write(line)
                continue
            fields = line.rstrip("\n").split("\t")
            if line.startswith("#"):
                samples = fields[9:]
                ids = []
                for name in samples:
                    ids.extend([name] if name in haploid else [f"{name}_1", f"{name}_2"])
                out.write("\t".join(fields[:9] + ids) + "\n")
                continue
            calls = []
            for name, call in zip(samples, fields[9:]):
                alleles = call.split(":", 1)[0].replace("/", "|").split("|")
                if "/" in call.split(":", 1)[0]:
                    sys.exit(f"{fields[0]}:{fields[1]}: unphased call {call!r} for {name}")
                calls.extend(alleles[:1] if name in haploid else alleles)
            fields[8] = "GT"
            out.write("\t".join(fields[:9] + calls) + "\n")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
