# Example data

`example/`: a small simulated data set for the example analysis in
`analyses.yml` and the smoke run. Two populations, P1 and P2, of 10 diploid
individuals each, split 2,000 generations ago; chr1 (1 Mb) and chrX
(0.5 Mb), on which the odd-numbered individuals are "males" with haploid
calls, as in the 1000 Genomes chrX VCF. Per chromosome: a phased VCF, the
ancestral sequence, an accessibility mask (with one masked 50 kb stretch)
and a genetic map in Relate's format (1 cM/Mb); and `poplabels.txt` for the
individuals. `example/make_example.py` made them with msprime (seeded; the
command is in its docstring).

Small example data belongs here, so that CI can run the whole workflow. Real
data does not: refer to it by path in analyses.yml, or download it in a
target that checks its sha256 (see the docs page on reproducibility).
