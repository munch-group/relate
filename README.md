# relate

Genealogies, population sizes and selection with Relate as a gwf module

A [gwf](https://gwf.app/) analysis module made from the
[munch-group-tool](https://github.com/munch-group/munch-group-tool) template.
It runs on its own and as a git submodule of a larger gwf project, and its
results are reproducible from a commit: the environments are locked, specs
are stamped so targets rerun when scripts or environments change, and every
run records its provenance.

📖 Documentation: [munch-group.github.io/relate](https://munch-group.github.io/relate/)

## Run it on its own

```bash
pixi install --frozen
pixi run install-envs                  # the tool environment jobs run in
pixi run gwf config set backend slurm  # on a Slurm cluster
pixi run gwf run
```

Edit `analyses.yml` to choose the analyses; its example runs on the small
simulated data set in `data/example/`. For each analysis, chromosome and
population the workflow prepares the input with Relate's
`PrepareInputFiles.sh`, infers genealogies with `Relate`, estimates
population sizes (`EstimatePopulationSize.sh`), tests for selection
(`DetectSelection.sh`) and writes a tskit tree sequence. Outputs land in
`steps/relate/`. `pixi run smoke` runs the whole example with the local
backend.

Relate is not on conda: the `install` target unpacks its official release
after checking the sha256. It uses a copy in `downloads/` if there is one
(see [docs/configuration.qmd](docs/configuration.qmd)), and otherwise
downloads it. Relate's licence restricts its use; read it first.

## Use it in a project

```bash
git submodule add https://github.com/munch-group/relate.git modules/relate
```

and list it in the project's `analyses.yml`:

```yaml
modules:
  relate:
    path: modules/relate
    analyses:
      - name: 1000g
        chromosomes: [chr21, chr22, chrX]
        haploid_chromosomes: [chrX]         # males are haploid on chrX
        vcf: data/vcf/{chrom}.phased.vcf.gz
        ancestor: data/ancestor/{chrom}.fa
        mask: data/mask/{chrom}.mask.fa.gz
        genetic_map: data/maps/{chrom}.map  # Relate's format
        poplabels: data/poplabels.txt       # Relate's format, per individual
        populations: [YRI, CEU, CHB]        # one Relate run each
        exclude_samples: data/related.txt
```

See [docs/configuration.qmd](docs/configuration.qmd) for every key, and
[docs/submodule.qmd](docs/submodule.qmd) for the parent project's files and
for references between modules.

The workflow comes from
[relate1Kgenomes](https://github.com/munch-group/relate1Kgenomes), which ran
it on the 1000 Genomes high-coverage data. What was specific to that data
set (downloading it, poplabels from the sequence indexes, the deCODE
genetic map) belongs in the project that uses this module.

## Develop

`relate_workflow.py` (schema and targets), `scripts/`, `data/`, `analyses.yml`,
`pixi.toml` and `test/` are yours; `workflow.py`, `_gwfmodule.py` and
`tools/` belong to the template. See [docs/developing.qmd](docs/developing.qmd).

```bash
pixi run test
pixi run smoke
```
