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

Relate is not on conda, and its download asks you to accept its licence
(read it: it restricts use to academic research). Download the Linux static
build of v1.2.4 from [Relate's website](https://myersgroup.github.io/relate/)
and save it as `downloads/relate_v1.2.4_x86_64_static.tgz` in the folder you
run gwf in (`downloads/` is git-ignored). The `install` target unpacks it after checking
its sha256; see [docs/configuration.qmd](docs/configuration.qmd).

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
pixi run lint            # and `pixi run format`
pixi run docs            # render the documentation site into docs/_build
pixi run commit          # commit staged changes with a message written by Claude
pixi run release-check   # the checks before a release
pixi run release minor   # checks, then commits the new version; push main and CI releases it
```

To release a version, run `pixi run release minor` (or `major`, `patch`, an
exact version) on `main` with everything committed. It runs the release
check and commits the new version in `pixi.toml` as "Release vX.Y.Z". Push
`main` (`git push`, or `walls push main` outside the box if walls boxes are
used in this folder) and that is all: once the tests
pass, the Tests workflow creates the tag and the GitHub release. The script
also prints how to move a parent project to the new version.
