# relate

A gwf analysis module made from the munch-group-tool Copier template
(`.copier-answers.yml` records the version). It runs standalone (`gwf run` in
this folder, configured by `analyses.yml`) and as a git submodule of a parent
gwf project that lists it in its own `analyses.yml`.

## Files

- `relate_workflow.py`: `SCHEMA` (the module's configuration) and
  `build(gwf, config, *, prefix, output_dir, run_prefix)`, which adds the
  targets and returns them as `{step: [targets]}`. The module's own code.
  Steps: install, haploid, labels, convert, samples, prepare, relate,
  popsize, selection, trees (docstring of `build()`). Relate is not on
  conda: `install` unpacks the release in `RELATE_RELEASE` (or the
  configuration's `relate:`) after a sha256 check, from `archive`
  (downloads/, git-ignored). Relate's download asks to accept its licence,
  so nothing downloads it: the user saves the archive there, and the target
  fails with instructions when it is missing. Hence `smoke_in_ci: false`:
  GitHub's CI cannot run the example. The Relate
  steps `cd` into the run folder (Relate makes a temporary folder named
  after its output in the working directory), so their paths go through
  `_rel()`.
- `scripts/`: `haploid_vcf.py` (split individuals into haploid samples) and
  `poplabels.py` (labels per VCF sample; samples to remove per run). Stdlib
  only.
- `data/example/`: simulated example (msprime, `make_example.py`) used by
  `analyses.yml` and the smoke run.
- Origin: the workflow of munch-group/relate1Kgenomes, without its 1000
  Genomes specifics (downloads, poplabels from the sequence indexes, deCODE
  map), which belong in the parent project.
- `notebooks/`: the standard notebooks, run for every analysis in name order
  (`nb01_*.ipynb`, `nb02_*.ipynb`, ...; others are not run). `build()` says
  what each reads (`m.notebooks`). `nb01_summary` is in every module and
  gives `samples`, `populations`, `sexes`, `chromosomes`, `regions` and
  `parameters` the same names everywhere; keep it in step with SCHEMA.
  Kasper writes the rest and decides which other notebooks there are. They have
  their own environment, `notebooks/pixi.toml` and `pixi.lock`. See
  docs/developing.qmd.
- `workflow.py`, `_gwfmodule.py`, `tools/`, `.github/workflows/`:
  owned by the template. Do not edit them here; changes belong in
  munch-group-tool and arrive with `copier update`.
- `module.yml`: what the module does (summary, tasks, inputs, outputs, main
  settings, status), read to build the module catalogue. Keep it current
  when SCHEMA or the outputs change.
- `docs/`: Quarto site. Keep `configuration.qmd` and `outputs.qmd` in step
  with `SCHEMA` and the targets. A book with the same parts in every module;
  `pixi run docs` draws the front page's graph from the example (tools/gwf2dot.py).

## Rules (they keep results reproducible)

- `*_workflow.py` imports only the standard library, PyYAML and gwf: it runs
  in the parent project's Python. Analysis software goes in
  `[feature.tool.dependencies]` in pixi.toml and runs via `m.run` in specs.
- No work at import time, no global state, no mutable default arguments.
- Targets: `m.target_name(step, analysis)`, outputs only under `m.path(...)`,
  `working_dir=m.workdir` on every AnonymousTarget, and every spec starts
  with `m.stamp(<scripts and config files it reads>)`. Write to a temporary
  file and `mv` it into place last.
- No absolute paths in specs (gwf hashes spec text; moving the project must
  not rerun anything). Use `m.script()`, `m.file()`, `m.path()`.
- `build()` reads no input files, except those that decide which targets
  there are (a sample table): these with `m.table(path, read=...,
  analysis=name)`, and skip the analysis when it returns None (the workflow
  has yet to make the file). See docs/developing.qmd.
- Every configuration key is in `SCHEMA` with a description.
- External data: https, a versioned source, a sha256 check in the target.
- After changing pixi.toml: `pixi install --all`, commit pixi.lock. After
  changing notebooks/pixi.toml: `pixi install --manifest-path
  notebooks/pixi.toml`, commit notebooks/pixi.lock.

## Checks

    pixi run test            # unit tests
    pixi run smoke           # whole example workflow, local backend
    pixi run release-check   # both, in a fresh clone; before tagging

CI runs the unit tests only (`smoke_in_ci: false`: the
example needs software or data CI cannot fetch), so run the smoke run
yourself after changes. Releases are tags (vX.Y.Z). Kasper runs `pixi run release
<major|minor|patch>`: tools/release.sh runs release-check and commits the
new version in pixi.toml ("Release vX.Y.Z"; never edit that line by hand).
When main is pushed, the Tests workflow's release job
(tools/publish-release.sh) tags and releases it once the tests pass.

A module whose example is too slow for a smoke run gives the smoke task a
smaller configuration: `tools/smoke-run.sh <timeout> <config>`, which sets
`GWF_ANALYSES` (read by workflow.py; paths stay relative to the module).

Defining the workflow fails on uncommitted changes unless `GWF_ALLOW_DIRTY=1`
is set (the pixi tasks set it).

GWF reference: https://gwf.app/. In gwf 2.1, the local backend ignores
executors (hence `m.run`), `AnonymousTarget`'s default `working_dir` is "."
(the folder gwf was started from), spec hashes are off unless
`use_spec_hashes` is set (the template's `.gwfconf.json` sets it), and the
local backend's settings are `backend.local.port` / `backend.local.host`.
