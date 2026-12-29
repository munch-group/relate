"""
relate: genealogies, population sizes and selection with Relate as a gwf module

This file is the module's entry point. It defines `SCHEMA`, the
configuration the module accepts, and `build()`, which adds the module's
targets to a gwf Workflow. The standalone `workflow.py` and parent projects
both call `build()` through `_gwfmodule.workflow_from_yaml`, with the
module's section of an analyses.yml as `config`.

`install` unpacks a Relate release (checked against its sha256) once per use
of the module. Then, for each analysis and chromosome, the phased VCF is
optionally split into haploid samples (`haploid`), labelled with populations
(`labels`) and converted to Relate's haps/sample format (`convert`). For
each population to run (or all samples together), `samples` lists the
samples to leave out, `prepare` runs PrepareInputFiles.sh (polarise with the
ancestral genome, apply the mask, remove samples), `relate` infers the
genealogies, `popsize` re-estimates branch lengths and population sizes
(EstimatePopulationSize.sh), `selection` runs DetectSelection.sh and `trees`
converts the result to a tskit tree sequence.

Rules for this file (see the template's README for why):

- Import only the standard library, PyYAML and gwf here. This file runs in
  the parent project's Python; the analysis software belongs in the `tool`
  environment in pixi.toml and runs in the targets' specs via `m.run`.
- Do no work at import time, and keep no global state.
- Name targets with `m.target_name(step, analysis)` and write outputs only
  under `m.path(...)`.
- Give every AnonymousTarget `working_dir=m.workdir`. gwf's default, ".",
  is the folder gwf was started from, not the workflow's folder.
- Start every spec with `m.stamp(...)` of the scripts and configuration files
  it reads, so targets rerun when they change.
"""

import hashlib
import importlib.util
import posixpath
import shlex
import sys
from collections import defaultdict
from pathlib import Path

from gwf import AnonymousTarget

COMPONENT_DIR = Path(__file__).parent.resolve()


def _helpers():
    """This module's own copy of _gwfmodule.py, under a name unique to it."""
    path = COMPONENT_DIR / "_gwfmodule.py"
    name = "_gwfmodule_" + hashlib.sha256(str(path).encode()).hexdigest()[:12]
    if name not in sys.modules:
        spec = importlib.util.spec_from_file_location(name, path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        sys.modules[name] = module
    return sys.modules[name]


gm = _helpers()

DEFAULT_PREFIX = "relate"
DEFAULT_OUTPUT_DIR = "steps/relate"

STEPS = ("install", "haploid", "labels", "convert", "samples", "prepare",
         "relate", "popsize", "selection", "trees")

#: Default gwf options per step (from the 1000 Genomes runs).
DEFAULT_RESOURCES = {
    "install": dict(cores=1, memory="1g", walltime="00:30:00"),
    "haploid": dict(cores=1, memory="4g", walltime="06:00:00"),
    "labels": dict(cores=1, memory="1g", walltime="00:30:00"),
    "convert": dict(cores=1, memory="10g", walltime="02:00:00"),
    "samples": dict(cores=1, memory="1g", walltime="00:10:00"),
    "prepare": dict(cores=1, memory="20g", walltime="10:00:00"),
    "relate": dict(cores=1, memory="48g", walltime="10:00:00"),
    "popsize": dict(cores=14, memory="24g", walltime="24:00:00"),
    "selection": dict(cores=1, memory="20g", walltime="10:00:00"),
    "trees": dict(cores=1, memory="8g", walltime="04:00:00"),
}

#: The Relate release used unless the configuration names another. Relate's
#: download asks you to accept its licence, so the archive cannot be fetched
#: by a job: download it yourself and save it at `archive`.
RELATE_RELEASE = {
    "archive": "downloads/relate_v1.2.4_x86_64_static.tgz",
    "sha256": "9d6fe0f25846da9a846099b0d7c8d1f9f529aee0042e92803aef72b82e771438",
    "source": "https://myersgroup.github.io/relate/ (Download; accept the licence)",
}

#: Files of the Relate distribution the targets use.
RELATE_FILES = {
    "relate": "bin/Relate",
    "file_formats": "bin/RelateFileFormats",
    "prepare": "scripts/PrepareInputFiles/PrepareInputFiles.sh",
    "popsize": "scripts/EstimatePopulationSize/EstimatePopulationSize.sh",
    "selection": "scripts/DetectSelection/DetectSelection.sh",
}

_RESOURCES = {
    "type": "object", "additionalProperties": False,
    "properties": {step: gm.RESOURCES_SCHEMA for step in (*STEPS, "notebooks")},
}

#: Settings given for the module as a whole and overridable per analysis.
_SETTINGS = {
    "mutation_rate": {
        "type": "number", "minimum": 0, "default": 1.25e-8,
        "description": "mutation rate per base per generation (Relate -m)",
    },
    "effective_size": {
        "type": "number", "minimum": 1, "default": 20000,
        "description": "effective population size in haplotypes, as an "
                       "initial value (Relate -N)",
    },
    "years_per_generation": {
        "type": "number", "minimum": 0, "default": 29,
        "description": "years per generation (EstimatePopulationSize "
                       "--years_per_gen)",
    },
    "popsize_iterations": {
        "type": "integer", "minimum": 1, "default": 5,
        "description": "iterations of EstimatePopulationSize (--num_iter)",
    },
    "popsize_threshold": {
        "type": "number", "minimum": 0, "default": 0,
        "description": "EstimatePopulationSize --threshold: 0 updates the "
                       "branch lengths of all trees",
    },
    "relate_memory": {
        "type": "number", "minimum": 0.1, "default": 20,
        "description": "memory in GB Relate may use for its own buffers "
                       "(Relate --memory); keep it below the target's memory",
    },
    "random_seed": {
        "type": ["integer", "null"], "default": None,
        "description": "Relate --seed; null uses Relate's default",
    },
    "selection": {
        "type": "boolean", "default": True,
        "description": "run DetectSelection.sh",
    },
    "trees": {
        "type": "boolean", "default": True,
        "description": "convert the genealogies to a tskit tree sequence",
    },
    "relate_args": {
        "type": "string", "default": "",
        "description": "further options for Relate --mode All, as given",
    },
    "popsize_args": {
        "type": "string", "default": "",
        "description": "further options for EstimatePopulationSize.sh, as given",
    },
}

_FILE_TEMPLATE = ("path; '{chrom}' in it is replaced by each chromosome's "
                  "name, e.g. data/{chrom}.vcf.gz")

#: The module's configuration: one entry per analysis, plus module-wide
#: settings. Every key has a description; defaults are filled in.
SCHEMA = {
    "type": "object",
    "required": ["analyses"],
    "additionalProperties": False,
    "properties": {
        "relate": {
            "type": "object", "additionalProperties": False,
            "default": dict(RELATE_RELEASE),
            "description": "the Relate release to install",
            "properties": {
                "archive": {"type": "string", "pattern": r"\.(zip|tgz|tar\.gz)$",
                            "description": "the release archive (.zip or .tgz), "
                                           "downloaded by you; relative to the "
                                           "folder gwf runs in"},
                "sha256": {"type": "string", "pattern": r"^[0-9a-f]{64}$",
                           "description": "sha256 of the archive"},
                "source": {"type": "string",
                           "description": "where to download the archive (shown "
                                          "when it is missing)"},
            },
            "required": ["archive", "sha256"],
        },
        **_SETTINGS,
        "resources": {**_RESOURCES,
                      "description": "gwf options per step for all analyses"},
        "notebooks": gm.NOTEBOOKS_SCHEMA,
        "analyses": {
            "type": "array", "minItems": 1,
            "items": {
                "type": "object",
                "required": ["name", "chromosomes", "vcf", "ancestor", "genetic_map",
                             "poplabels"],
                "additionalProperties": False,
                "properties": {
                    "name": {
                        "type": "string", "pattern": r"^[A-Za-z0-9_.-]+$",
                        "description": "label used in target names and output folders",
                    },
                    "chromosomes": {
                        "type": "array", "minItems": 1,
                        "items": {"type": "string", "pattern": r"^[A-Za-z0-9_.-]+$"},
                        "description": "chromosomes to run, as named in the files",
                    },
                    "vcf": {"type": "string",
                            "description": "phased VCF (.vcf or .vcf.gz): " + _FILE_TEMPLATE},
                    "ancestor": {"type": "string",
                                 "description": "FASTA with the ancestral sequence "
                                                "(may be gzipped), to polarise "
                                                "alleles: " + _FILE_TEMPLATE},
                    "mask": {"type": ["string", "null"], "default": None,
                             "description": "FASTA accessibility mask (may be "
                                            "gzipped; P passes): " + _FILE_TEMPLATE},
                    "genetic_map": {"type": "string",
                                    "description": "genetic map in Relate's format "
                                                   "(pos COMBINED_rate Genetic_Map): "
                                                   + _FILE_TEMPLATE},
                    "haploid_chromosomes": {
                        "type": "array", "items": {"type": "string"}, "default": [],
                        "description": "chromosomes whose individuals are split "
                                       "into haploid samples (e.g. [chrX]; see "
                                       "scripts/haploid_vcf.py)",
                    },
                    "poplabels": {
                        "type": "string",
                        "description": "Relate poplabels file for the individuals: "
                                       "header 'sample population group sex', "
                                       "then one line per individual",
                    },
                    "populations": {
                        "type": ["array", "null"], "items": {"type": "string"},
                        "default": None,
                        "description": "populations to run Relate on separately; "
                                       "null runs all samples together (as 'all')",
                    },
                    "exclude_samples": {
                        "type": ["array", "string", "null"], "items": {"type": "string"},
                        "default": None,
                        "description": "individuals to leave out of every run "
                                       "(e.g. relatives): a list, or a file with "
                                       "one per line",
                    },
                    **{k: {kk: vv for kk, vv in v.items() if kk != "default"}
                       for k, v in _SETTINGS.items()},
                    "resources": {**_RESOURCES,
                                  "description": "gwf options per step for this analysis"},
                },
            },
        },
    },
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _rel(path, start):
    """`path` (relative to the workflow root, or absolute) as seen from `start`."""
    if posixpath.isabs(path):
        return path
    return posixpath.relpath(path, start)


def _gunzipped(path, tmp):
    """(shell line, path to use): decompress `path` to `tmp` when gzipped."""
    if path.endswith(".gz"):
        return f"gzip -dc {path} > {tmp}", tmp
    return "", path


def _dot(suffix):
    """'.coal' for 'coal'; '_avg.rate' stays as it is."""
    return suffix if suffix.startswith("_") else f".{suffix}"


def _vcf_prefix(vcf):
    for suffix in (".vcf.gz", ".vcf"):
        if vcf.endswith(suffix):
            return vcf[: -len(suffix)]
    raise gm.ConfigError(f"{vcf}: the VCF must end in .vcf or .vcf.gz "
                         f"(RelateFileFormats needs one of them)")


# ---------------------------------------------------------------------------
# Target templates
# ---------------------------------------------------------------------------

def install(m, release, relate_dir, options):
    """Unpack the Relate release into `relate_dir`, after checking its sha256."""
    archive = release["archive"]
    name = posixpath.basename(archive)
    tmp = f"{relate_dir}.tmp"
    # without the macOS metadata (._*, __MACOSX) some archives carry
    unpack = (f"unzip -q {tmp}/{name} -d {tmp}/x -x '__MACOSX/*' '._*' '*/._*'"
              if name.endswith(".zip") else
              f"mkdir {tmp}/x && tar --warning=no-unknown-keyword --exclude='._*' "
              f"-xf {tmp}/{name} -C {tmp}/x")
    missing = (f"Relate is not installed: download its release archive "
               f"from {release.get('source', 'the Relate website')}, and save "
               f"it as {archive} in the folder gwf runs in")
    spec = f"""
{m.stamp()}
# Relate release {name} sha256 {release['sha256']}
set -euo pipefail
[ -f {shlex.quote(archive)} ] || {{ echo {shlex.quote(missing)} >&2; exit 1; }}
rm -rf {tmp} && mkdir -p {tmp}
cp {shlex.quote(archive)} {tmp}/{name}
echo "{release['sha256']}  {tmp}/{name}" | sha256sum -c -
{m.run} bash -euo pipefail -c {shlex.quote(unpack)}
[ $(ls {tmp}/x | wc -l) -eq 1 ] || {{ echo "expected one folder in {name}" >&2; exit 1; }}
rm -rf {relate_dir}
mv {tmp}/x/* {relate_dir}
rm -rf {tmp}
"""
    return AnonymousTarget(
        inputs=[], outputs={k: f"{relate_dir}/{v}" for k, v in RELATE_FILES.items()},
        options=options, spec=spec, working_dir=m.workdir)


def haploid(m, vcf, output, options):
    """Individuals of a phased VCF -> haploid samples (scripts/haploid_vcf.py)."""
    script = m.script("haploid_vcf.py")
    spec = f"""
{m.stamp(script)}
set -euo pipefail
mkdir -p $(dirname {output})
{m.run} python {script} {vcf} {output}.tmp.vcf.gz
mv {output}.tmp.vcf.gz {output}
"""
    return AnonymousTarget(inputs={"vcf": vcf}, outputs={"vcf": output},
                           options=options, spec=spec, working_dir=m.workdir)


def labels(m, vcf, poplabels, output, is_haploid, options):
    """Relate poplabels for every sample of the VCF."""
    script = m.script("poplabels.py")
    flag = " --haploid" if is_haploid else ""
    spec = f"""
{m.stamp(script)}
set -euo pipefail
mkdir -p $(dirname {output})
{m.run} python {script} labels {vcf} {poplabels}{flag} > {output}.tmp
mv {output}.tmp {output}
"""
    return AnonymousTarget(inputs={"vcf": vcf, "poplabels": poplabels},
                           outputs={"poplabels": output},
                           options=options, spec=spec, working_dir=m.workdir)


def convert(m, relate, vcf, poplabels, prefix, options):
    """VCF -> Relate's haps/sample format (gzipped)."""
    spec = f"""
{m.stamp()}
set -euo pipefail
mkdir -p $(dirname {prefix})
rm -f {prefix}.tmp.haps {prefix}.tmp.sample
{m.run} {relate['file_formats']} --mode ConvertFromVcf -i {_vcf_prefix(vcf)} \\
    --haps {prefix}.tmp.haps --sample {prefix}.tmp.sample --poplabels {poplabels}
gzip -f {prefix}.tmp.haps {prefix}.tmp.sample
mv {prefix}.tmp.haps.gz {prefix}.haps.gz
mv {prefix}.tmp.sample.gz {prefix}.sample.gz
"""
    return AnonymousTarget(
        inputs={"vcf": vcf, "poplabels": poplabels,
                "file_formats": relate["file_formats"]},
        outputs={"haps": f"{prefix}.haps.gz", "sample": f"{prefix}.sample.gz"},
        options=options, spec=spec, working_dir=m.workdir)


def samples(m, poplabels, population, exclude, output, options):
    """Samples to leave out of one run: other populations and `exclude`."""
    script = m.script("poplabels.py")
    inputs = {"poplabels": poplabels}
    lines = []
    args = f" --population {shlex.quote(population)}" if population else ""
    if isinstance(exclude, str):
        inputs["exclude"] = exclude
        args += f" --exclude {exclude}"
    elif exclude:
        lines.append(f"printf '%s\\n' {' '.join(shlex.quote(s) for s in exclude)} "
                     f"> {output}.exclude")
        args += f" --exclude {output}.exclude"
    lines.append(f"{m.run} python {script} remove {poplabels}{args} > {output}.tmp")
    if exclude and not isinstance(exclude, str):
        lines.append(f"rm {output}.exclude")
    body = "\n".join(lines)
    spec = f"""
{m.stamp(script)}
set -euo pipefail
mkdir -p $(dirname {output})
{body}
mv {output}.tmp {output}
"""
    return AnonymousTarget(inputs=inputs, outputs={"remove": output},
                           options=options, spec=spec, working_dir=m.workdir)


def prepare(m, relate, haps, sample, poplabels, remove, ancestor, mask, prefix,
            options):
    """
    PrepareInputFiles.sh: polarise with the ancestor, remove samples, apply
    the mask (which also gives the .dist file), annotate.
    """
    tmp = f"{prefix}.tmp"
    lines = []
    line, path = _gunzipped(ancestor, f"{tmp}.ancestor.fa")
    lines.append(line)
    args = f" --ancestor {path}"
    if mask:
        line, path = _gunzipped(mask, f"{tmp}.mask.fa")
        lines.append(line)
        args += f" --mask {path}"
    unpack = "\n".join(line for line in lines if line)
    suffixes = ["haps.gz", "sample.gz", "poplabels", "annot"]
    if mask:
        suffixes.insert(2, "dist.gz")
    moves = "\n".join(f"mv {tmp}.{s} {prefix}.{s}" for s in suffixes)
    spec = f"""
{m.stamp()}
set -euo pipefail
mkdir -p $(dirname {prefix})
rm -f {' '.join(f'{tmp}.{s}' for s in suffixes)}
{unpack}
remove=""
if [ -s {remove} ]; then remove="--remove_ids {remove}"; fi
{m.run} {relate['prepare']} --haps {haps} --sample {sample} --poplabels {poplabels} \\
    $remove{args} -o {tmp}
# PrepareInputFiles.sh writes .poplabels only when it removes samples
[ -f {tmp}.poplabels ] || cp {poplabels} {tmp}.poplabels
rm -f {tmp}.ancestor.fa {tmp}.mask.fa
{moves}
"""
    inputs = {"haps": haps, "sample": sample, "poplabels": poplabels,
              "remove": remove, "ancestor": ancestor, "script": relate["prepare"]}
    if mask:
        inputs["mask"] = mask
    return AnonymousTarget(
        inputs=inputs,
        outputs={s.split(".")[0]: f"{prefix}.{s}" for s in suffixes},
        options=options, spec=spec, working_dir=m.workdir)


def _in_dir(m, directory, script):
    """Run `script` (bash) in `directory`, in the tool environment."""
    return (f"mkdir -p {directory}\n"
            f"{m.run} bash -euo pipefail -c {shlex.quote(f'cd {directory}' + chr(10) + script)}")


def relate_run(m, relate, prepared, genetic_map, prefix, settings, options):
    """Relate --mode All: genealogies -> .anc, .mut"""
    d, name = posixpath.split(prefix)
    args = [f"-m {settings['mutation_rate']}", f"-N {settings['effective_size']}",
            f"--memory {settings['relate_memory']}"]
    if settings["random_seed"] is not None:
        args.append(f"--seed {settings['random_seed']}")
    if settings["relate_args"]:
        args.append(settings["relate_args"])
    dist = f" --dist {name}.dist.gz" if "dist" in prepared else ""
    script = f"""rm -rf {name}.tmp {name}.tmp.anc {name}.tmp.mut
{_rel(relate['relate'], d)} --mode All {' '.join(args)} \\
    --haps {name}.haps.gz --sample {name}.sample.gz --annot {name}.annot{dist} \\
    --map {_rel(genetic_map, d)} -o {name}.tmp
mv {name}.tmp.anc {name}.anc
mv {name}.tmp.mut {name}.mut"""
    spec = f"""
{m.stamp()}
set -euo pipefail
{_in_dir(m, d, script)}
"""
    return AnonymousTarget(
        inputs={**{k: prepared[k] for k in ("haps", "sample", "annot", "dist")
                   if k in prepared},
                "map": genetic_map, "relate": relate["relate"]},
        outputs={"anc": f"{prefix}.anc", "mut": f"{prefix}.mut"},
        options=options, spec=spec, working_dir=m.workdir)


POPSIZE_SUFFIXES = {"anc": "anc.gz", "mut": "mut.gz", "coal": "coal",
                    "pairwise_coal": "pairwise.coal", "pairwise_bin": "pairwise.bin",
                    "avg_rate": "_avg.rate"}


def popsize(m, relate, genealogies, poplabels, prefix, settings, options):
    """EstimatePopulationSize.sh: population sizes, re-estimated branch lengths."""
    d, name = posixpath.split(prefix)
    source = posixpath.basename(genealogies["anc"])[: -len(".anc")]
    args = [f"-m {settings['mutation_rate']}", f"-N {settings['effective_size']}",
            f"--threshold {settings['popsize_threshold']}",
            f"--num_iter {settings['popsize_iterations']}",
            f"--years_per_gen {settings['years_per_generation']}",
            f"--threads {options.get('cores', 1)}", "--noplot"]
    if settings["popsize_args"]:
        args.append(settings["popsize_args"])
    moves = "\n".join(f"mv {name}.tmp{_dot(s)} {name}{_dot(s)}"
                       for s in POPSIZE_SUFFIXES.values())
    script = f"""rm -rf {name}.tmp {name}.tmp.* {name}.tmp_*
{_rel(relate['popsize'], d)} -i {source} --poplabels {_rel(poplabels, d)} \\
    {' '.join(args)} -o {name}.tmp
{moves}
rm -rf {name}.tmp {name}.tmp.* {name}.tmp_*"""
    spec = f"""
{m.stamp()}
set -euo pipefail
{_in_dir(m, d, script)}
"""
    return AnonymousTarget(
        inputs={"anc": genealogies["anc"], "mut": genealogies["mut"],
                "poplabels": poplabels, "script": relate["popsize"]},
        outputs={k: f"{prefix}{_dot(s)}" for k, s in POPSIZE_SUFFIXES.items()},
        options=options, spec=spec, working_dir=m.workdir)


def selection(m, relate, demography, poplabels, prefix, settings, options):
    """DetectSelection.sh -> .freq, .lin, .sele"""
    d, name = posixpath.split(prefix)
    source = posixpath.basename(demography["anc"])[: -len(".anc.gz")]
    suffixes = ("freq", "lin", "sele")
    moves = "\n".join(f"mv {name}.tmp.{s} {name}.{s}" for s in suffixes)
    script = f"""rm -rf {name}.tmp {name}.tmp.*
{_rel(relate['selection'], d)} -i {source} -m {settings['mutation_rate']} \\
    --poplabels {_rel(poplabels, d)} -o {name}.tmp
{moves}
rm -rf {name}.tmp {name}.tmp.*"""
    spec = f"""
{m.stamp()}
set -euo pipefail
{_in_dir(m, d, script)}
"""
    return AnonymousTarget(
        inputs={"anc": demography["anc"], "mut": demography["mut"],
                "poplabels": poplabels, "script": relate["selection"]},
        outputs={s: f"{prefix}.{s}" for s in suffixes},
        options=options, spec=spec, working_dir=m.workdir)


def trees(m, relate, demography, output, options):
    """RelateFileFormats --mode ConvertToTreeSequence -> .trees"""
    d = posixpath.dirname(output)
    source = posixpath.basename(demography["anc"])[: -len(".anc.gz")]
    name = posixpath.basename(output)[: -len(".trees")]
    script = f"""rm -f {name}.tmp.trees
{_rel(relate['file_formats'], d)} --mode ConvertToTreeSequence -i {source} -o {name}.tmp
mv {name}.tmp.trees {name}.trees"""
    spec = f"""
{m.stamp()}
set -euo pipefail
{_in_dir(m, d, script)}
"""
    return AnonymousTarget(
        inputs={"anc": demography["anc"], "mut": demography["mut"],
                "file_formats": relate["file_formats"]},
        outputs={"trees": output},
        options=options, spec=spec, working_dir=m.workdir)


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def build(gwf, config, *, prefix=DEFAULT_PREFIX, output_dir=DEFAULT_OUTPUT_DIR,
          run_prefix=None):
    """
    Add this module's targets to `gwf` and return them as
    {step: [target, ...]}, for parents to depend on by name.

    Under {output_dir}: `install` unpacks Relate into software/relate/. Per
    analysis A and chromosome C, in A/C/: `haploid` (haploid chromosomes
    only; `vcf`: haplotypes.vcf.gz), `labels` (`poplabels`: poplabels.txt),
    `convert` (`haps`, `sample`: input.haps.gz, input.sample.gz). Per
    population P (or `all`), in A/C/P/: `samples` (`remove`: remove.txt),
    `prepare` (`haps`, `sample`, `dist`, `poplabels`, `annot`:
    haplotypes.*), `relate` (`anc`, `mut`: haplotypes.anc, .mut), `popsize`
    (`anc`, `mut`, `coal`, `pairwise_coal`, `pairwise_bin`, `avg_rate`:
    haplotypes_demog.*, haplotypes_demog_avg.rate), `selection` (`freq`, `lin`, `sele`:
    haplotypes_demog_sele.*) and `trees` (`trees`: haplotypes_demog.trees).

    Target names: <prefix>_<step>_<A>_<C>[_<P>], and <prefix>_install.

    `notebooks` (`notebook`) runs the module's standard notebooks for each
    analysis: {output_dir}/notebooks/{analysis}/nb01_summary.ipynb, ...

    `config` is the module's section of analyses.yml (see SCHEMA). Target
    names start with `prefix`. `run_prefix` replaces the command prefix that
    runs the tools in this module's pixi `tool` environment.
    """
    m = gm.Module(COMPONENT_DIR, gwf, config, SCHEMA, prefix=prefix,
                  output_dir=output_dir, run_prefix=run_prefix)
    targets = defaultdict(list)

    def resources(step, analysis):
        return m.resources(step, analysis, **DEFAULT_RESOURCES[step])

    installed = gwf.target_from_template(
        m.target_name("install"),
        install(m, m.config["relate"], m.path("software", "relate"),
                resources("install", None)))
    targets["install"].append(installed)
    relate = installed.outputs

    for analysis in m.config["analyses"]:
        name = analysis["name"]
        settings = {key: analysis.get(key, m.config[key]) for key in _SETTINGS}
        populations = analysis["populations"] or ["all"]
        if len(set(populations)) != len(populations):
            raise gm.ConfigError(f"{prefix}: analysis {name}: populations must be unique")
        unknown = set(analysis["haploid_chromosomes"]) - set(analysis["chromosomes"])
        if unknown:
            raise gm.ConfigError(f"{prefix}: analysis {name}: haploid_chromosomes "
                                 f"not in chromosomes: {sorted(unknown)}")

        results = {key: defaultdict(dict) for key in (*POPSIZE_SUFFIXES, "sele", "trees")}
        for chrom in analysis["chromosomes"]:
            def file(key):
                value = analysis.get(key)
                return value.replace("{chrom}", chrom) if value else None

            vcf = file("vcf")
            _vcf_prefix(vcf)
            is_haploid = chrom in analysis["haploid_chromosomes"]
            if is_haploid:
                split = gwf.target_from_template(
                    m.target_name("haploid", name, chrom),
                    haploid(m, vcf, m.path(name, chrom, "haplotypes.vcf.gz"),
                            resources("haploid", analysis)))
                targets["haploid"].append(split)
                vcf = split.outputs["vcf"]

            labelled = gwf.target_from_template(
                m.target_name("labels", name, chrom),
                labels(m, vcf, analysis["poplabels"],
                       m.path(name, chrom, "poplabels.txt"), is_haploid,
                       resources("labels", analysis)))
            targets["labels"].append(labelled)

            converted = gwf.target_from_template(
                m.target_name("convert", name, chrom),
                convert(m, relate, vcf, labelled.outputs["poplabels"],
                        m.path(name, chrom, "input"), resources("convert", analysis)))
            targets["convert"].append(converted)

            for pop in populations:
                parts = (name, chrom, pop)
                base = m.path(name, chrom, pop, "haplotypes")
                selected = gwf.target_from_template(
                    m.target_name("samples", *parts),
                    samples(m, labelled.outputs["poplabels"],
                            None if pop == "all" and not analysis["populations"] else pop,
                            analysis["exclude_samples"],
                            m.path(name, chrom, pop, "remove.txt"),
                            resources("samples", analysis)))
                targets["samples"].append(selected)

                prepared = gwf.target_from_template(
                    m.target_name("prepare", *parts),
                    prepare(m, relate, converted.outputs["haps"],
                            converted.outputs["sample"], labelled.outputs["poplabels"],
                            selected.outputs["remove"], file("ancestor"), file("mask"),
                            base, resources("prepare", analysis)))
                targets["prepare"].append(prepared)

                genealogies = gwf.target_from_template(
                    m.target_name("relate", *parts),
                    relate_run(m, relate, prepared.outputs, file("genetic_map"), base,
                               settings, resources("relate", analysis)))
                targets["relate"].append(genealogies)

                demography = gwf.target_from_template(
                    m.target_name("popsize", *parts),
                    popsize(m, relate, genealogies.outputs, prepared.outputs["poplabels"],
                            f"{base}_demog", settings, resources("popsize", analysis)))
                targets["popsize"].append(demography)
                for key in POPSIZE_SUFFIXES:
                    results[key][chrom][pop] = demography.outputs[key]

                if settings["selection"]:
                    selected_for = gwf.target_from_template(
                        m.target_name("selection", *parts),
                        selection(m, relate, demography.outputs,
                                  prepared.outputs["poplabels"], f"{base}_demog_sele",
                                  settings, resources("selection", analysis)))
                    targets["selection"].append(selected_for)
                    results["sele"][chrom][pop] = selected_for.outputs["sele"]
                if settings["trees"]:
                    converted_trees = gwf.target_from_template(
                        m.target_name("trees", *parts),
                        trees(m, relate, demography.outputs, f"{base}_demog.trees",
                              resources("trees", analysis)))
                    targets["trees"].append(converted_trees)
                    results["trees"][chrom][pop] = converted_trees.outputs["trees"]

        excluded = analysis["exclude_samples"]
        targets["notebooks"] += m.notebooks(analysis, {
            "nb01_summary.ipynb": {
                "poplabels": analysis["poplabels"],
                "exclude_samples": excluded if isinstance(excluded, str) else None,
                **{key: files or None for key, files in results.items()}},
        }, memory="4g", walltime="00:30:00")

    return dict(targets)
