"""
Tests for the module's configuration and targets, and for _gwfmodule.

They build the workflow in a temporary folder (nothing runs). Run them with
`pixi run test`. Keep the tests of _gwfmodule as they are (they belong to the
template) and change the rest to fit your analysis.
"""

import contextlib
import gzip
import importlib.util
import json
import os
import subprocess
import sys
import warnings
from pathlib import Path

import pytest
import yaml
from gwf import Workflow

ROOT = Path(__file__).parent.parent.resolve()


def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


ENTRY = _load(ROOT / "relate_workflow.py", "_test_entry")
gm = ENTRY.gm


@pytest.fixture(autouse=True)
def allow_dirty(monkeypatch):
    # Tests run on working trees with uncommitted changes.
    monkeypatch.setenv(gm.ALLOW_DIRTY_VAR, "1")


EXAMPLE = ROOT / "data/example"
SCRIPTS = ROOT / "scripts"


def example_section():
    config = yaml.safe_load((ROOT / "analyses.yml").read_text())
    section = dict(config["modules"]["relate"])
    for key in ("path", "output_dir", "run_prefix"):
        section.pop(key, None)
    # paths in a temporary working dir: point them back at the repository
    for analysis in section["analyses"]:
        for key in ("vcf", "ancestor", "mask", "genetic_map", "poplabels"):
            if analysis.get(key):
                analysis[key] = str(ROOT / analysis[key])
    return section


def one_analysis(**changes):
    analysis = {
        "name": "a",
        "chromosomes": ["chr1"],
        "vcf": str(EXAMPLE / "{chrom}.vcf.gz"),
        "ancestor": str(EXAMPLE / "{chrom}.ancestor.fa.gz"),
        "genetic_map": str(EXAMPLE / "{chrom}.map"),
        "poplabels": str(EXAMPLE / "poplabels.txt"),
    }
    analysis.update(changes)
    return analysis


def build(tmp_path, section=None, **kwargs):
    gwf = Workflow(working_dir=str(tmp_path))
    with _nowarn():
        targets = ENTRY.build(gwf, section or example_section(),
                              prefix="mod", output_dir="steps/mod", **kwargs)
    return gwf, targets


@contextlib.contextmanager
def _nowarn():
    # e.g. "tool environment not installed" in a fresh checkout
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        yield


def run(*args, **kwargs):
    return subprocess.run([sys.executable, *map(str, args)], check=True,
                          capture_output=True, text=True, **kwargs).stdout


# -- this module ---------------------------------------------------------

def test_example_config_is_valid():
    gm.validate(example_section(), ENTRY.SCHEMA)


def test_example_data_matches_its_config():
    section = example_section()
    analysis = section["analyses"][0]
    for chrom in analysis["chromosomes"]:
        for key in ("vcf", "ancestor", "mask", "genetic_map"):
            assert Path(analysis[key].replace("{chrom}", chrom)).exists()
    pops = {line.split()[1] for line in
            (EXAMPLE / "poplabels.txt").read_text().splitlines()[1:]}
    assert pops == set(analysis["populations"])


def test_targets_and_steps(tmp_path):
    gwf, targets = build(tmp_path)
    assert set(targets) == {*ENTRY.STEPS, "notebooks"}
    assert len(targets["install"]) == 1
    assert [t.name for t in targets["haploid"]] == ["mod_haploid_example_chrX"]
    assert len(targets["convert"]) == 2
    assert len(targets["relate"]) == 4  # 2 chromosomes x 2 populations
    assert "mod_trees_example_chrX_P2" in gwf.targets
    for target in gwf.targets.values():
        assert target.name.startswith("mod_")
        for path in target.flattened_outputs():
            assert (tmp_path / path).resolve().is_relative_to((tmp_path / "steps/mod").resolve())


def test_output_paths(tmp_path):
    gwf, targets = build(tmp_path)
    t = gwf.targets
    assert t["mod_haploid_example_chrX"].outputs["vcf"] == "steps/mod/example/chrX/haplotypes.vcf.gz"
    assert t["mod_convert_example_chrX"].inputs["vcf"] == "steps/mod/example/chrX/haplotypes.vcf.gz"
    assert t["mod_convert_example_chr1"].outputs == {
        "haps": "steps/mod/example/chr1/input.haps.gz",
        "sample": "steps/mod/example/chr1/input.sample.gz"}
    assert t["mod_relate_example_chr1_P1"].outputs == {
        "anc": "steps/mod/example/chr1/P1/haplotypes.anc",
        "mut": "steps/mod/example/chr1/P1/haplotypes.mut"}
    assert t["mod_popsize_example_chr1_P1"].outputs["coal"] == \
        "steps/mod/example/chr1/P1/haplotypes_demog.coal"
    assert t["mod_popsize_example_chr1_P1"].outputs["avg_rate"] == \
        "steps/mod/example/chr1/P1/haplotypes_demog_avg.rate"
    assert t["mod_selection_example_chr1_P1"].outputs["sele"] == \
        "steps/mod/example/chr1/P1/haplotypes_demog_sele.sele"
    assert t["mod_trees_example_chr1_P1"].outputs["trees"] == \
        "steps/mod/example/chr1/P1/haplotypes_demog.trees"
    assert t["mod_install"].outputs["relate"] == "steps/mod/software/relate/bin/Relate"


def test_all_samples_when_no_populations(tmp_path):
    gwf, targets = build(tmp_path, {"analyses": [one_analysis()]})
    assert "mod_relate_a_chr1_all" in gwf.targets
    assert "--population" not in gwf.targets["mod_samples_a_chr1_all"].spec
    assert "mod_haploid_a_chr1" not in gwf.targets


def test_optional_steps_and_files(tmp_path):
    gwf, targets = build(tmp_path, {"analyses": [one_analysis(selection=False, trees=False)]})
    assert "selection" not in targets and "trees" not in targets
    target = gwf.targets["mod_prepare_a_chr1_all"]
    assert "--ancestor" in target.spec and "--mask" not in target.spec
    assert "dist" not in target.outputs  # Relate writes .dist only with a mask
    assert "--dist" not in gwf.targets["mod_relate_a_chr1_all"].spec
    assert "cp " in target.spec and ".tmp.poplabels" in target.spec


def test_specs_run_in_tool_env_and_are_stamped(tmp_path):
    gwf, targets = build(tmp_path)
    for target in gwf.targets.values():
        if target in targets["notebooks"]:
            continue  # they have an environment of their own
        assert "run --frozen" in target.spec and "-e tool" in target.spec
        assert "pixi.lock sha256" in target.spec
    assert "haploid_vcf.py sha256" in gwf.targets["mod_haploid_example_chrX"].spec
    assert "poplabels.py sha256" in gwf.targets["mod_labels_example_chr1"].spec


def test_specs_do_not_depend_on_location(tmp_path):
    # Specs must not contain the absolute path of the project, or gwf would
    # rerun everything when the project is moved or cloned elsewhere.
    gwf, targets = build(tmp_path, run_prefix=None)
    for target in gwf.targets.values():
        assert str(tmp_path) not in target.spec


def test_install_checks_the_release(tmp_path):
    release = {"archive": "downloads/relate_v9_x86_64_static.tgz",
               "sha256": "a" * 64, "source": "https://example.org"}
    gwf, targets = build(tmp_path, {"relate": release, "analyses": [one_analysis()]})
    spec = gwf.targets["mod_install"].spec
    assert f"{'a' * 64}  steps/mod/software/relate.tmp/relate_v9_x86_64_static.tgz" in spec
    assert "sha256sum -c" in spec
    assert "[ -f downloads/relate_v9_x86_64_static.tgz ]" in spec and "tar " in spec
    assert "https://example.org" in spec and "curl" not in spec
    assert "--exclude=" in spec and "._*" in spec
    assert gwf.targets["mod_install"].inputs == []
    with pytest.raises(gm.ConfigError, match="does not match"):
        build(tmp_path, {"relate": {"archive": "r.rar", "sha256": "a" * 64},
                         "analyses": [one_analysis()]})
    with pytest.raises(gm.ConfigError):
        build(tmp_path, {"relate": {"url": "https://x/y.zip", "sha256": "a" * 64},
                         "analyses": [one_analysis()]})


def test_relate_commands_and_settings(tmp_path):
    gwf, targets = build(tmp_path)
    spec = gwf.targets["mod_relate_example_chr1_P1"].spec
    assert "cd steps/mod/example/chr1/P1" in spec
    assert "../../../software/relate/bin/Relate --mode All -m 1.25e-08 -N 15000 --memory 1" in spec
    assert "--map ../../../../../" in spec or str(ROOT) in spec  # example map is absolute here
    assert "mv haplotypes.tmp.anc haplotypes.anc" in spec
    pop = gwf.targets["mod_popsize_example_chr1_P1"].spec
    assert "--num_iter 5 --years_per_gen 29 --threads 2 --noplot" in pop
    assert "--dist haplotypes.dist.gz" in spec
    assert "-i haplotypes " in pop and "-o haplotypes_demog.tmp" in pop
    sel = gwf.targets["mod_selection_example_chr1_P1"].spec
    assert "-i haplotypes_demog " in sel and "-o haplotypes_demog_sele.tmp" in sel

    gwf, targets = build(tmp_path, {"mutation_rate": 1e-8, "analyses": [one_analysis(
        random_seed=3, relate_args="--sample_ages ages.txt", popsize_iterations=2)]})
    spec = gwf.targets["mod_relate_a_chr1_all"].spec
    assert "-m 1e-08 -N 20000 --memory 20 --seed 3 --sample_ages ages.txt" in spec
    assert "--num_iter 2" in gwf.targets["mod_popsize_a_chr1_all"].spec


def test_prepare_command(tmp_path):
    gwf, targets = build(tmp_path)
    spec = gwf.targets["mod_prepare_example_chrX_P2"].spec
    assert "gzip -dc " in spec and "chrX.ancestor.fa.gz > steps/mod/example/chrX/P2/haplotypes.tmp.ancestor.fa" in spec
    assert "--remove_ids steps/mod/example/chrX/P2/remove.txt" in spec
    assert "--poplabels steps/mod/example/chrX/poplabels.txt" in spec
    assert "mv steps/mod/example/chrX/P2/haplotypes.tmp.annot steps/mod/example/chrX/P2/haplotypes.annot" in spec


def test_exclude_samples_file(tmp_path):
    gwf, targets = build(tmp_path, {"analyses": [one_analysis(exclude_samples="data/relatives.txt")]})
    target = gwf.targets["mod_samples_a_chr1_all"]
    assert target.inputs["exclude"] == "data/relatives.txt"
    assert "--exclude data/relatives.txt" in target.spec


def test_resources(tmp_path):
    gwf, targets = build(tmp_path, {"analyses": [one_analysis()],
                                    "resources": {"relate": {"memory": "64g"}}})
    assert gwf.targets["mod_relate_a_chr1_all"].options["memory"] == "64g"
    assert gwf.targets["mod_popsize_a_chr1_all"].options["cores"] == 14
    assert "--threads 14" in gwf.targets["mod_popsize_a_chr1_all"].spec


def test_bad_configurations(tmp_path):
    with pytest.raises(gm.ConfigError, match="unknown key 'population'"):
        build(tmp_path, {"analyses": [one_analysis(population=["P1"])]})
    with pytest.raises(gm.ConfigError, match="haploid_chromosomes"):
        build(tmp_path, {"analyses": [one_analysis(haploid_chromosomes=["chrX"])]})
    with pytest.raises(gm.ConfigError, match=".vcf or .vcf.gz"):
        build(tmp_path, {"analyses": [one_analysis(vcf="data/{chrom}.bcf")]})
    with pytest.raises(gm.ConfigError, match="unique"):
        build(tmp_path, {"analyses": [one_analysis(), one_analysis()]})
    with pytest.raises(gm.ConfigError, match="populations must be unique"):
        build(tmp_path, {"analyses": [one_analysis(populations=["P1", "P1"])]})


def test_records_are_written(tmp_path):
    build(tmp_path)
    out = tmp_path / "steps/mod"
    assert (out / "config.yml").exists()
    assert (out / "provenance.json").exists()
    history = (out / "provenance-history.jsonl").read_text().splitlines()
    build(tmp_path)  # unchanged: no new history line
    assert (out / "provenance-history.jsonl").read_text().splitlines() == history


# -- scripts ---------------------------------------------------------------

def test_haploid_vcf(tmp_path):
    vcf = tmp_path / "in.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n"
                   "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tm\tf\n"
                   "chrX\t10\t.\tA\tG\t.\tPASS\t.\tGT\t1|0\t0|1\n"
                   "chrX\t20\t.\tC\tT\t.\tPASS\t.\tGT:DP\t1:5\t1|1:7\n")
    out = tmp_path / "out.vcf.gz"
    run(SCRIPTS / "haploid_vcf.py", vcf, out)
    lines = gzip.open(out, "rt").read().splitlines()
    assert lines[1].split("\t")[9:] == ["m", "f_1", "f_2"]
    assert lines[2].split("\t")[8:] == ["GT", "1", "0", "1"]
    assert lines[3].split("\t")[8:] == ["GT", "1", "1", "1"]


def test_poplabels_script(tmp_path):
    vcf = tmp_path / "h.vcf"
    vcf.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                   "a1\ta2_1\ta2_2\tb1_1\tb1_2\n")
    pl = tmp_path / "pl.txt"
    pl.write_text("sample population group sex\na1 A g 1\na2 A g 2\nb1 B g 2\n")
    labels = run(SCRIPTS / "poplabels.py", "labels", vcf, pl, "--haploid")
    assert labels.splitlines() == ["sample population group sex", "a1 A g 1",
                                   "a2_1 A g 1", "a2_2 A g 1", "b1_1 B g 1", "b1_2 B g 1"]
    lab = tmp_path / "labels.txt"
    lab.write_text(labels)
    ex = tmp_path / "ex.txt"
    ex.write_text("a2\n")
    remove = run(SCRIPTS / "poplabels.py", "remove", lab, "--population", "A", "--exclude", ex)
    assert remove.split() == ["a2_1", "a2_2", "b1_1", "b1_2"]
    assert run(SCRIPTS / "poplabels.py", "remove", lab).split() == []
    # diploid: Relate reads sex 1 as haploid, so the sex column becomes NA
    diploid = tmp_path / "d.vcf"
    diploid.write_text(vcf.read_text().split("FORMAT")[0] + "FORMAT\ta1\ta2\n")
    assert run(SCRIPTS / "poplabels.py", "labels", diploid, pl).splitlines()[1:] == [
        "a1 A g NA", "a2 A g NA"]
    unknown = tmp_path / "u.vcf"
    unknown.write_text(vcf.read_text().replace("a1", "zz"))
    with pytest.raises(subprocess.CalledProcessError):
        run(SCRIPTS / "poplabels.py", "labels", unknown, pl)


# -- _gwfmodule (template) -----------------------------------------------

def test_validate_fills_defaults_and_reports_all_errors():
    schema = {"type": "object", "required": ["a"],
              "properties": {"a": {"type": "integer", "minimum": 1},
                             "b": {"type": "string", "default": "x"}},
              "additionalProperties": False}
    assert gm.validate({"a": 2}, schema) == {"a": 2, "b": "x"}
    with pytest.raises(gm.ConfigError) as e:
        gm.validate({"a": 0, "c": 1}, schema)
    assert "less than 1" in str(e.value) and "unknown key 'c'" in str(e.value)
    with pytest.raises(gm.ConfigError, match="expected integer"):
        gm.validate({"a": True}, schema)


def test_write_if_changed(tmp_path):
    p = tmp_path / "f.txt"
    assert gm.write_if_changed(p, "a")
    assert not gm.write_if_changed(p, "a")
    assert gm.write_if_changed(p, "b")


def test_stamp_changes_with_content(tmp_path):
    gwf = Workflow(working_dir=str(tmp_path))
    with _nowarn():
        m = gm.Module(ROOT, gwf, {}, {"type": "object"}, prefix="x", output_dir="out")
    f = tmp_path / "script.py"
    f.write_text("print(1)")
    before = m.stamp(f)
    f.write_text("print(2)")
    assert m.stamp(f) != before


def test_dirty_repository_is_refused(tmp_path, monkeypatch):
    monkeypatch.delenv(gm.ALLOW_DIRTY_VAR)
    state = {"dirty": True, "changes": [" M file.py"]}
    with pytest.raises(gm.DirtyRepositoryError):
        gm._check_clean("Module x", state)
    gm._check_clean("Module x", {"dirty": False, "changes": []})


def test_target_name_is_valid():
    assert gm.target_name("my-mod", "gc", "a b") == "my_mod_gc_a_b"
    assert gm.target_name("1x") == "_1x"


def test_workflow_from_yaml_with_references(tmp_path):
    (tmp_path / "analyses.yml").write_text(yaml.safe_dump({
        "modules": {
            "first": {"path": str(ROOT), "analyses": [
                one_analysis(haploid_chromosomes=["chr1"])]},
            "second": {"path": str(ROOT), "output_dir": "steps/second",
                       "analyses": [one_analysis(name="b", vcf="@first:haploid/a_chr1:vcf")]},
        }}))
    with _nowarn():
        gwf, targets = gm.workflow_from_yaml(tmp_path / "analyses.yml")
    vcf = targets["first"]["haploid"][0].outputs["vcf"]
    assert targets["second"]["labels"][0].inputs["vcf"] == vcf
    assert "first_relate_a_chr1_all" in gwf.targets and "second_trees_b_chr1_all" in gwf.targets


def test_bad_reference_is_reported():
    with pytest.raises(gm.ConfigError, match="no module"):
        gm.resolve_refs("@nope:gc", {})
    assert gm.resolve_refs("@@literal", {}) == "@literal"


def test_workflow_from_yaml_with_root(tmp_path):
    # e.g. a smoke-run configuration in a subfolder (GWF_ANALYSES), whose
    # paths are relative to the workflow folder
    (tmp_path / "smoke").mkdir()
    (tmp_path / "smoke/analyses.yml").write_text(yaml.safe_dump({
        "modules": {"m": {"path": str(ROOT), "output_dir": "steps/m",
                          "analyses": [one_analysis(
                              poplabels="data/example/poplabels.txt")]}}}))
    with _nowarn():
        gwf, targets = gm.workflow_from_yaml(tmp_path / "smoke/analyses.yml",
                                             root=tmp_path)
    assert gwf.working_dir == str(tmp_path)
    assert (tmp_path / "steps/m/provenance.json").exists()


def summary_params(tmp_path, analysis="example"):
    return json.loads((tmp_path / f"steps/mod/notebooks/{analysis}/nb01_summary.json").read_text())


def test_summary_notebook(tmp_path):
    gwf, targets = build(tmp_path)
    assert [t.name for t in targets["notebooks"]] == ["mod_notebooks_example_nb01_summary"]
    inputs = summary_params(tmp_path)["inputs"]
    assert inputs["poplabels"].endswith("poplabels.txt") and inputs["exclude_samples"] is None
    assert inputs["coal"]["chrX"]["P2"] == "steps/mod/example/chrX/P2/haplotypes_demog.coal"
    assert set(inputs["sele"]["chr1"]) == set(inputs["trees"]["chr1"]) == {"P1", "P2"}
    assert not build(tmp_path, {**example_section(), "notebooks": False})[1]["notebooks"]


def test_summary_notebook_without_optional_steps(tmp_path):
    build(tmp_path, {"analyses": [one_analysis(selection=False, trees=False,
                                               exclude_samples="data/relatives.txt")]})
    inputs = summary_params(tmp_path, "a")["inputs"]
    assert inputs["sele"] is None and inputs["trees"] is None
    assert inputs["exclude_samples"] == "data/relatives.txt"
    assert set(inputs["coal"]["chr1"]) == {"all"}


# A module whose targets follow from a table, and a project step that makes
# the table: what Module.table is for.
TABLE_MODULE = """
import importlib.util
from pathlib import Path

from gwf import AnonymousTarget

HERE = Path(__file__).parent.resolve()
spec = importlib.util.spec_from_file_location("_gm_of_" + HERE.name, {helpers!r})
gm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gm)


def build(gwf, config, *, prefix, output_dir, run_prefix=None):
    m = gm.Module(HERE, gwf, config, {{"type": "object"}}, prefix=prefix,
                  output_dir=output_dir, run_prefix="")

    def target(step, name, inputs, output):
        return gwf.target_from_template(m.target_name(step, name), AnonymousTarget(
            inputs=inputs, outputs={{"out": m.path(output)}}, options={{}}, spec="",
            working_dir=m.workdir))

    if "record" in m.config:
        return {{"table": [target("table", "all", [m.config["record"]], "table.txt")]}}
    targets = {{}}
    for a in m.config["analyses"]:
        rows = m.table(a["table"], read=lambda p: Path(p).read_text().split(),
                       analysis=a["name"])
        for row in rows or []:
            targets.setdefault("row", []).append(
                target("row", f"{{a['name']}}_{{row}}", [a["table"]], f"{{a['name']}}/{{row}}"))
    return targets
"""


@pytest.fixture
def tables(tmp_path):
    """Defines a workflow of such modules; returns ({module: targets}, warnings)."""
    for name in ("maker", "user"):
        (tmp_path / name).mkdir()
        (tmp_path / name / f"{name}_workflow.py").write_text(
            TABLE_MODULE.format(helpers=str(ROOT / "_gwfmodule.py")))
    (tmp_path / "record.txt").write_text("")

    def define(**modules):
        config = {"modules": {"maker": {"path": "maker", "record": "record.txt"}, **modules}}
        (tmp_path / "analyses.yml").write_text(yaml.safe_dump(config, sort_keys=False))
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            _, targets = gm.workflow_from_yaml(tmp_path / "analyses.yml")
        return targets, [str(w.message) for w in caught if "waits" in str(w.message)]

    return define


def _write(path, text, mtime):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    os.utime(path, (mtime, mtime))


MADE = "steps/maker/table.txt"
USER = {"path": "user", "analyses": [{"name": "a", "table": MADE}]}


def test_table_is_waited_for_until_it_is_made(tables, tmp_path):
    targets, waits = tables(user=USER)
    assert targets["user"] == {} and "table" in targets["maker"]
    assert len(waits) == 1
    assert "user: analysis a waits" in waits[0]
    assert f"{MADE} does not exist yet: maker_table_all makes it" in waits[0]

    _write(tmp_path / "record.txt", "", 1000)
    _write(tmp_path / MADE, "x y", 1000)
    targets, waits = tables(user=USER)
    assert [t.name for t in targets["user"]["row"]] == ["user_row_a_x", "user_row_a_y"]
    assert not waits


def test_outdated_table_is_waited_for(tables, tmp_path):
    _write(tmp_path / MADE, "x", 1000)
    _write(tmp_path / "record.txt", "", 1001)
    targets, waits = tables(user=USER)
    assert targets["user"] == {} and "out of date" in waits[0]


def test_table_made_from_an_outdated_table_is_waited_for(tables, tmp_path):
    second = {"path": "maker", "record": MADE}
    user = {"path": "user", "analyses": [{"name": "a", "table": "steps/second/table.txt"}]}
    _write(tmp_path / MADE, "x", 1000)
    _write(tmp_path / "steps/second/table.txt", "x", 1002)
    _write(tmp_path / "record.txt", "", 1001)
    assert tables(second=second, user=user)[0]["user"] == {}
    _write(tmp_path / "record.txt", "", 999)
    assert "row" in tables(second=second, user=user)[0]["user"]


def test_table_that_nothing_makes_is_read_or_an_error(tables, tmp_path):
    user = {"path": "user", "analyses": [{"name": "a", "table": "mine.txt"}]}
    # a ValueError: the module raises the ConfigError of its own copy
    with pytest.raises(ValueError, match="user: analysis a: mine.txt does not exist"):
        tables(user=user)
    _write(tmp_path / "mine.txt", "x", 1000)
    targets, waits = tables(user=user)
    assert len(targets["user"]["row"]) == 1 and not waits


def test_references_to_waiting_targets_wait(tables, tmp_path):
    _write(tmp_path / "mine.txt", "x", 1000)
    user = {"path": "user", "analyses": [{"name": "a", "table": MADE},
                                         {"name": "b", "table": "mine.txt"}]}
    _write(tmp_path / "steps/user/b/x", "z", 1000)
    later = {"path": "user", "analyses": [
        {"name": "of_a", "table": "@user:row/a_x:out"},
        {"name": "of_b", "table": "@user:row/b_x:out"}]}
    every = {"path": "maker", "record": "@user:row:out"}  # of a and b: incomplete
    last = {"path": "user", "analyses": [{"name": "c", "table": "@later:row/of_a_z:out"}]}
    targets, waits = tables(user=user, later=later, every=every, last=last)
    assert [t.name for t in targets["later"]["row"]] == ["later_row_of_b_z"]
    assert targets["every"] == {} and targets["last"] == {}
    assert len(waits) == 4 and all("maker_table_all makes it" in w for w in waits)


def test_wrong_reference_is_an_error_when_nothing_waits(tables, tmp_path):
    _write(tmp_path / "mine.txt", "x", 1000)
    user = {"path": "user", "analyses": [{"name": "b", "table": "mine.txt"}]}
    later = {"path": "user", "analyses": [{"name": "c", "table": "@user:row/nope:out"}]}
    with pytest.raises(gm.ConfigError, match="no target user_row_nope"):
        tables(user=user, later=later)


# -- notebooks -----------------------------------------------------------

def _notebook(path, *sources, outputs=(), text="Title"):
    path.parent.mkdir(parents=True, exist_ok=True)
    cells = [{"cell_type": "markdown", "id": "t", "metadata": {}, "source": [text]}]
    cells += [{"cell_type": "code", "id": f"c{i}", "metadata": {}, "source": [s],
               "execution_count": None, "outputs": list(outputs)}
              for i, s in enumerate(sources)]
    path.write_text(json.dumps({"cells": cells, "metadata": {}, "nbformat": 4,
                                "nbformat_minor": 5}))


STREAM = {"output_type": "stream", "name": "stdout", "text": ["1"]}


def test_every_standard_notebook_must_be_named(tmp_path):
    module = tmp_path / "module"
    (module / "tools").mkdir(parents=True)
    (module / "tools/run_notebook.py").write_text("")
    for name in ("nb02_b", "nb01_a", "scratch"):
        _notebook(module / f"notebooks/{name}.ipynb", "1")
    gwf = Workflow(working_dir=str(tmp_path))
    with _nowarn():
        m = gm.Module(module, gwf, {"rate": 1}, {"type": "object"}, prefix="x",
                      output_dir="steps/x")
        with pytest.raises(gm.ConfigError, match="nb02_b"):
            m.notebooks({"name": "a"}, {"nb01_a.ipynb": {}})
        first, second = m.notebooks({"name": "a"}, {
            "nb02_b.ipynb": {}, "nb01_a.ipynb": {"t": ["one", "two"], "none": None}})
    assert first.name == "x_notebooks_a_nb01_a"
    assert first.inputs["files"] == ["one", "two"] and first.inputs["earlier"] == []
    assert second.inputs["earlier"] == [first.outputs["notebook"]]
    params = json.loads((tmp_path / "steps/x/notebooks/a/nb01_a.json").read_text())
    assert params["config"] == {"rate": 1, "name": "a"}


def test_notebook_names(tmp_path):
    for name in ("nb10_c", "nb02_b", "example"):
        _notebook(tmp_path / f"{name}.ipynb")
    assert gm.find_notebooks(tmp_path) == ["nb02_b.ipynb", "nb10_c.ipynb"]
    _notebook(tmp_path / "nb3_x.ipynb")
    with pytest.raises(gm.ConfigError, match="nb3_x"):
        gm.find_notebooks(tmp_path)


def test_notebook_hash_is_of_the_code(tmp_path):
    runner = _load(ROOT / "tools/run_notebook.py", "_test_runner")
    a, b = tmp_path / "a.ipynb", tmp_path / "b.ipynb"
    _notebook(a, "x = 'æ'")
    _notebook(b, "x = 'æ'", outputs=[STREAM], text="Other text")
    assert gm.notebook_hash(a) == gm.notebook_hash(b) == runner.code_hash(runner.read(a))
    _notebook(b, "x = 2")
    assert gm.notebook_hash(a) != gm.notebook_hash(b)


def _git(folder, *args):
    subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@example.com",
                    "-C", str(folder), *args], check=True, capture_output=True)


def test_new_outputs_of_a_notebook_are_not_changes(tmp_path):
    nb = tmp_path / "notebooks/nb01_a.ipynb"
    _notebook(nb, "print(1)")
    _git(tmp_path, "init", "-q")
    _git(tmp_path, "add", "-A")
    _git(tmp_path, "commit", "-qm", "x")
    _notebook(nb, "print(1)", outputs=[STREAM])
    assert not gm.git_state(tmp_path)["dirty"]
    _git(tmp_path, "add", "-A")
    assert not gm.git_state(tmp_path)["dirty"]
    _notebook(nb, "print(1)", outputs=[STREAM], text="Other text")
    assert gm.git_state(tmp_path)["dirty"]
    _notebook(nb, "print(2)")
    assert gm.git_state(tmp_path)["dirty"]


@pytest.fixture
def project(tmp_path):
    """Defines a project that uses this module and has its own notebooks."""
    (tmp_path / "tools").mkdir()
    (tmp_path / "tools/run_notebook.py").write_text("")

    def define(entries, names=("nb01_a", "nb02_b"), **section):
        for name in names:
            _notebook(tmp_path / f"notebooks/{name}.ipynb", "1")
        config = {"modules": {"mod": {"path": str(ROOT), **example_section(), **section}}}
        if entries is not None:
            config["notebooks"] = entries
        (tmp_path / "analyses.yml").write_text(yaml.safe_dump(config))
        with _nowarn():
            return gm.workflow_from_yaml(tmp_path / "analyses.yml")[0].targets

    return define


def test_project_notebooks_run_in_place_in_order(project, tmp_path):
    entries = {"nb02_b.ipynb": {"inputs": {"s": "@mod:notebooks:notebook"}},
               "nb01_a.ipynb": {"inputs": {}}}
    targets = project(entries)
    first, second = targets["notebooks_nb01_a"], targets["notebooks_nb02_b"]
    assert second.inputs["earlier"] == [first.outputs["done"]]
    standard = gm.find_notebooks(ROOT / "notebooks")
    assert len(second.inputs["files"]) == len(example_section()["analyses"]) * len(standard)
    assert "--in-place" in first.spec and str(tmp_path) not in first.spec
    # the notebook changes when it runs, so gwf must not follow the file
    assert not any(p.endswith("nb01_a.ipynb") for p in
                   first.flattened_inputs() + first.flattened_outputs())
    _notebook(tmp_path / "notebooks/nb01_a.ipynb", "1", outputs=[STREAM])
    assert project(entries, names=())["notebooks_nb01_a"].spec == first.spec
    _notebook(tmp_path / "notebooks/nb01_a.ipynb", "2")
    assert project(entries, names=())["notebooks_nb01_a"].spec != first.spec


def test_a_shared_sample_table_goes_to_all_notebooks(tmp_path):
    def define(**config):
        (tmp_path / "analyses.yml").write_text(yaml.safe_dump(
            {"modules": {"mod": {"path": str(ROOT), **example_section()}}, **config}))
        with _nowarn():
            return gm.workflow_from_yaml(tmp_path / "analyses.yml")[0].targets

    (tmp_path / "tools").mkdir()
    (tmp_path / "tools/run_notebook.py").write_text("")
    _notebook(tmp_path / "notebooks/nb01_a.ipynb", "1")
    entries = {"notebooks": {"nb01_a.ipynb": {}}}
    without = define(**entries)
    targets = define(**entries, sample_table={"path": "samples.tsv", "columns": {"sample": "ID"}})
    changed = {n for n in targets if targets[n].spec != without[n].spec}
    assert changed == {n for n in targets if "notebooks_" in n}  # the analyses do not rerun
    assert all("samples.tsv" in targets[n].inputs["files"] for n in changed)
    params = json.loads((tmp_path / "steps/notebooks/nb01_a.json").read_text())
    assert params["inputs"] == {"sample_table": "samples.tsv"}
    assert params["sample_columns"] == {"sample": "ID"}
    define(**entries, sample_table="samples.tsv")
    params = json.loads((tmp_path / "steps/notebooks/nb01_a.json").read_text())
    assert params["sample_columns"] == {}
    with pytest.raises(gm.ConfigError, match="sample_table"):
        define(**entries, sample_table={"columns": {}})


@pytest.mark.parametrize("entries, message", [
    (None, "nb01_a.ipynb, nb02_b.ipynb"),
    ({"nb01_a.ipynb": {}}, "nb02_b.ipynb read"),
    ({"nb01_a.ipynb": {}, "nb02_b.ipynb": {}, "nb03_c.ipynb": {}}, "nb03_c"),
    ({"nb01_a.ipynb": {"like": "mod/nope/nb01_x"}, "nb02_b.ipynb": {}}, "no such standard"),
])
def test_wrong_project_notebooks_are_errors(project, entries, message):
    with pytest.raises(gm.ConfigError, match=message):
        project(entries)


@pytest.mark.filterwarnings("ignore")
def test_project_notebooks_wait_with_their_inputs(tables, tmp_path):
    (tmp_path / "tools").mkdir()
    (tmp_path / "tools/run_notebook.py").write_text("")
    tables(user=USER)  # writes analyses.yml
    for name in ("nb01_a", "nb02_b", "nb03_c"):
        _notebook(tmp_path / f"notebooks/{name}.ipynb", "1")
    config = yaml.safe_load((tmp_path / "analyses.yml").read_text())
    config["notebooks"] = {"nb01_a.ipynb": {}, "nb03_c.ipynb": {},
                           "nb02_b.ipynb": {"inputs": {"rows": "@user:row:out"}}}
    (tmp_path / "analyses.yml").write_text(yaml.safe_dump(config, sort_keys=False))
    with pytest.warns(UserWarning, match="nb02_b .and the later ones. waits"):
        gwf, _ = gm.workflow_from_yaml(tmp_path / "analyses.yml")
    assert [n for n in gwf.targets if n.startswith("notebooks_")] == ["notebooks_nb01_a"]


# -- tools/gwf2dot.py ------------------------------------------------------

def _arrows(text):
    return {tuple(line.strip(" ;").replace('"', "").split(" -> "))
            for line in text.splitlines() if " -> " in line}


def _drawn(needs, modules, **kwargs):
    class Target:
        spec = ""

        def __init__(self, name):
            self.name = name
    modules = {m: {s: [Target(n) for n in names] for s, names in steps.items()}
               for m, steps in modules.items()}
    return _load(ROOT / "tools/gwf2dot.py", "_test_gwf2dot").dot(needs, modules, **kwargs)


def test_graph_of_steps():
    needs = {"a1": set(), "a2": set(), "b1": {"a1"}, "b2": {"a2"}, "c": {"a1", "b1", "b2"},
             "notebooks_nb01_x": {"c"}}
    modules = {"one": {"a": ["a1", "a2"], "b": ["b1", "b2"]}, "two": {"c": ["c"]}}
    text = _drawn(needs, modules)
    assert '"one/a" [label="a (2)"];' in text and '"two/c" [label="c"];' in text
    assert 'subgraph "cluster_one"' in text and 'subgraph "cluster_notebooks"' in text
    # a -> c is left out: a -> b -> c says the same
    assert _arrows(text) == {("one/a", "one/b"), ("one/b", "two/c"),
                             ("two/c", "notebooks/nb01_x")}
    each = _drawn(needs, modules, per_target=True)
    assert ("one/a1", "one/b1") in _arrows(each) and ("one/a1", "two/c") not in _arrows(each)


def test_graph_of_steps_that_take_turns():
    needs = {"in": set(), "x1": {"in"}, "y1": {"x1", "in"}, "x2": {"y1", "in"},
             "y2": {"x2", "in"}, "end": {"y2"}}
    text = _drawn(needs, {"m": {"in": ["in"], "x": ["x1", "x2"], "y": ["y1", "y2"],
                                "end": ["end"]}})
    assert "subgraph" not in text  # one module needs no frame
    assert _arrows(text) == {("m/in", "m/x"), ("m/x", "m/y"), ("m/y", "m/x"), ("m/y", "m/end")}


def test_graph_of_nothing_and_of_a_long_chain():
    assert "no analyses yet" in _drawn({}, {})
    chain = {str(i): {str(i - 1)} if i else set() for i in range(5000)}
    assert _arrows(_drawn(chain, {"m": {"s": list(chain)}})) == set()


def test_graph_figure_is_as_high_as_its_levels():
    draw = _load(ROOT / "tools/gwf2dot.py", "_test_gwf2dot")

    def height(needs):
        page = draw.figure(_drawn(needs, {"m": {n: [n] for n in needs}}))
        assert page.startswith("```{dot}\n") and page.endswith("}\n```\n")
        return float(page.split("fig-height: ")[1].split("\n")[0])
    chain = {"a": set(), "b": {"a"}, "c": {"b"}}
    assert height({}) == height({"a": set()}) == 0.5
    assert height(chain) == height({**chain, "d": {"a"}}) == 2.2
    rounds = {"x1": set(), "y1": {"x1"}, "x2": {"y1"}, "y2": {"x2"}}
    text = _drawn(rounds, {"m": {"x": ["x1", "x2"], "y": ["y1", "y2"]}})
    assert "fig-height: 1.35" in draw.figure(text)  # two levels, although in a circle
