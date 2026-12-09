"""End-to-end runs of main.py and inspect_results.py on the bundled example data."""

import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
INPUT = ROOT / "examples" / "test_data" / "small_molecules.csv"

INPUT_COLUMNS = {"compound_id", "SMILES", "name", "category"}
COMPOUND_COLUMNS = INPUT_COLUMNS | {"scora_cmpd_id", "mcs_cluster_ids", "num_cluster_matched"}
CLUSTER_COLUMNS = {"mcs_cluster_id", "SMARTS", "mcs_mol_ids", "cluster_size", "num_atoms", "method"}
RGROUP_FILES = {"rgroup_summary", "rgroup_transformations", "rgroups_by_series"}
NETWORK_FILES = {f"network_{name}" for name in ("centrality", "communities", "gaps", "paths", "summary")}

# name: (extra CLI args, output format, output tables, compounds columns, clusters columns)
SCENARIOS = {
    "hierarchical": (
        ["--method", "hierarchical", "--analyze-network"],
        "parquet",
        {"compounds", "clusters"} | RGROUP_FILES | NETWORK_FILES,
        COMPOUND_COLUMNS,
        CLUSTER_COLUMNS | {"Node_id"},
    ),
    "two-stage": (
        ["--method", "two-stage", "--extract-rgroups"],
        "parquet",
        {"compounds", "clusters"} | RGROUP_FILES,
        COMPOUND_COLUMNS,
        CLUSTER_COLUMNS | {"Node_id", "butina_cluster_id"},
    ),
    "hybrid": (
        ["--method", "hybrid"],
        "parquet",
        {"compounds", "clusters"},
        COMPOUND_COLUMNS | {"bb_cluster_id"},
        CLUSTER_COLUMNS | {"bb_mcs_mol_ids", "bb_node_id", "bb_depth", "is_leaf"},
    ),
    "csv": (
        ["--method", "hierarchical", "--output-format", "csv"],
        "csv",
        {"compounds", "clusters"},
        COMPOUND_COLUMNS,
        CLUSTER_COLUMNS | {"Node_id"},
    ),
}


def _run(*args):
    return subprocess.run(
        [sys.executable, *args], cwd=ROOT, capture_output=True, text=True, timeout=300
    )


@pytest.fixture(scope="module")
def outputs(tmp_path_factory):
    """Run main.py once per scenario; map scenario name to its output directory."""
    dirs = {}
    for name, (extra_args, *_rest) in SCENARIOS.items():
        out = tmp_path_factory.mktemp(name)
        result = _run("main.py", "-i", str(INPUT), "-o", str(out), "--n-jobs", "2", "--force", *extra_args)
        assert result.returncode == 0, result.stdout[-2000:] + result.stderr[-2000:]
        dirs[name] = out
    return dirs


def _read(path):
    return pd.read_parquet(path) if path.suffix == ".parquet" else pd.read_csv(path)


@pytest.mark.parametrize("name", SCENARIOS)
def test_output_files_and_columns(outputs, name):
    _, fmt, tables, compound_columns, cluster_columns = SCENARIOS[name]
    out = outputs[name]

    assert {p.name for p in out.iterdir()} == {f"{table}.{fmt}" for table in tables}
    assert set(_read(out / f"compounds.{fmt}").columns) == compound_columns
    assert set(_read(out / f"clusters.{fmt}").columns) == cluster_columns


@pytest.mark.parametrize("name", ["hierarchical", "csv"])
def test_inspect_results_reads_output(outputs, name):
    result = _run("examples/inspect_results.py", str(outputs[name]))
    assert result.returncode == 0, result.stdout[-2000:] + result.stderr[-2000:]



@pytest.mark.xfail(
    strict=True,
    raises=AssertionError,
    reason="duplicate-series bug: hierarchical clustering does not deduplicate series and "
    "two-stage dedups only by SMARTS string (mcs_butina.py:103), so cores that differ "
    "only in atom-list order become separate series with identical mcs_mol_ids",
)
def test_hierarchical_series_have_distinct_members(outputs):
    clusters = pd.read_parquet(outputs["hierarchical"] / "clusters.parquet")
    member_sets = [frozenset(ids) for ids in clusters["mcs_mol_ids"]]
    assert len(member_sets) == len(set(member_sets))
