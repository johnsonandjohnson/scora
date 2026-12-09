"""--min-rgroup-occurrence filters the rgroup_summary file, from the CLI and from a --params file."""

import json
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
INPUT = ROOT / "examples" / "test_data" / "small_molecules.csv"


def _summary(out, *args):
    result = subprocess.run(
        [sys.executable, "main.py", "-i", str(INPUT), "-o", str(out), "--method", "hierarchical",
         "--analyze-network", "--n-jobs", "2", *args],
        cwd=ROOT, capture_output=True, text=True, timeout=300,
    )
    assert result.returncode == 0, result.stdout[-2000:] + result.stderr[-2000:]
    return pd.read_parquet(out / "rgroup_summary.parquet"), pd.read_parquet(out / "network_centrality.parquet")


def test_threshold_from_config_file_filters_and_cli_overrides(tmp_path):
    config = tmp_path / "params.json"
    config.write_text(json.dumps({"rgroup_options": {"min_rgroup_occurrence": 3}}))

    unfiltered, network_all = _summary(tmp_path / "all", "--params", str(config), "--min-rgroup-occurrence", "1")
    filtered, network_cfg = _summary(tmp_path / "cfg", "--params", str(config))

    assert unfiltered["Occurrence_Count"].min() < 3
    expected = set(unfiltered.loc[unfiltered["Occurrence_Count"] >= 3, "Rgroup_SMILES"])
    assert set(filtered["Rgroup_SMILES"]) == expected
    # The threshold trims the summary file only; the network still sees every R-group.
    pd.testing.assert_frame_equal(network_all, network_cfg)
