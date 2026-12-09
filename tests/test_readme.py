"""README.md and CONFIG.md name only real paths, flags and keys, and their defaults match the parser."""

import json
import re
from pathlib import Path

import pytest

import extract_rgroups
import main

ROOT = Path(__file__).resolve().parent.parent
TEXT = (ROOT / "README.md").read_text()
CONFIG_MD = (ROOT / "CONFIG.md").read_text()
PARSERS = {"main.py": main.build_parser(), "extract_rgroups.py": extract_rgroups.build_parser()}


def _flags(parser):
    return {s for a in parser._actions for s in a.option_strings}


def _default(parser, flag):
    return next(a.default for a in parser._actions if flag in a.option_strings)


@pytest.mark.parametrize("doc", ["README.md", "CONFIG.md"])
def test_paths_exist(doc):
    text = (ROOT / doc).read_text()
    links = re.findall(r"\]\(([^)#]+)\)", text)
    names = [p for p in re.findall(r"`([\w./-]+)`", text) if "/" in p or p.endswith((".py", ".sh", ".json", ".md"))]
    paths = [p for p in links + names if not p.startswith("http") and not p.startswith("output/")]
    assert paths
    assert [p for p in paths if not (ROOT / p).exists() and "molecules" not in p] == []


@pytest.mark.parametrize("doc", ["README.md", "CONFIG.md"])
def test_flags_exist(doc):
    text = (ROOT / doc).read_text()
    known = set().union(*(_flags(p) for p in PARSERS.values()))
    assert sorted(set(re.findall(r"(?<![\w-])--[a-z][\w-]*", text)) - known) == []


def test_key_parameter_defaults():
    rows = re.findall(r"^\| `(--[\w-]+)` \| ([^|]+) \|", TEXT, re.M)
    assert rows
    for flag, value in rows:
        assert str(_default(PARSERS["main.py"], flag)) == value.strip(), flag


def test_min_occurrence_defaults():
    assert _default(PARSERS["main.py"], "--min-rgroup-occurrence") == 2
    assert _default(PARSERS["extract_rgroups.py"], "--min-occurrence") == 2


CONFIG_ROWS = dict(re.findall(r"^\| `(\w+)` \| [^|]+ \| `([^`]+)` \|", CONFIG_MD, re.M))


def test_config_md_documents_every_config_key():
    keys = set(main.flatten_config(json.loads((ROOT / "config.json").read_text())))
    assert sorted(keys - set(CONFIG_ROWS)) == []


def test_config_md_keys_and_defaults_match_parser():
    actions = {a.dest: a for a in PARSERS["main.py"]._actions}
    assert sorted(set(CONFIG_ROWS) - set(actions)) == []
    for key, value in CONFIG_ROWS.items():
        assert json.loads(value) == actions[key].default, key
