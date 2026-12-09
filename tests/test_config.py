"""config.json mirrors the CLI: same keys, same defaults."""

import json
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from main import build_parser, flatten_config

CONFIG = flatten_config(json.loads((Path(__file__).resolve().parent.parent / "config.json").read_text()))
PARSER = build_parser()
DESTS = {action.dest for action in PARSER._actions}


def test_every_config_key_is_a_cli_option():
    assert set(CONFIG) - DESTS == set()


@pytest.mark.parametrize("key", sorted(CONFIG))
def test_config_value_equals_cli_default(key):
    assert CONFIG[key] == PARSER.get_default(key)
