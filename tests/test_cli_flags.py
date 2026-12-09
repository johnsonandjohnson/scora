"""Every main.py option reaches the code: a parsed flag that nothing reads is a silent no-op."""

import re
from pathlib import Path

import pytest

from main import build_parser

SOURCE = (Path(__file__).resolve().parent.parent / "main.py").read_text()
DESTS = sorted(a.dest for a in build_parser()._actions if a.dest != "help")


@pytest.mark.parametrize("dest", DESTS)
def test_option_is_read(dest):
    assert re.search(rf"params(\.get\(|\[)['\"]{dest}['\"]|args\.{dest}\b", SOURCE), f"--{dest} is parsed but never read"
