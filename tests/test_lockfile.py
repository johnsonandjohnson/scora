import re
from pathlib import Path

PUBLIC_HOSTS = {"pypi.org", "files.pythonhosted.org"}


def test_lockfile_resolves_only_from_public_pypi():
    lock = (Path(__file__).parent.parent / "uv.lock").read_text()
    hosts = set(re.findall(r'"https?://(?:[^@/"]+@)?([^/":]+)', lock))
    assert hosts <= PUBLIC_HOSTS, (
        f"uv.lock references non-public hosts {sorted(hosts - PUBLIC_HOSTS)}; "
        "relock with: UV_NO_CONFIG=1 uv lock --default-index https://pypi.org/simple"
    )
