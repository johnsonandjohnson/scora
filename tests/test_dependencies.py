"""The third-party packages the code imports are exactly the declared dependencies."""

import ast
import importlib.metadata
import re
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SOURCES = [
    *(ROOT / "src").rglob("*.py"),
    ROOT / "main.py",
    ROOT / "extract_rgroups.py",
    *(ROOT / "examples").glob("*.py"),
]
LOCAL_MODULES = {"src", "scora", "main", "extract_rgroups"}
# Needed at runtime but never imported by name: pandas loads it to read and write parquet.
RUNTIME_ONLY = {"pyarrow"}


def _imported_modules():
    names = set()
    for path in SOURCES:
        for node in ast.walk(ast.parse(path.read_text(), filename=str(path))):
            if isinstance(node, ast.Import):
                names.update(alias.name.split(".")[0] for alias in node.names)
            elif isinstance(node, ast.ImportFrom) and node.level == 0:
                names.add(node.module.split(".")[0])
    return names - LOCAL_MODULES - set(sys.stdlib_module_names)


def _normalize(name):
    return re.sub(r"[-_.]+", "-", name).lower()


def _declared_distributions():
    pyproject = tomllib.loads((ROOT / "pyproject.toml").read_text())
    return {
        _normalize(re.split(r"[\s<>=!~;\[]", req, maxsplit=1)[0])
        for req in pyproject["project"]["dependencies"]
    }


def test_imports_match_declared_dependencies():
    module_to_dists = importlib.metadata.packages_distributions()
    unresolved = set()
    imported = set()
    for module in _imported_modules():
        dists = module_to_dists.get(module)
        if not dists:
            unresolved.add(module)
            continue
        imported.update(_normalize(d) for d in dists)

    assert not unresolved, f"imports with no installed distribution: {sorted(unresolved)}"
    declared = _declared_distributions()
    assert imported - declared == set(), "imported but not declared in [project.dependencies]"
    assert declared - imported - RUNTIME_ONLY == set(), "declared but never imported"
