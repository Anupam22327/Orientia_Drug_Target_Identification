"""Shared pytest fixtures: script loading and one isolated full pipeline run."""
import importlib.util
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts" / "common"))


def load_script(relative: str):
    """Import a numbered script (its file name is not a valid module name)."""
    path = ROOT / "scripts" / relative
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _run(destination: Path, tie_break: str) -> Path:
    """Copy inputs and reference results to a temporary root and run everything."""
    shutil.copytree(ROOT / "data" / "raw", destination / "data" / "raw")
    (destination / "data" / "metadata").mkdir(parents=True)
    shutil.copy(ROOT / "data/metadata/original_file_manifest.tsv", destination / "data/metadata")
    shutil.copytree(ROOT / "results", destination / "results",
                    ignore=shutil.ignore_patterns("recreated", "comparison"))
    shutil.copytree(ROOT / "legacy", destination / "legacy")
    command = [sys.executable, str(ROOT / "scripts/run_pipeline.py"), "--root", str(destination),
               "--tie-break", tie_break]
    if importlib.util.find_spec("openpyxl") is None:
        command.append("--skip-excel")
    # Run from an unrelated directory to prove paths do not depend on it.
    done = subprocess.run(command, cwd=destination.parent, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    return destination


@pytest.fixture(scope="session")
def documented_run(tmp_path_factory):
    return _run(tmp_path_factory.mktemp("documented") / "project", "documented")


@pytest.fixture(scope="session")
def historical_run(tmp_path_factory):
    return _run(tmp_path_factory.mktemp("historical") / "project", "historical")
