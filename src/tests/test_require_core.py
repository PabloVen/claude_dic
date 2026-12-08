"""Tests del modo estricto RDIC_REQUIRE_CORE (conftest.py, T-03).

Cada caso lanza una sesión de pytest en un subproceso en la que se simula la falta de la
extensión C++ (``core.HAVE_CORE = False``) o de ``h5py`` (``sys.modules["h5py"] = None``), y
comprueba el código de salida.
"""

from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

# Un test cualquiera que no necesita ni la extensión ni h5py.
TARGET = str(Path(__file__).with_name("test_core.py")) + "::test_reference_value"

SCRIPT = """
import sys
import pytest
from richelieu_dic import core

if "core" in sys.argv[1]:
    core.HAVE_CORE = False
if "h5py" in sys.argv[1]:
    sys.modules["h5py"] = None  # hace que "import h5py" lance ImportError

sys.exit(int(pytest.main(["-q", "-p", "no:cacheprovider", sys.argv[2]])))
"""


def run_session(simulate: str, require: str | None) -> subprocess.CompletedProcess:
    env = dict(os.environ)
    env.pop("RDIC_REQUIRE_CORE", None)
    if require is not None:
        env["RDIC_REQUIRE_CORE"] = require
    return subprocess.run(
        [sys.executable, "-c", SCRIPT, simulate, TARGET],
        env=env,
        check=False,  # se comprueba el código de salida en cada test
        capture_output=True,
        text=True,
        timeout=120,
    )


@pytest.mark.parametrize("simulate", ["core", "h5py", "core+h5py"])
def test_strict_mode_fails_when_something_is_missing(simulate):
    res = run_session(simulate, require="1")
    assert res.returncode == int(pytest.ExitCode.USAGE_ERROR), res.stdout + res.stderr
    out = res.stdout + res.stderr
    assert "RDIC_REQUIRE_CORE=1" in out
    if "core" in simulate:
        assert "HAVE_CORE = False" in out
    if "h5py" in simulate:
        assert "h5py" in out


@pytest.mark.parametrize("require", [None, "0"])
def test_without_strict_mode_behaviour_is_unchanged(require):
    res = run_session("core+h5py", require=require)
    assert res.returncode == 0, res.stdout + res.stderr
    assert "1 passed" in res.stdout
