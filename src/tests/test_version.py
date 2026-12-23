"""La versión está en tres sitios (D-013): los tres, el paquete y la extensión deben coincidir."""

from __future__ import annotations

import re
from pathlib import Path

import pytest

import richelieu_dic
from richelieu_dic import core

RAIZ = Path(__file__).resolve().parents[2]
SITIOS = {
    "CMakeLists.txt": r"^project\(richelieu_dic VERSION (\S+) ",
    "pyproject.toml": r'^version = "([^"]+)"',
    "src/richelieu_dic/__init__.py": r'__version__ = "([^"+]+)\+src"',
}


def _version(fichero: str) -> str:
    v = re.findall(SITIOS[fichero], (RAIZ / fichero).read_text(encoding="utf-8"), re.MULTILINE)
    assert len(v) == 1, (fichero, v)
    return v[0]


def test_los_tres_sitios_coinciden():
    versiones = {f: _version(f) for f in SITIOS}
    assert len(set(versiones.values())) == 1, versiones


def test_paquete_instalado():
    """Si falla tras cambiar la versión, falta reinstalar: ``python -m pip install -e ".[dev]"``."""
    assert richelieu_dic.__version__.removesuffix("+src") == _version("pyproject.toml")


@pytest.mark.skipif(not core.HAVE_CORE, reason="sin la extensión C++")
def test_extension():
    assert core._core.version() == _version("CMakeLists.txt")
