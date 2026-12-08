"""Configuración común de pytest.

Modo estricto ``RDIC_REQUIRE_CORE=1`` (plan de la etapa 1, T-03): si falta la extensión C++
(``core.HAVE_CORE`` es ``False``) o no se puede importar ``h5py``, la sesión termina con error
antes de ejecutar ningún test. Así una compilación fallida no se queda en tests omitidos y una
ejecución en verde. Sin la variable (o con otro valor), el comportamiento no cambia: los tests
que necesitan la extensión o ``h5py`` se omiten.
"""

from __future__ import annotations

import os

import pytest

REQUIRE_CORE_ENV = "RDIC_REQUIRE_CORE"


def missing_requirements() -> list[str]:
    """Lista de lo que falta para ejecutar la suite completa (vacía si no falta nada)."""
    from richelieu_dic import core

    missing = []
    if not core.HAVE_CORE:
        missing.append("extensión C++ richelieu_dic._core (HAVE_CORE = False)")
    try:
        import h5py  # noqa: F401
    except ImportError:
        missing.append("h5py")
    return missing


def pytest_sessionstart(session: pytest.Session) -> None:
    if os.environ.get(REQUIRE_CORE_ENV) != "1":
        return
    missing = missing_requirements()
    if missing:
        pytest.exit(
            f"{REQUIRE_CORE_ENV}=1 y falta: {'; '.join(missing)}",
            returncode=pytest.ExitCode.USAGE_ERROR,
        )
