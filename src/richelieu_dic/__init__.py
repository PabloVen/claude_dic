"""richelieu_dic: DIC 3D con calidad metrológica para ensayos mecánicos."""

from importlib import metadata as _metadata

try:
    __version__ = _metadata.version("richelieu-dic")
except _metadata.PackageNotFoundError:  # ejecución desde el árbol de fuentes sin instalar
    __version__ = "0.3.0+src"

__all__ = ["__version__"]
