"""Entrada/salida: proyecto HDF5 e imágenes TIFF."""

from .images import image_sha256, load_camera_tiff, load_tiff, save_tiff

__all__ = ["Project", "image_sha256", "load_camera_tiff", "load_tiff", "save_tiff"]


def __getattr__(name):  # importación diferida: h5py solo hace falta para el proyecto
    if name == "Project":
        from .project import Project

        return Project
    raise AttributeError(name)
