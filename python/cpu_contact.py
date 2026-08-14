# SPDX-License-Identifier: Apache-2.0
"""ctypes loader for cpu_contact."""

from __future__ import annotations

import ctypes
import os
from pathlib import Path


CPU_CONTACT_OK = 0
CPU_CONTACT_CAP_ELASTIC = 1 << 4
CPU_CONTACT_CAP_CONTACT = 1 << 5
CPU_CONTACT_CAP_STRAIN_LIMIT = 1 << 6


class CpuContactParam(ctypes.Structure):
    _fields_ = [
        ("size", ctypes.c_uint32),
        ("max_iters", ctypes.c_int32),
        ("dt", ctypes.c_double),
        ("young_modulus", ctypes.c_double),
        ("bend", ctypes.c_double),
        ("strain_limit", ctypes.c_double),
        ("air_drag", ctypes.c_double),
        ("stitch_stiffness", ctypes.c_double),
        ("contact_gap", ctypes.c_double),
        ("gravity", ctypes.c_double * 3),
        ("contact_self", ctypes.c_int32),
    ]


class CpuContactReport(ctypes.Structure):
    _fields_ = [
        ("frames_advanced", ctypes.c_int32),
        ("frames_rejected", ctypes.c_int32),
        ("physics_implemented", ctypes.c_int32),
        ("intersection_count", ctypes.c_int32),
        ("time", ctypes.c_double),
        ("max_strain", ctypes.c_double),
    ]


def _add_dll_dir(folder: Path) -> None:
    if os.name != "nt":
        return
    adder = getattr(os, "add_dll_directory", None)
    if adder is not None:
        adder(str(folder))
        return
    os.environ["PATH"] = str(folder) + os.pathsep + os.environ.get("PATH", "")


def load(path: str | os.PathLike[str] | None = None) -> ctypes.CDLL:
    if path is not None:
        candidate = Path(path)
        if not candidate.is_file():
            raise FileNotFoundError(str(candidate))
        _add_dll_dir(candidate.resolve().parent)
        lib = ctypes.CDLL(str(candidate))
        _bind(lib)
        return lib
    candidates: list[Path] = []
    env = os.environ.get("CPU_CONTACT_DLL", "").strip()
    if env:
        candidates.append(Path(env))
    here = Path(__file__).resolve().parent.parent
    for folder in (here / "build", here / "build" / "Release"):
        for name in ("cpu_contact.dll", "libcpu_contact.so", "libcpu_contact.dylib"):
            candidates.append(folder / name)
    last = "cpu_contact library not found"
    tried: list[str] = []
    for candidate in candidates:
        tried.append(str(candidate))
        if not candidate.is_file():
            continue
        _add_dll_dir(candidate.resolve().parent)
        try:
            lib = ctypes.CDLL(str(candidate))
        except OSError as exc:
            last = f"cannot load {candidate}: {exc}"
            continue
        _bind(lib)
        return lib
    raise FileNotFoundError(f"{last}; searched: {tried}")


def _bind(lib: ctypes.CDLL) -> None:
    lib.cpu_contact_version.restype = ctypes.c_char_p
    lib.cpu_contact_capabilities.restype = ctypes.c_uint32
    lib.cpu_contact_create.restype = ctypes.c_void_p
    lib.cpu_contact_destroy.argtypes = [ctypes.c_void_p]
    lib.cpu_contact_add_shell.argtypes = [
        ctypes.c_void_p,
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int32,
        ctypes.POINTER(ctypes.c_int32),
        ctypes.c_int32,
    ]
    lib.cpu_contact_add_shell.restype = ctypes.c_int
    lib.cpu_contact_add_static.argtypes = lib.cpu_contact_add_shell.argtypes
    lib.cpu_contact_add_static.restype = ctypes.c_int
    lib.cpu_contact_set_stitches.argtypes = [
        ctypes.c_void_p,
        ctypes.POINTER(ctypes.c_int32),
        ctypes.c_int32,
    ]
    lib.cpu_contact_set_stitches.restype = ctypes.c_int
    lib.cpu_contact_set_edge_springs.argtypes = [
        ctypes.c_void_p,
        ctypes.POINTER(ctypes.c_int32),
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int32,
    ]
    lib.cpu_contact_set_edge_springs.restype = ctypes.c_int
    lib.cpu_contact_update_static.argtypes = [
        ctypes.c_void_p,
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int32,
    ]
    lib.cpu_contact_update_static.restype = ctypes.c_int
    lib.cpu_contact_set_face_uv.argtypes = [
        ctypes.c_void_p,
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int32,
    ]
    lib.cpu_contact_set_face_uv.restype = ctypes.c_int
    lib.cpu_contact_set_param.argtypes = [
        ctypes.c_void_p,
        ctypes.POINTER(CpuContactParam),
    ]
    lib.cpu_contact_set_param.restype = ctypes.c_int
    lib.cpu_contact_step.argtypes = [
        ctypes.c_void_p,
        ctypes.c_int32,
        ctypes.POINTER(CpuContactReport),
    ]
    lib.cpu_contact_step.restype = ctypes.c_int
    lib.cpu_contact_fetch.argtypes = [
        ctypes.c_void_p,
        ctypes.POINTER(ctypes.c_double),
        ctypes.c_int32,
    ]
    lib.cpu_contact_fetch.restype = ctypes.c_int
    lib.cpu_contact_intersection_count.argtypes = [ctypes.c_void_p]
    lib.cpu_contact_intersection_count.restype = ctypes.c_int32
    lib.cpu_contact_max_strain.argtypes = [ctypes.c_void_p]
    lib.cpu_contact_max_strain.restype = ctypes.c_double
    lib.cpu_contact_n_verts.argtypes = [ctypes.c_void_p]
    lib.cpu_contact_n_verts.restype = ctypes.c_int32
    lib.cpu_contact_n_edge_springs.argtypes = [ctypes.c_void_p]
    lib.cpu_contact_n_edge_springs.restype = ctypes.c_int32
    lib.cpu_contact_param_default.argtypes = [ctypes.POINTER(CpuContactParam)]
    lib.cpu_contact_param_default.restype = ctypes.c_int
    lib.cpu_contact_last_error.argtypes = [ctypes.c_void_p]
    lib.cpu_contact_last_error.restype = ctypes.c_char_p
