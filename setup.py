import sys

from setuptools import setup, Extension
from setuptools.command.build_ext import build_ext
import pybind11


def _cpp_args():
    if sys.platform == "win32":
        return [
            "/O2",
            "/fp:fast",
            "/std:c++17",
            "/wd4244",
            "/wd4267",
            "/wd4305",
            "/wd4996",
        ]
    # "-fno-finite-math-only" overrides the part of "-ffast-math" that breaks
    # std::isnan / NaN sentinels used in hbond.h for the "atom not found" signal.
    # return ["-O3", "-ffast-math", "-fno-finite-math-only", "-std=c++17"]
    return [
        "-O3",
        "-ffast-math",
        "-fno-finite-math-only",
        # Not enabled: wheels must run on any CPU of the target architecture.
        # "-march=native",
        # "-mtune=native",
        # Link-time optimisation lets the compiler inline across the
        # translation units (Coor/Model accessors used by select, align, ...).
        "-flto",
        # Usually already in Python's CFLAGS; kept explicit for other builds.
        "-DNDEBUG",
        # std::thread (parallel SASA) on older glibc, e.g. manylinux wheels.
        "-pthread",
        "-std=c++17",
    ]


def _link_args():
    if sys.platform == "win32":
        return []
    # LTO needs the flag at link time too, or the objects are not optimised.
    return ["-flto", "-pthread"]


ext_modules = [
    Extension(
        "pdb_cpp.core",
        ["src/pdb_cpp/_core/pybind.cpp",
         "src/pdb_cpp/_core/Coor.cpp",
         "src/pdb_cpp/_core/Model.cpp",
         "src/pdb_cpp/_core/sasa.cpp",
         "src/pdb_cpp/_core/format/pdb.cpp",
         "src/pdb_cpp/_core/format/encode.cpp",
         "src/pdb_cpp/_core/format/mmcif.cpp",
         "src/pdb_cpp/_core/format/pqr.cpp",
         "src/pdb_cpp/_core/format/gro.cpp",
         "src/pdb_cpp/_core/select.cpp",
         "src/pdb_cpp/_core/sequence.cpp",
         "src/pdb_cpp/_core/align.cpp",
         "src/pdb_cpp/_core/seq_align.cpp",
         "src/pdb_cpp/_core/data/residue.cpp",
         "src/pdb_cpp/_core/TMalign_wrapper.cpp"],
        include_dirs=[
            pybind11.get_include(),
            "src/pdb_cpp/_core",
        ],
        extra_compile_args=_cpp_args(),
        extra_link_args=_link_args(),
        language="c++"
    ),
]

setup(
    name="pdb_cpp",
    package_dir={"": "src"},
    packages=["pdb_cpp"],
    ext_modules=ext_modules,
    cmdclass={'build_ext': build_ext},
)