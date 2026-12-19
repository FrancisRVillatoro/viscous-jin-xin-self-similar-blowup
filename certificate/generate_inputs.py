#!/usr/bin/env python3
"""Rebuild the seven input tables of the certificate from the sources in generation/.

Without arguments the tables are rebuilt in temporary storage, checked with stationary.py
and compared with the archived tables of data/. With --output NEW_DIRECTORY the rebuilt
tables are saved instead. See GENERATION.md for the algorithms and the requirements.
"""
from pathlib import Path
import argparse
import gzip
import os
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
SOURCES = (
    "base/base/control_perfiles.py", "cola/verificar_cola.py",
    "semilla/inicio.py", "semilla/disparo.cpp", "semilla/reproducir.sh",
    "impar/semilla/inicio.py", "impar/semilla/reproducir.sh",
    "perfil/certificar_perfil.py", "impar/perfil/certificar_impar.py",
    "coeficientes/generar.py", "impar/coeficientes/generar.py",
)
BRANCHES = (("reference", "", "certificar_perfil.py"),
            ("odd", "impar", "certificar_impar.py"))
NAMES = (("semilla/semilla.txt", "nodes.txt"),
         ("perfil/inversa.txt.gz", "inverse.txt.gz"),
         ("coeficientes/coef.txt", "coefficients.txt"))


def run(cwd, *cmd):
    print("+", *map(str, cmd), flush=True)
    subprocess.run(cmd, cwd=cwd, check=True)


def build(root, data):
    # Only the listed source files enter the build. No input tables are read.
    for rel in SOURCES:
        dest = root / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(HERE / "generation" / rel, dest)
    run(root, sys.executable, "-B", "cola/verificar_cola.py", "--generar")
    data.mkdir(parents=True)
    shutil.copyfile(root / "cola/grafo.csv", data / "graph.csv")
    for branch, folder, inverse in BRANCHES:
        folder = root / folder
        print("Building", branch, flush=True)
        run(folder, "bash", "semilla/reproducir.sh")
        run(folder, sys.executable, "-B", "perfil/" + inverse, "--nueva-inversa")
        run(folder, sys.executable, "-B", "coeficientes/generar.py")
        (data / branch).mkdir()
        for source, target in NAMES:
            shutil.copyfile(folder / source, data / branch / target)


def matrix(path):
    with gzip.open(path, "rt", encoding="ascii") as fp:
        return [[int(c) for c in line.split()] for line in fp]


def compare(data):
    """Compare the rebuilt tables with the archived ones, file by file.

    The graph, the nodes and the panel coefficients come from integer or multiple-precision
    arithmetic and must be reproduced exactly. The two preconditioners are floating-point
    inverses, whose last digits can depend on the linear algebra library and on the hardware.
    For them the largest difference between corresponding entries is reported.
    """
    exact = True
    rounding = 0
    files = sorted(p.relative_to(data).as_posix() for p in data.rglob("*") if p.is_file())
    if len(files) != 7:
        raise RuntimeError("Expected seven tables")
    for name in files:
        new, old = data / name, HERE / "data" / name
        if new.read_bytes() == old.read_bytes():
            print("IDENTICAL ", name, flush=True)
        elif name.endswith("inverse.txt.gz"):
            a, b = matrix(old), matrix(new)
            if len(a) != len(b) or any(len(r) != len(t) for r, t in zip(a, b)):
                raise RuntimeError("Shape of " + name)
            diffs = [abs(x - y) for r, t in zip(a, b) for x, y in zip(r, t) if x != y]
            if diffs:
                rounding += 1
                print("ROUNDING  ", name, f"{len(diffs)} of {len(a)**2} entries differ, by at most "
                      f"{max(diffs) / 2**72:.3e}", flush=True)
            else:
                print("IDENTICAL ", name, "(same integers in a different gzip stream)", flush=True)
        else:
            exact = False
            print("DIFFERENT ", name, flush=True)
    if not exact:
        raise SystemExit("The graph, the nodes or the panel coefficients differ from the archived tables.")
    if rounding:
        plural = "s" if rounding > 1 else ""
        print(f"INPUTS_OK {7 - rounding} tables identical, {rounding} preconditioner{plural} equal up to "
              "rounding. The rebuilt preconditioners passed the tests of stationary.py above.", flush=True)
    else:
        print("INPUTS_OK 7 tables identical", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, metavar="NEW_DIRECTORY",
                        help="save the rebuilt tables after the stationary checks, without comparing them")
    args = parser.parse_args()
    if args.output is not None and (args.output.exists() or args.output.is_symlink()):
        parser.error("--output requires a new directory. No files have been overwritten.")
    os.environ.update(PYTHONDONTWRITEBYTECODE="1", PYTHONOPTIMIZE="0",
                      PYTHONUTF8="1", OPENBLAS_NUM_THREADS="1",
                      BLIS_NUM_THREADS="1", MKL_NUM_THREADS="1",
                      VECLIB_MAXIMUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
    with tempfile.TemporaryDirectory(prefix="blowup-build-") as tmp:
        base = Path(tmp).resolve()
        certificate = base / "replay" / "certificate"
        data = certificate / "data"
        build(base / "source", data)
        shutil.copyfile(HERE / "stationary.py", certificate / "stationary.py")
        run(certificate, sys.executable, "-B", "stationary.py")
        if args.output is None:
            compare(data)
        else:
            shutil.copytree(data, args.output)
            print("GENERATED_INPUTS_SAVED", args.output)


if __name__ == "__main__":
    main()
