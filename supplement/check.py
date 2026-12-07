"""Exact finite bounds for prime values of a x^2 + b y^(2k), by Tseng."""
from pathlib import Path
import os
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
DEN = 10**17
UPPER = [
    933659307253918, 250812308224996, 13503438241939, 374839680590,
    3519163265, 20049892, 253683, 42322, 15038, 3050, 1170, 197, 90,
]


def run(*args, data=None):
    proc = subprocess.run(args, input=data, capture_output=True, text=True)
    if proc.returncode:
        print(proc.stdout, proc.stderr, file=sys.stderr)
        proc.check_returncode()
    return proc.stdout, proc.stderr


def verify():
    if not __debug__:
        raise RuntimeError("Run Python with assertions enabled.")
    shutil.copy(HERE / "weights.txt", "weights.txt")
    vertices, _ = run(sys.executable, "-IBS", HERE / "vertices.py")
    print(vertices, flush=True)
    assert "112992 minimum 2160004 / 360000" in vertices
    table, _ = run(sys.executable, "-IBS", HERE / "stopping.py")
    Path("stopping.inc").write_text(table)
    for name in ("short", "slices", "triples"):
        run(os.environ.get("CXX", "clang++"), "-O3", "-std=c++17",
            "-ftrapv", "-fsanitize=undefined", "-fno-sanitize-recover=all",
            "-I.", HERE / (name + ".cpp"), "-o", name)

    out, _ = run("./short")
    print(out, flush=True)
    assert "total 78259307925652270 / 100000000000000000" in out
    background = 78259307925652270
    for m, value in enumerate(UPPER, 5):
        out, _ = run("./slices", str(m))
        print(out.strip(), flush=True)
        assert out.split()[-3:] == [str(value), "/", str(10**16)]
        background += 10 * value

    weights = Path("weights.txt").read_text()
    out, report = run("./triples", data=weights)
    nodes = [list(map(int, line.split()[1:])) for line in weights.splitlines()
             if line.startswith("t ")]
    prices = [list(map(int, line.split())) for line in out.splitlines()]
    assert len(nodes) == len(prices) == 1594
    assert all(a[:3] == b[:3] for a, b in zip(nodes, prices))
    numerator = sum(a[3] * b[3] for a, b in zip(nodes, prices))
    triples = (numerator + 9999) // 10000
    print(report, numerator, flush=True)
    assert f": {triples}, cells 12041278" in report
    total = background + 100 * triples
    print("Total upper bound", total, "/", DEN)
    assert total <= 996 * DEN // 1000


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        os.chdir(tmp)
        try:
            verify()
        finally:
            os.chdir(HERE)
