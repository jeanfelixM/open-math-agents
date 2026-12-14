"""Reproduce the exact finite certificate. Needs Python 3.10+ and a C++17 compiler."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parent

def run(*cmd, data=None):
    return subprocess.run(cmd, input=data, cwd=root, check=True,
                          stdout=subprocess.PIPE).stdout

def compare(expected, out):
    if expected != out:
        raise RuntimeError("output disagrees with reference values")

if __name__ == "__main__":
    if not __debug__ or sys.version_info < (3, 10):
        raise SystemExit("Use Python >= 3.10 with assertions enabled")
    with tempfile.TemporaryDirectory() as tmp:
        binary = Path(tmp) / "trace"
        run(os.environ.get("CXX", "clang++"), "-std=c++17", "-O3",
            "-Wall", "-Wextra", "simple.cpp", "-o", binary)
        test = run(sys.executable, "-B", "test.py", data=run(binary, "test"))
        print(test.decode().strip())
        stream = run(binary)
        compare(b'residual 4 4 4\nresidual 5 4 4\nresidual 6 4 4\nresidual 4 4 4 1\nresidual 5 4 4 1\nresidual 4 4 4 1 1\nresidual 4 4 4 2\nresidual 5 5 4\nresidual 7 5 4\nresidual 6 5 5\nresidual 7 5 5 5\nresidual 8 5 5 5\nresidual 10 5 5 5\nresidual 12 5 5 5\nresidual 5 5 5 5 2\nresidual 5 5 5 5 3\nresidual 6 6 4\nresidual 9 6 5 5\nresidual 7 6 6 6 6 2\nresidual 8 6 6 6 6 2\nresidual 7 6 6 6 6 2 1\nresidual 7 6 6 6 6 3\nresidual 7 7 6 6 6 2\nchecked 67820, largest order 128\nnonzero 163 67409, then 167 384, then 173 4, residual 23\n', stream)
        print(*stream.decode().splitlines()[-2:], sep="\n")
        out = run(sys.executable, "-B", "residual.py", data=stream)
        compare(b'(4, 4, 4) -8\n(5, 4, 4) 20\n(6, 4, 4) 7\n(4, 4, 4, 1) -22\n(5, 4, 4, 1) 11\n(4, 4, 4, 1, 1) -68\n(4, 4, 4, 2) -21\n(5, 5, 4) 26\n(7, 5, 4) -30\n(6, 5, 5) 92\n(7, 5, 5, 5) -1308\n(8, 5, 5, 5) -1106\n(10, 5, 5, 5) 2186\n(12, 5, 5, 5) -5421\n(5, 5, 5, 5, 2) -1366\n(5, 5, 5, 5, 3) -3024\n(6, 6, 4) 3\n(9, 6, 5, 5) 1360\n(7, 6, 6, 6, 6, 2) 40320\n(8, 6, 6, 6, 6, 2) -32041\n(7, 6, 6, 6, 6, 2, 1) 13169\n(7, 6, 6, 6, 6, 3) 42702\n(7, 7, 6, 6, 6, 2) 56369\nNonzero wedge witnesses: 23\n', out)
        print(out.decode().splitlines()[-1])
        print("Exact agreement with both reference tables.")

