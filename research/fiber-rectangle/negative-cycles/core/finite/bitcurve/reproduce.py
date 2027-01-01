"""Verify each primary certificate line for line, optionally rebuilding both large jets."""
from argparse import ArgumentParser
from pathlib import Path
import subprocess as sp
import sys


def check(name):
    root = Path(__file__).resolve().parent
    out = sp.check_output([sys.executable, "-B", "-X", "utf8", name + ".py"], cwd=root)
    ref = (root / (name + ".txt")).read_text(encoding="ascii")
    if out.decode("ascii").replace("\r\n", "\n") != ref:
        raise SystemExit(f"{name}: mismatch")
    print(f"{name}.txt OK", flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--large", action="store_true", help="also rebuild R(0), R'(0) and R(-1)")
    opt = parser.parse_args()
    if opt.large:
        check("jet0")
        check("oddgerm")
    for name in ("jets", "gap", "combine", "even", "odd"):
        check(name)
