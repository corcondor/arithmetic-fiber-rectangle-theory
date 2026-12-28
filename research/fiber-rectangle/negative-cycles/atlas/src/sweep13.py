"""Low-storage K13 census. Python 3.10+, no third party packages.

Run in a private working directory with compiled parents, profile13 and
census13. Include their .exe extensions when compiling on Windows.
Full runs can take hours. The binary part files are temporary and should
be regenerated after changing compilers, sources, or root ordering.
"""
import argparse
import re
import subprocess
import os
from pathlib import Path
from time import monotonic

if not __debug__:
    raise RuntimeError("Run without -O")
WINDOW = getattr(subprocess,"CREATE_NO_WINDOW",0)
SUFFIX = ".exe" if os.name == "nt" else ""


def command(prog, *args):
    return [str(Path(prog + SUFFIX).resolve()), *(str(a) for a in args)]


def capture(name, prog, *args):
    cmd = command(prog, *args)
    started = monotonic()
    print("running", *cmd, flush=True)
    with open(name, "wb") as out:
        subprocess.run(cmd, stdout=out, check=True, creationflags=WINDOW)
    print("wrote", name, "seconds", round(monotonic()-started, 2), flush=True)


def profile(file, step):
    data = Path(file).read_text(encoding="ascii")
    assert data.startswith(f"divisor {step}, mode 0\nrange 0..143 ")
    row = next(t for t in data.splitlines() if t.startswith("b3 "))
    values = dict((int(k), int(v)) for k, v in re.findall(r"(\d+):(\d+)", row))
    assert sorted(values) == list(range(144))
    assert sum(values.values()) == int(re.search(r" rows (\d+) ", data)[1])
    return values


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--divisor", type=int, default=1,
                        help="Only divisor 1 gives a full census")
    parser.add_argument("--ends", type=int, nargs="+",
                        default=[124, 128, 130, *range(132, 144)])
    parser.add_argument("--use-profile", type=Path, help="Reuse a previous mode-0 profile from the same build")
    parser.add_argument("--from-part", type=int, default=1,
                        help="Resume at this 1-based part index with earlier .dat files present")
    parser.add_argument("--until-part", type=int, help="Stop after recording this part")
    parser.add_argument("--collect-only", action="store_true", help="All parts already recorded")
    args = parser.parse_args()
    t, step, ends = args.threads, args.divisor, args.ends
    assert step > 0 and t > 0
    assert sorted(set(ends)) == ends and ends[0] >= 0 and ends[-1] == 143
    assert 1 <= args.from_part <= len(ends)
    tag = "" if step == 1 else f"_d{step}"
    if not Path("s11.bin").exists():
        subprocess.run(command("parents"), check=True, creationflags=WINDOW)
    assert Path("s11.bin").stat().st_size == 1182004*8
    if not args.collect_only:
        path = args.use_profile or Path(f"profile13{tag}.txt")
        if args.use_profile is None:
            capture(path, "profile13", t, step, 0, 0, 143)
        nums = profile(path, step)
        for ix, (L, H) in enumerate(zip([0]+[v+1 for v in ends], ends), 1):
            if ix >= args.from_part:
                count = sum(nums[j] for j in range(L, H+1))
                capture(f"record13_{L}_{H}{tag}.txt", "census13", "record", t, step, L, H, count)
            if ix == args.until_part:
                return
    file = Path(f"histogram13{tag}.txt")
    capture(file, "census13", "collect", t, step, 0, 143, *ends)
    print(*file.read_text(encoding="ascii").splitlines()[-3:], sep="\n")


if __name__ == "__main__":
    main()
