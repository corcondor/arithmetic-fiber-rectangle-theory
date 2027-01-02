"""Build in a temporary directory, without using installed binaries of this project."""
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
from contextlib import contextmanager


@contextmanager
def executable(stem):
    cxx = shutil.which(os.environ.get("CXX", "g++"))
    if not cxx:
        raise RuntimeError("Set CXX to a C++17 compiler (g++ or clang++).")
    if not __debug__:
        raise RuntimeError("Run Python without -O.")
    env = os.environ.copy()
    extra = []
    # On TDM under Windows the MSYS and TDM headers can conflict.
    if os.name == "nt" and "tdm-gcc" in cxx.lower():
        for label in ("CPLUS_INCLUDE_PATH", "C_INCLUDE_PATH", "CPATH"):
            env.pop(label, None)
        def gcc(arg):
            return subprocess.check_output([cxx, arg], text=True, env=env).strip()
        target = gcc("-dumpmachine")
        inc = Path(gcc("-print-file-name=include")).resolve()
        c = inc / "c++"
        folders = [c, c / target, c / "backward", inc, inc.parent / "include-fixed",
                   Path(cxx).parent.parent / target / "include"]
        if all(q.is_dir() for q in (c, inc, folders[-1])):
            extra = ["-nostdinc", "-nostdinc++"]
            for path in folders:
                extra.extend(["-isystem", str(path)])
    with tempfile.TemporaryDirectory(prefix="orbit-") as folder:
        path = Path(folder) / (stem + (".exe" if os.name == "nt" else ""))
        subprocess.run([cxx, "-std=c++17", "-O3", "-UNDEBUG", *extra, "-o",
                        str(path), str(Path(__file__).with_name(stem + ".cpp"))],
                       env=env, check=True)
        yield str(path)


def run(stem, rows):
    data = "".join(" ".join(map(str, row)) + "\n" for row in rows)
    with executable(stem) as file:
        out = subprocess.check_output([file], input=data, text=True)
    return out.splitlines()
