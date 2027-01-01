"""Run fixed test seeds, then compare standard output with the archived logs."""
import argparse
import difflib
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
CASES = {
    "tests": [
        ["dfa.root"],
        ["dfa.root", "--seed", "1337", "--cases", "1600"],
        ["dfa.shrink"],
        ["dfa.pool"],
        ["checks.integrated"],
    ],
    "binary4": [["checks.binary4"]],
    "reps5": [["checks.reps5"]],
    "exact5": [],
    "sampler": [["checks.sampler"]],
    "packing": [["checks.packing"]],
    "generators": [["checks.generators"]],
}


def run(case):
    parts = []
    if case == "exact5":
        compiler = shlex.split(os.environ.get("CXX", "g++"))
        with tempfile.TemporaryDirectory() as tmp:
            exe = str(Path(tmp) / "exact5")
            subprocess.run(compiler + ["-std=c++17", "-O3", "-Wall", "-Wextra",
                                        "checks/exact5.cpp", "-o", exe], cwd=ROOT, check=True)
            parts.append(subprocess.check_output([exe], cwd=ROOT))
    else:
        for args in CASES[case]:
            env = dict(os.environ, PYTHONHASHSEED="0", PYTHONOPTIMIZE="")
            parts.append(subprocess.check_output([sys.executable, "-B", "-m", *args],
                                                 cwd=ROOT, env=env))
    expected = (ROOT / "expected" / (case + ".txt")).read_bytes()
    actual = b"".join(parts)
    if expected != actual:
        diff = difflib.unified_diff(expected.decode().splitlines(True),
                                    actual.decode().splitlines(True), "expected", "observed")
        sys.stderr.writelines(diff)
        raise SystemExit(f"Output differs for {case}")
    print(f"PASS  {case}", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["all", *CASES], nargs="?", default="all")
    args = parser.parse_args()
    for name in CASES if args.case == "all" else [args.case]:
        run(name)
