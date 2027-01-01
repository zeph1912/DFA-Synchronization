"""Decide synchronizability of a complete DFA described by a JSON object."""
import argparse
from collections import Counter
import json
from pathlib import Path
from random import Random
import sys

from dfa.reference import decide, pair_truth


def parse_table(data):
    """Check letter-major input and infer the state count when possible."""
    if not isinstance(data, dict) or set(data) - {"letters", "states"}:
        raise ValueError("expected a JSON object with letters and optionally states")
    columns = data.get("letters")
    if not isinstance(columns, list) or any(type(a) is not list for a in columns):
        raise ValueError("letters must be a list of transition arrays")
    n = data.get("states", len(columns[0]) if columns else None)
    if type(n) is not int or n < 1:
        raise ValueError("set states to a positive integer for an empty alphabet or missing size")
    for i, col in enumerate(columns):
        if len(col) != n:
            raise ValueError(f"letter {i} must have {n} targets")
        for j, target in enumerate(col):
            if type(target) is not int or not 0 <= target < n:
                raise ValueError(f"letters[{i}][{j}] must be an integer from 0 to {n - 1}")
    return n, tuple(tuple(col) for col in columns)


def solve(data, mode="both", seed=0, restart=False):
    n, letters = parse_table(data)
    result = {"states": n, "alphabet_size": len(letters)}
    if mode in ("reference", "both"):
        stats = Counter()
        verdict = decide(letters, Random(seed), stats, high=restart) if letters else n == 1
        result["reference"] = {
            "answer": verdict,
            "seed": seed,
            "restart": restart,
            "timeout": bool(stats["timeouts"] or stats["sampler timeouts"]),
            "counts": dict(stats),
        }
    if mode in ("exact", "both"):
        result["exact"] = pair_truth(letters) if letters else n == 1
    if mode == "both":
        result["match"] = result["reference"]["answer"] == result["exact"]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", help="JSON input path, or - for standard input")
    parser.add_argument("--mode", choices=("both", "reference", "exact"), default="both",
                        help="run both the reference and pair searches (default), or just one")
    parser.add_argument("--seed", type=int, default=0, help="reference PRNG seed (default 0)")
    parser.add_argument("--restart", action="store_true",
                        help="restart above half the size of the sink in the reference search")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run without Python optimization so that assertions are active")
    if args.restart and args.mode == "exact":
        parser.error("--restart applies only to the reference search")
    try:
        text = sys.stdin.read() if args.input == "-" else Path(args.input).read_text(encoding="utf-8")
        data = json.loads(text)
        answer = solve(data, args.mode, args.seed, args.restart)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    print(json.dumps(answer, sort_keys=True))
    return 1 if answer.get("match") is False else 0


if __name__ == "__main__":
    raise SystemExit(main())
