"""Rebuild both covers, match all zeros, and optionally run the official checker."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
KINDS = ("XXXY", "XXYY", "XXR", "XYR", "RR")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--compiler", default="clang++")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--checker", type=Path, help="original OpenPhysics check.py")
    parser.add_argument("--save", type=Path, help="directory for the complete run outputs")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("--jobs must be positive")
    if args.save:
        args.save.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(prefix="physics34-symmetry-") as build_dir:
        build = Path(build_dir)
        for name, extra in [("potential", []), ("forces", ["-DBODY_CHECK", "-frounding-math"])]:
            executable = build / name
            subprocess.run([args.compiler, "-std=c++17", "-O3", "-fno-fast-math",
                            "-ffp-contract=off", *extra, str(HERE / "cover.cpp"),
                            "-o", str(executable)], check=True)
            def run_kind(kind):
                return subprocess.check_output([str(executable), str(HERE/"centres.txt"), kind], text=True)
            with ThreadPoolExecutor(max_workers=min(args.jobs,len(KINDS))) as pool:
                results = "".join(pool.map(run_kind, KINDS))
            transcript = (args.save or build) / f"cover-{name}.txt"
            transcript.write_text(results)
            print(name, flush=True)
            for line in results.splitlines():
                if line.startswith("covered "):
                    print(line, flush=True)
            identification = subprocess.check_output(
                [sys.executable, "-IB", str(HERE/"identify.py"), str(transcript),
                 str(HERE.parent/"submission"/"ccs.json")], text=True)
            print(identification, end="", flush=True)
            if args.save:
                (args.save / f"matched-{name}.txt").write_text(identification)

        if args.checker:
            output = subprocess.check_output([sys.executable, "-IB", str(args.checker.resolve()),
                                             str(HERE.parent/"submission")], cwd=build, text=True)
            print(output, end="")
            verdict = json.loads(output.strip().splitlines()[-1])
            if not (verdict["valid"] and verdict["certified"] == 20 and verdict["milestone"] == "L2"):
                raise RuntimeError("unexpected verdict for the full eight-body boxes")
            if args.save:
                (args.save/"official_check.txt").write_text(output)


if __name__ == "__main__":
    main()
