#!/usr/bin/env python3
"""Run the finite checks used by the optimality proofs.

Run with no arguments for all checks, or select one or more groups by name.
The 'many', 'six', 'seven', 'eight' and 'nine' groups use a C++20 compiler
with signed __int128 and can take several minutes.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from time import monotonic
import os
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
GROUPS = {
    "square": ("constants","graphs","fan","square-four"),
    "thirds": ("thirds",),
    "fourths": ("four_reduction","four_ear_local","four_ear","four_roots","four_link",
                "triangle_graphs","triangle_local","triangle_boxes"),
    "fifths": ("five_graphs","five_local","five_boxes"),
    "many": ("five_interior","five_metric","five_calibration","five_pins","five_disk",
             "five_global","five_many","five_finite"),
    "six": ("triangle_six","six_scalars","six","six_tree","six_local","six_wheel","six_example","pentagon",
            "hexagon_six","hexagon_six_local","six_reduction","six_angles","six_finite","six_many"),
    "seven": ("hexagon","small_cells","small_seven","triangle_seven","triangle_seven_local","seven_reduction","seven_angles","seven_finite","seven_many"),
    "eight": ("small_cells","triangle_corners","triangle_eight","triangle_eight_local","square_eight","square_eight_local","eight_reduction",
              "small_eight","eight_angles","eight_finite","eight_many"),
    "ten": ("triangle_corners","triangle_ten"),
    "nine": ("small_cells","triangle_corners","triangle_nine","triangle_nine_local","square_nine","square_nine_local"),
    "lemmas": ("regular_wall","small_cells","wall_gain","triangle_corners"),
}
# Start the longer jobs first so that the remaining work can run alongside them.
LONG = ["triangle_nine_local","eight_finite","triangle_nine","seven_finite","eight_reduction","triangle_eight_local","square_nine_local","five_finite","seven_reduction","eight_many","triangle_ten","small_eight","square_nine","six_finite","seven_many","five_boxes","six_wheel","hexagon_six","hexagon","five_graphs","six","five_calibration"]


def command(cmd):
    proc = subprocess.run(cmd,cwd=ROOT,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    if proc.returncode:
        raise RuntimeError("Failed while running "+" ".join(map(str,cmd))+"\n"+proc.stdout)
    return proc.stdout


def test(name, jobs):
    start = monotonic()
    py = [sys.executable,"-B"]
    if name=="five_global":
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp)/"global"
            out = command([os.environ.get("CXX","c++"),"-std=c++20","-O3",
                           ROOT/"checks"/"five_global.cpp","-o",exe])
            out += command([exe])
    elif name=="square-four":
        # The four-piece square proof and its checker live at the repository root.
        out = command(py+[ROOT.parent/"source"/"verify.py"])
    else:
        args = []
        if name in ("five_finite","six_finite","seven_finite","eight_finite"):
            args = ["--jobs",str(jobs)]
        out = command(py+[ROOT/"checks"/(name+".py"), *args])
    return out.rstrip(), monotonic()-start


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("groups", nargs="*", metavar="GROUP", help="choose from "+", ".join(GROUPS))
    parser.add_argument("--jobs", type=int, default=min(3,os.cpu_count() or 1),
                        help="number of parallel tests, default up to 3")
    parser.add_argument("--verbose", action="store_true", help="show all verifier output")
    args = parser.parse_args()
    groups = args.groups or list(GROUPS)
    if set(groups)-set(GROUPS):
        parser.error("Unknown group. Use "+", ".join(GROUPS))
    if args.jobs<1:
        parser.error("--jobs must be positive")
    tasks = list(dict.fromkeys(k for group in groups for k in GROUPS[group]))
    tasks.sort(key=lambda k:LONG.index(k) if k in LONG else len(LONG))
    print("Running", len(tasks), "checks in",", ".join(groups),flush=True)
    start = monotonic()
    failures = []
    jobs = min(4, args.jobs) if len(groups)==1 else min(2, args.jobs)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        pending = {pool.submit(test, name, jobs):name for name in tasks}
        for future in as_completed(pending):
            name = pending[future]
            try:
                out, elapsed = future.result()
                print(f"PASS  {name:<20s} {elapsed:7.1f}s",flush=True)
                if args.verbose:
                    print(out,flush=True)
            except Exception as exc:
                failures.append(name)
                print("FAIL ",name,exc,flush=True)
    if failures:
        sys.exit("Failed checks: "+", ".join(failures))
    print(f"All {len(tasks)} checks passed in {monotonic()-start:.1f}s.")
    print("The finite checks do not prove the geometric reductions on their own.")


if __name__=="__main__":
    main()
