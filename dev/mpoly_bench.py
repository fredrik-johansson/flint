#!/usr/bin/env python3
"""
Compare the speed of two FLINT builds on multivariate polynomial workloads.

Each build is a configured and built FLINT tree (libflint.so in the top
directory, programs under build/). Every benchmark runs alternately
against the two builds, and the best time of all rounds is kept.

    python3 dev/mpoly_bench.py --base ../flint_main --new . --rounds 6

Sets of benchmarks (--set):

    micro   src/mpoly/profile/p-ops.c, compiled against each tree: the
            public functions of the typed modules on fixed inputs
    quick   profile programs and examples taking a few seconds each:
            GCD, multiplication, division, factoring, Calcium (ca and tca),
            Groebner bases
    full    quick plus the long profile programs and gr_tower_profile.py

Build what is needed first in each tree:

    make -j examples
    make -j profile MOD="fmpz_mpoly nmod_mpoly fmpz_mod_mpoly fq_nmod_mpoly
        fmpz_mpoly_factor nmod_mpoly_factor fq_nmod_mpoly_factor mpoly"

A difference counts only if two independent runs of this script (two
series) both show it: on a noisy machine one series misleads at the
few-percent level.
"""

import argparse
import json
import os
import subprocess
import sys
import time

# Programs that are compiled from the sources of the --new tree against each
# tree, since the baseline may not have them: (name, source, arguments).
COMPILED = [
    ("fmpz_mpoly_q/p-arith q", "src/fmpz_mpoly_q/profile/p-arith.c", ["q"]),
    ("fmpz_mpoly_q/p-arith mod", "src/fmpz_mpoly_q/profile/p-arith.c", ["mod"]),
]

QUICK = [
    ("fmpz_mpoly/p-gcd", ["build/fmpz_mpoly/profile/p-gcd"]),
    ("fmpz_mpoly/p-mul", ["build/fmpz_mpoly/profile/p-mul"]),
    ("fmpz_mpoly/p-divides", ["build/fmpz_mpoly/profile/p-divides"]),
    ("fmpz_mpoly/p-gcd_univar", ["build/fmpz_mpoly/profile/p-gcd_univar"]),
    ("nmod_mpoly/p-mul", ["build/nmod_mpoly/profile/p-mul"]),
    ("nmod_mpoly/p-divides", ["build/nmod_mpoly/profile/p-divides"]),
    ("fmpz_mpoly_factor/p-factor", ["build/fmpz_mpoly_factor/profile/p-factor"]),
    ("nmod_mpoly_factor/p-factor", ["build/nmod_mpoly_factor/profile/p-factor"]),
    ("fq_nmod_mpoly_factor/p-factor", ["build/fq_nmod_mpoly_factor/profile/p-factor"]),
    ("mpoly/p-test_irreducible", ["build/mpoly/profile/p-test_irreducible"]),
    ("huge_expr -ca", ["build/examples/huge_expr", "-ca"]),
    ("huge_expr -tca", ["build/examples/huge_expr", "-tca"]),
    ("hilbert_matrix_ca 8", ["build/examples/hilbert_matrix_ca", "8"]),
    ("hilbert_matrix_ca -tca 20", ["build/examples/hilbert_matrix_ca", "-tca", "20"]),
    ("swinnerton_dyer_poly 10", ["build/examples/swinnerton_dyer_poly", "10"]),
    ("machin", ["build/examples/machin"]),
    ("machin -tca", ["build/examples/machin", "-tca"]),
    ("elementary", ["build/examples/elementary"]),
    ("groebner reimer4/drl", ["build/examples/groebner", "reimer4/drl"]),
    ("groebner reimer4/drl -prime", ["build/examples/groebner", "reimer4/drl", "-prime", "10007"]),
]

FULL = QUICK + [
    ("fmpz_mpoly/p-sqrt", ["build/fmpz_mpoly/profile/p-sqrt"]),
    ("fmpz_mpoly/p-univar", ["build/fmpz_mpoly/profile/p-univar"]),
    ("fmpz_mpoly/p-resultant_bivariate", ["build/fmpz_mpoly/profile/p-resultant_bivariate"]),
    ("fmpz_mpoly/p-resultant_multivariate", ["build/fmpz_mpoly/profile/p-resultant_multivariate"]),
    ("nmod_mpoly/p-gcd", ["build/nmod_mpoly/profile/p-gcd"]),
    ("nmod_mpoly/p-sqrt", ["build/nmod_mpoly/profile/p-sqrt"]),
    ("fmpz_mod_mpoly/p-gcd", ["build/fmpz_mod_mpoly/profile/p-gcd"]),
    ("fq_nmod_mpoly/p-gcd", ["build/fq_nmod_mpoly/profile/p-gcd"]),
    ("groebner (all)", ["build/examples/groebner"]),
    ("groebner katsura4/lex -prime", ["build/examples/groebner", "katsura4/lex", "-prime", "10007"]),
    ("swinnerton_dyer_poly 11", ["build/examples/swinnerton_dyer_poly", "11"]),
]


def env_for(tree):
    env = dict(os.environ)
    env["LD_LIBRARY_PATH"] = tree
    env["OMP_NUM_THREADS"] = "1"
    return env


def run_timed(cmd, tree, timeout):
    t = time.perf_counter()
    r = subprocess.run(cmd, cwd=tree, env=env_for(tree), stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=timeout)
    t = time.perf_counter() - t
    if r.returncode != 0:
        raise RuntimeError("%s failed in %s:\n%s" % (" ".join(cmd), tree, r.stdout.decode()[-2000:]))
    return t, r.stdout.decode()


def build_micro(tree, src, out):
    exe = os.path.join(out, "%s-%s" % (os.path.splitext(os.path.basename(src))[0],
                                       os.path.basename(os.path.abspath(tree))))
    cmd = ["gcc", "-O2", "-I" + os.path.join(tree, "src"), "-I" + os.path.dirname(src), src,
           "-o", exe, "-L" + tree, "-lflint", "-lgmp", "-lmpfr", "-lm"]
    subprocess.run(cmd, check=True)
    return exe


def parse_micro(text):
    res = {}
    for line in text.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        ring, op, shape, t = line.split("\t")
        res["%s %s %s" % (ring, op, shape)] = float(t)
    return res


def checks(text):
    return [l for l in text.splitlines() if l.startswith("#")]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--base", required=True, help="baseline FLINT tree")
    ap.add_argument("--new", required=True, help="FLINT tree to compare")
    ap.add_argument("--set", default="quick", choices=["micro", "quick", "full"])
    ap.add_argument("--rounds", type=int, default=6)
    ap.add_argument("--only", default=None, help="run the benchmarks whose name contains this")
    ap.add_argument("--timeout", type=float, default=1800)
    ap.add_argument("--out", default="/tmp/mpoly_bench", help="directory for binaries and results")
    ap.add_argument("--json", default=None, help="write the best times to this file")
    args = ap.parse_args()

    trees = {"base": os.path.abspath(args.base), "new": os.path.abspath(args.new)}
    os.makedirs(args.out, exist_ok=True)
    best = {"base": {}, "new": {}}

    if args.set == "micro":
        src = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src", "mpoly", "profile", "p-ops.c")
        exes = {k: build_micro(trees[k], src, args.out) for k in trees}
        first_checks = {}
        for r in range(args.rounds):
            order = ["base", "new"] if r % 2 == 0 else ["new", "base"]
            for k in order:
                t, text = run_timed([exes[k]] + ([args.only] if args.only else []), trees[k], args.timeout)
                # the inputs, and the lengths of some results, must agree
                c = checks(text)
                first_checks.setdefault(k, c)
                for key, v in parse_micro(text).items():
                    best[k][key] = min(v, best[k].get(key, v))
                print("round %d %-4s %.1f s" % (r + 1, k, t), file=sys.stderr, flush=True)
        if first_checks["base"] != first_checks["new"]:
            print("WARNING: the two builds saw different inputs or results", file=sys.stderr)
        bar = 1.10
    else:
        newsrc = trees["new"]
        benches = []
        for name, src, cargs in COMPILED:
            exes = {k: build_micro(trees[k], os.path.join(newsrc, src), args.out) for k in trees}
            benches.append((name, {k: [exes[k]] + cargs for k in trees}))
        for name, cmd in (QUICK if args.set == "quick" else FULL):
            benches.append((name, {k: cmd for k in trees}))
        if args.only:
            benches = [b for b in benches if args.only in b[0]]
        for r in range(args.rounds):
            order = ["base", "new"] if r % 2 == 0 else ["new", "base"]
            for name, cmd in benches:
                for k in order:
                    t, _ = run_timed(cmd[k], trees[k], args.timeout)
                    best[k][name] = min(t, best[k].get(name, t))
            print("round %d done" % (r + 1), file=sys.stderr, flush=True)
        bar = 1.03

    keys = [k for k in best["base"] if k in best["new"]]
    width = max(len(k) for k in keys)
    print("%-*s %12s %12s %7s" % (width, "benchmark", "base (s)", "new (s)", "ratio"))
    slower = 0
    for k in keys:
        b, n = best["base"][k], best["new"][k]
        ratio = n / b if b > 0 else float("nan")
        flag = "  SLOWER" if ratio > bar else ("  faster" if ratio < 1 / bar else "")
        slower += ratio > bar
        print("%-*s %12.6g %12.6g %7.3f%s" % (width, k, b, n, ratio, flag))
    print("%d of %d over the bar of %.2f" % (slower, len(keys), bar))

    if args.json:
        with open(args.json, "w") as f:
            json.dump({"set": args.set, "rounds": args.rounds, "trees": trees, "best": best}, f, indent=1)


if __name__ == "__main__":
    main()
