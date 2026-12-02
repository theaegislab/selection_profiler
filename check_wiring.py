#!/usr/bin/env python
"""Static wiring check: does every name a stage expects from an earlier stage exist?

The stages pass in-memory objects to each other through save_state/load_state. This script
parses the source (it runs nothing and needs no data) and verifies, for every consumer:

  * each name used but not defined in the consumer is promised by a stage it loads, and
  * the producing stage actually assigns that name somewhere in its body.

Names flagged as 'unresolved' would be NameError at runtime. Lambda and comprehension
arguments are filtered out as known false positives.

Run:  python check_wiring.py
"""
import ast
import builtins
import os
import re
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(ROOT, "src")
sys.path.insert(0, ROOT)
CONSUMERS = {"04_dnds_point_indel.py": ["03"],
             "11_figures.py": ["03", "04", "06", "07", "09", "10"],
             "08_inframe_indels.py": [], "12_report_tables.py": []}
KNOWN_FALSE_POSITIVES = {"__file__", "x", "c", "i", "p", "s"}   # lambda / loop variables


def _tree(f):
    return ast.parse(open(os.path.join(SRC, f)).read())


def assigned(f):
    out = set()
    for n in ast.walk(_tree(f)):
        if isinstance(n, ast.Name) and isinstance(n.ctx, (ast.Store, ast.Del)):
            out.add(n.id)
        elif isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            out.add(n.name)
            args = getattr(n, "args", None)
            if args:
                for a in list(args.args) + list(args.kwonlyargs) + list(args.posonlyargs):
                    out.add(a.arg)
        elif isinstance(n, (ast.Import, ast.ImportFrom)):
            for a in n.names:
                out.add((a.asname or a.name).split(".")[0])
        elif isinstance(n, ast.Lambda):
            for a in list(n.args.args) + list(n.args.kwonlyargs):
                out.add(a.arg)
        elif isinstance(n, ast.ExceptHandler) and n.name:
            out.add(n.name)
    return out


def used(f):
    return {n.id for n in ast.walk(_tree(f))
            if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Load)}


def promises(f):
    s = open(os.path.join(SRC, f)).read()
    m = re.search(r'save_state\("(\d+)", pick\(\[([^\]]*)\]', s)
    if m:
        return m.group(1), set(re.findall(r'"([^"]+)"', m.group(2)))
    m = re.search(r'save_state\("(\d+)", \{([^}]*)\}', s)
    if m:
        return m.group(1), set(re.findall(r'"([^"]+)":', m.group(2)))
    return None, set()


def main():
    import config  # noqa: F401  (only to confirm the project imports)
    stages = sorted(f for f in os.listdir(SRC) if re.match(r"\d\d_.*\.py$", f))
    prod = {}
    for f in stages:
        st, names = promises(f)
        if st:
            prod[st] = (f, names, assigned(f))

    bad = 0
    for f in stages:
        st, names = promises(f)
        if st:
            missing = names - prod[st][2]
            if missing:
                print(f"FAIL {f} promises {sorted(missing)} it never assigns")
                bad += 1

    cfg = set(dir(__import__("config")))
    for f, loads in CONSUMERS.items():
        need = used(f) - assigned(f) - set(dir(builtins)) - cfg - KNOWN_FALSE_POSITIVES
        avail = set()
        for st in loads:
            if st not in prod:
                print(f"FAIL {f} loads state_{st}, which no stage writes")
                bad += 1
                continue
            avail |= prod[st][1] & prod[st][2]
        unresolved = need - avail
        if unresolved:
            print(f"FAIL {f} unresolved at runtime: {sorted(unresolved)}")
            bad += 1
        else:
            print(f"ok   {f}: {len(need)} inherited name(s) all provided")
    print("\nwiring check:", "PASS" if bad == 0 else f"{bad} problem(s)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
