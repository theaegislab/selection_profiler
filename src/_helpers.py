"""Small statistics helpers shared by several stages, and the stage-state handoff.

`save_state` / `load_state` exist only because the analysis was originally run in one
long-lived interactive kernel: later stages used objects that earlier stages had built
in memory and never wrote to disk. Packaging them as separate scripts means those
objects have to be passed explicitly, which is what these two functions do.
"""
import pickle
import numpy as np
from scipy.stats import chi2, beta


def pois_ci(o):
    """Exact Poisson 95% interval for an observed count."""
    return (0 if o == 0 else 0.5 * chi2.ppf(0.025, 2 * o), 0.5 * chi2.ppf(0.975, 2 * o + 2))


def exc(w):
    """Fraction of observed mutations attributable to selection, from a ratio w."""
    return np.nan if (w is None or not np.isfinite(w)) else max(0.0, 1 - 1 / w)


def binom_ci(k, n, a=0.05):
    """Clopper-Pearson interval, used for the conditional dN/dS ratio-of-ratios."""
    lo = 0.0 if k == 0 else beta.ppf(a / 2, k, n - k + 1)
    hi = 1.0 if k == n else beta.ppf(1 - a / 2, k + 1, n - k)
    return lo, hi


def save_state(stage, obj_dict, workdir="."):
    import os
    p = os.path.join(workdir, f"state_{stage}.pkl")
    with open(p, "wb") as fh:
        pickle.dump(obj_dict, fh)
    print(f"[state] wrote {p}: {sorted(obj_dict)}")


def load_state(stage, names=None, workdir="."):
    import os
    p = os.path.join(workdir, f"state_{stage}.pkl")
    if not os.path.exists(p):
        raise SystemExit(f"missing {p} - run the earlier stage script first")
    with open(p, "rb") as fh:
        d = pickle.load(fh)
    if names:
        miss = [n for n in names if n not in d]
        if miss:
            raise SystemExit(f"{p} lacks {miss}")
        d = {n: d[n] for n in names}
    print(f"[state] loaded {p}: {sorted(d)}")
    return d


def pick(names, g):
    """Subset of globals() that actually exists - used when handing state on."""
    return {n: g[n] for n in names if n in g}


def res_path(fn):
    """Resolve an input file: prefer something this run produced, else the shipped copy.

    Search order: results/ -> work/handoff/ -> work/ -> data/ (shipped).
    """
    from config import RESULTS, WORK, DATA
    for d in (RESULTS, WORK / "handoff", WORK, DATA):
        p = d / fn
        if p.exists():
            return str(p)
    raise SystemExit(f"{fn} not found in results/, work/ or data/ - run the earlier stage")


def require_complete(resolved, requested, what="records", min_coverage=0.98, missing_path=None):
    """Refuse to continue when a fan-out fetch came back incomplete.

    Added during packaging after a silent-partial bug: the panel-gene span lookup lost three
    batches to failed HTTP requests, nothing checked, and the SV null was built from 355 of 505
    genes - biasing every MSK estimate by about 20%. Any step whose denominator is "the sum over
    everything we fetched" should call this first.

    Returns (missing, coverage); raises SystemExit below min_coverage.
    """
    import json as _json
    req, got = set(requested), set(resolved)
    missing = sorted(req - got)
    cov = len(req & got) / len(req) if req else 1.0
    if missing_path:
        with open(missing_path, "w") as fh:
            _json.dump(missing, fh)
    print(f"{what}: {len(req & got)} of {len(req)} ({cov:.1%}); {len(missing)} missing")
    if cov < min_coverage:
        raise SystemExit(
            f"{what}: only {cov:.1%} complete ({len(missing)} missing). Refusing to continue - a "
            f"partial set silently biases any quantity normalised by the total. "
            + (f"Missing listed in {missing_path}. " if missing_path else "")
            + "Cached parts are reused, so rerunning is cheap.")
    return missing, cov
