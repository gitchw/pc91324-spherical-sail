"""Negative controls. Run even with -I -O. No third-party imports."""
import runpy
from pathlib import Path

here = Path(__file__).resolve().parent
four = runpy.run_path(str(here/"four.py"))["check"].__globals__
lower = runpy.run_path(str(here/"lower.py"))["check"].__globals__


def rejects(label, operation, fragment):
    try:
        operation()
    except ValueError as exc:
        if fragment in str(exc):
            print("Rejected:", label)
            return
        raise
    raise RuntimeError("missed negative control: "+label)


def mutate(key, value, label, fragment):
    orig = four[key]
    try:
        four[key] = value
        rejects(label, four["check"], fragment)
    finally:
        four[key] = orig


mutate("H", four["H"]-10, "undersized branch bound", "unsafe H or K")
mutate("K", four["N"]//4, "overstrong k cutoff", "upper bound failed")
mutate("depths", four["depths"][:4]+four["depths"][5:], "missing depth interval", "depth gap")
mutate("depths", four["depths"][:-1], "missing infinite depth tail", "missing depth tail")
mutate("cells", four["cells"][1:], "missing projection interval", "projection gap")
bad = lower["load"](5)
bad["orbits"][0][0] += 1
rejects("excess beam power", lambda: lower["check"](bad,5), "wrong mass")
bad = lower["load"](5)
bad["k"] += 1000000
rejects("inflated barrier", lambda: lower["check"](bad,5), "not certified")
bad = lower["load"](5)
bad["cosine"][0] = 0
rejects("broken polygon", lambda: lower["check"](bad,5), "nonpositive radial factor")
