"""Formula parsing, reduced formulas and the anion-family heuristic (protocol §2)."""
import collections
import re
from fractions import Fraction
from math import gcd

from .constants import ANION_CLASS, CATION_GROUPS, GROUP, PAULING


def parse_formula(s: str) -> dict:
    s = s.replace(" ", "")

    def parse(i):
        d = collections.Counter()
        while i < len(s):
            c = s[i]
            if c == "(":
                sub, i = parse(i + 1)
                m = re.match(r"[0-9.]+", s[i:])
                k = Fraction(m.group()) if m else 1
                i += len(m.group()) if m else 0
                for e, v in sub.items():
                    d[e] += v * k
            elif c == ")":
                return d, i + 1
            else:
                m = re.match(r"([A-Z][a-z]?)([0-9.]*)", s[i:])
                if not m:
                    raise ValueError(s)
                d[m.group(1)] += Fraction(m.group(2)) if m.group(2) else 1
                i += len(m.group())
        return d, i

    d, _ = parse(0)
    return dict(d)


def reduced_formula_from_counts(counts: dict) -> str:
    fr = {e: Fraction(v).limit_denominator(1000) for e, v in counts.items() if v != 0}
    den = 1
    for f in fr.values():
        den = den * f.denominator // gcd(den, f.denominator)
    ints = {e: int(f * den) for e, f in fr.items()}
    g = 0
    for x in ints.values():
        g = gcd(g, x)
    return "".join(f"{e}{'' if ints[e] // g == 1 else ints[e] // g}" for e in sorted(ints))


def reduced_formula_from_elements(elements) -> str:
    return reduced_formula_from_counts(collections.Counter(elements))


def anion_family(elements) -> str:
    """oxide / fluoride / other_halide / chalcogenide / pnictide / mixed_anion / other (protocol §2, literal)."""
    els = set(elements)
    cations = [e for e in els if GROUP.get(e) in CATION_GROUPS]
    classes = set()
    for a in els:
        if a not in ANION_CLASS:
            continue
        if any(PAULING[c] < PAULING[a] for c in cations if c != a):
            classes.add(ANION_CLASS[a])
    if not classes:
        return "other"
    if len(classes) >= 2:
        return "mixed_anion"
    return classes.pop()
