"""Match every reduced root to a full certified box, using rational intervals."""
from dataclasses import dataclass
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import argparse
import json
import sys


@dataclass(frozen=True)
class Interval:
    lo: F
    hi: F

    @classmethod
    def point(cls, x):
        return cls(F(x), F(x))

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        products = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return Interval(min(products), max(products))

    def reciprocal(self):
        assert self.lo > 0
        return Interval(1 / self.hi, 1 / self.lo)

    def square(self):
        a, b = self.lo**2, self.hi**2
        return Interval(0 if self.lo <= 0 <= self.hi else min(a,b), max(a,b))

    def sqrt(self):
        assert self.lo >= 0
        scale = 1 << 90
        def lower_ticks(x):
            return isqrt((x.numerator * scale**2) // x.denominator)
        return Interval(F(lower_ticks(self.lo), scale), F(lower_ticks(self.hi) + 1, scale))

    def contains(self, interval):
        return self.lo <= interval.lo and interval.hi <= self.hi


zero = Interval.point(0)
one = Interval.point(1)


def points_for(kind, coordinates):
    points = []
    indices = iter(coordinates)
    for orbit in kind:
        a = next(indices)
        if orbit == "X":
            points.extend([(a, zero), (-a, zero)])
        elif orbit == "Y":
            points.extend([(zero, a), (zero, -a)])
        else:
            b = next(indices)
            points.extend((x, y) for x in (a, -a) for y in (b, -b))
    assert len(points) == 8 and next(indices, None) is None
    return points


def align(points, anchor):
    a, b = points[anchor]
    norm = (a.square() + b.square()).sqrt()
    if norm.lo <= 0:
        return []
    scale = norm.reciprocal()
    aligned = []
    for i, (x, y) in enumerate(points):
        if i == anchor:
            aligned.append((norm, zero))
        else:
            aligned.append(((a*x + b*y)*scale, (a*y - b*x)*scale))
    return aligned


def fits(points, target):
    # Each transformed point must fit a different labelled box of the official input.
    used = set()
    for x, y in points:
        matches = [i for i, (a, b) in enumerate(target) if a.contains(x) and b.contains(y)]
        if len(matches) != 1 or matches[0] in used:
            return False
        used.add(matches[0])
    return len(used) == 8


def match(points, target):
    for anchor in range(8):
        oriented = align(points, anchor)
        if oriented and (fits(oriented, target) or fits([(x,-y) for x,y in oriented],target)):
            return True
    return False


def bisect_root(function, lo, hi):
    assert function(lo) < 0 < function(hi)
    for _ in range(90):
        mid = (lo + hi) / 2
        if function(mid) > 0:
            hi = mid
        else:
            lo = mid
    return Interval(lo,hi)


def heptagon():
    # cos(2 pi / 7) is the unique root in (1/2,1) of this increasing cubic.
    cosine = bisect_root(lambda t: 8*t**3 + 4*t**2 - 4*t - 1, F(1,2), F(1))
    sine = (one - cosine.square()).sqrt()
    unit = [(one, zero)]
    for _ in range(6):
        a,b = unit[-1]
        unit.append((a*cosine-b*sine, a*sine+b*cosine))
    total = one
    for a,_ in unit[1:]:
        chord = (Interval.point(2)*(one-a)).sqrt()
        total = total + Interval.point(F(1,2))*chord.reciprocal()
    lo = bisect_root(lambda r: r**3-total.lo, F(1), F(3)).lo
    hi = bisect_root(lambda r: r**3-total.hi, F(1), F(3)).hi
    radius = Interval(lo,hi)
    return [(radius*x,radius*y) for x,y in unit] + [(zero,zero)]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("cover_output", type=Path)
    parser.add_argument("boxes", type=Path)
    args = parser.parse_args()
    raw = json.loads(args.boxes.read_text())
    assert raw["n"] == 8 and len(raw["ccs"]) == 20
    targets = [[[(Interval(F(lo),F(hi))) for lo,hi in point] for point in box] for box in raw["ccs"]]
    kinds = {"XXXY", "XXYY", "XXR", "XYR", "RR"}
    counts = {}
    witnesses = {}
    families = {}
    for line in args.cover_output.read_text().splitlines():
        tokens = line.split()
        if not tokens:
            continue
        if tokens[0] == "covered":
            kind = tokens[1]
            assert kind in kinds and kind not in counts and tokens[2] == "roots"
            counts[kind] = int(tokens[3])
            continue
        assert tokens[0] == "root" and len(tokens) == 11
        kind, number = tokens[1], int(tokens[2])
        endpoints = [F(float.fromhex(x)) for x in tokens[3:]]
        ranges = [Interval(a,b) for a,b in zip(endpoints[::2],endpoints[1::2])]
        assert all(a.lo > 0 and a.hi >= a.lo for a in ranges)
        assert match(points_for(kind, ranges), targets[number-1]), (kind,number)
        witnesses[kind] = witnesses.get(kind,0) + 1
        families.setdefault(kind,set()).add(number)
    assert set(counts) == kinds and counts == witnesses
    for kind in sorted(kinds):
        print(f"{kind}: {counts[kind]} reduced roots, official input boxes {sorted(families[kind])}")
    # Check the collinear class against the previous exact residual certificate.
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
    from verify_radius import enclose_collinear_equilibrium
    coordinates, error = enclose_collinear_equilibrium()
    line = [(Interval(x-error,x+error),zero) for x in coordinates]
    assert fits(line,targets[0])
    assert match(heptagon(),targets[13])
    classes = set.union(*families.values()) | {1,14}
    print("Collinear class -> box 1; regular heptagon with centre -> box 14.")
    print(f"Full-dimensional certified boxes representing the {len(classes)} classes: {sorted(classes)}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python with assertions enabled.")
    main()
