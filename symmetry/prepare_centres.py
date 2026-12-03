"""Find starting guesses in our own earlier eight-body boxes. This is not a certificate."""
import cmath
import itertools
import json
from pathlib import Path


def reductions(points):
    # A reflection in a line at angle t maps z to exp(2it) conjugate(z).
    anchor = points[0]
    for target in points:
        if abs(abs(anchor) - abs(target)) > 1e-6:
            continue
        axis = cmath.phase(anchor * target) / 2
        oriented = [z * cmath.exp(-1j * axis) for z in points]
        if any(min(abs(z.conjugate() - w) for w in oriented) > 1e-6 for z in oriented):
            continue
        if any(min(abs(-z - w) for w in oriented) > 1e-6 for z in oriented):
            continue
        orbit_points = {(round(abs(z.real), 10), round(abs(z.imag), 10)) for z in oriented}
        x = sorted(a for a, b in orbit_points if not b and a)
        y = sorted(b for a, b in orbit_points if not a and b)
        rectangles = [(a, b) for a, b in orbit_points if a and b]
        kind = "X" * len(x) + "Y" * len(y) + "R" * len(rectangles)
        if kind not in {"XXXY", "XXYY", "XXR", "XYR", "RR"}:
            continue
        for ordering in itertools.permutations(rectangles):
            yield kind, tuple(x + y + [v for corner in ordering for v in corner])


def main():
    base = Path(__file__).resolve().parent
    boxes = json.loads((base.parent / "submission" / "ccs.json").read_text())["ccs"]
    hits = {}
    for number, box in enumerate(boxes, 1):
        points = [complex((a + b) / 2, (c + d) / 2) for (a, b), (c, d) in box]
        for kind, v in reductions(points):
            existing = next((w for k, w in hits if k == kind and max(abs(a-b) for a,b in zip(v,w)) < 1e-7), None)
            if existing is None:
                hits[kind, v] = number
            else:
                assert hits[kind, existing] == number
    for (kind, values), number in sorted(hits.items()):
        print(kind, number, *(f"{v:.10f}" for v in values))


if __name__ == "__main__":
    main()
