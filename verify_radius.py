"""Certify the collinear radius by a rational residual and check the interval boxes."""
import json
from decimal import Decimal, localcontext
from fractions import Fraction
from itertools import combinations
from pathlib import Path


def solve_positive_definite(matrix, rhs):
    """Gaussian elimination. Positive definiteness gives nonzero pivots."""
    size = len(rhs)
    for col in range(size):
        for row in range(col + 1, size):
            factor = matrix[row][col] / matrix[col][col]
            for j in range(col + 1, size):
                matrix[row][j] -= factor * matrix[col][j]
            rhs[row] -= factor * rhs[col]
    for row in reversed(range(size)):
        tail = sum(matrix[row][j] * rhs[j] for j in range(row + 1, size))
        rhs[row] = (rhs[row] - tail) / matrix[row][row]
    return rhs


def residual(positions):
    forces = list(positions)
    for i, j in combinations(range(len(positions)), 2):
        gap = positions[i] - positions[j]
        force = gap / abs(gap) ** 3
        forces[i] -= force
        forces[j] += force
    return forces


def enclose_collinear_equilibrium():
    # The decimal iteration need only produce a candidate. The proof below uses
    # exact rational arithmetic on its rounded coordinates.
    count = 8
    with localcontext() as context:
        context.prec = 64
        positions = [Decimal(7 - 2 * i) * Decimal("0.35") for i in range(count)]
        for _ in range(12):
            hessian = [[Decimal(i == j) for j in range(count)] for i in range(count)]
            for i, j in combinations(range(count), 2):
                weight = 2 / abs(positions[i] - positions[j]) ** 3
                hessian[i][i] += weight
                hessian[j][j] += weight
                hessian[i][j] -= weight
                hessian[j][i] -= weight
            step = solve_positive_definite(hessian, residual(positions))
            positions = [x - delta for x, delta in zip(positions, step)]
        trial = [Fraction(x.quantize(Decimal("1e-25"))) for x in positions]

    assert all(left > right for left, right in zip(trial, trial[1:]))
    # Hessian >= I on the ordered chamber, so the distance to its critical
    # point is at most the residual's Euclidean norm, hence at most its 1-norm.
    error = sum(map(abs, residual(trial)))
    assert error < Fraction(1, 10**21)
    assert Fraction("2.47582027675262") < trial[0] - error
    assert trial[0] + error < Fraction("2.47582027675264")
    return trial, error


def check_boxes(trial, error):
    filepath = Path(__file__).resolve().parent / "submission" / "ccs.json"
    data = json.loads(filepath.read_text())
    count = len(trial)
    assert data["n"] == count and len(data["ccs"]) == 20
    tested = 0
    collinear = 0
    for raw in data["ccs"]:
        assert len(raw) == count
        # Fraction(float) recovers the exact binary64 endpoint read by the checker.
        box = [[(Fraction(lo), Fraction(hi)) for lo, hi in point] for point in raw]
        if all(y_lo <= 0 <= y_hi for _, (y_lo, y_hi) in box):
            ordered = sorted((point[0] for point in box), reverse=True)
            for (lo, hi), x in zip(ordered, trial):
                assert lo <= x - error and x + error <= hi
            collinear += 1
            continue

        for k in range(1, count):
            prefix_lower = sum(trial[:k]) - k * error
            assert prefix_lower > 0
            for subset in combinations(box, k):
                squared_norm_upper = 0
                for axis in range(2):
                    lo = sum(point[axis][0] for point in subset)
                    hi = sum(point[axis][1] for point in subset)
                    squared_norm_upper += max(abs(lo), abs(hi)) ** 2
                assert squared_norm_upper < prefix_lower**2
                tested += 1

    assert collinear == 1 and tested == 19 * (2**count - 2)
    return tested


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run Python with assertions enabled.")
    coordinates, error_bound = enclose_collinear_equilibrium()
    subset_count = check_boxes(coordinates, error_bound)
    print("2.47582027675262 < sharp normalized radius < 2.47582027675264")
    print("Collinear residual 1-norm is below 1e-21 (exact rational check).")
    print(f"Verified strict subset-sum bounds on {subset_count} subsets from 19 noncollinear boxes.")
