"""Cyclic event gaps of orbit P from the archived PC-14356 phase windows.
Run: python gaps.py imported
Only the first two columns of the eight phase records enter this calculation.
"""
from fractions import Fraction as Q
from pathlib import Path
import sys


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def phase_bounds(certificate):
    rows = certificate.read_text(encoding="ascii").splitlines()
    start = next(i+1 for i, line in enumerate(rows)
                 if line.startswith("phase intervals,"))
    require(rows[start+8].split() == ["winding", "4"], "expected eight events")
    pad = Q(1, 10**15)
    bounds = []
    for line in rows[start:start+8]:
        lo, hi = map(Q, line.split()[:2])
        require(0 < lo-pad <= lo <= hi <= hi+pad < 1, "bad phase window")
        bounds.append((lo-pad, hi+pad))
    require(all(a[1] < b[0] for a, b in zip(bounds, bounds[1:])),
            "events not strictly ordered")
    return bounds


def difference(i, j, windows):
    # g_i - g_j is affine in the phases, with a wrap term for the last gap.
    # Combine coefficients before evaluating to keep any shared phase exact.
    n = len(windows)
    coeff = [0]*n
    coeff[(i+1) % n] += 1
    coeff[i] -= 1
    coeff[(j+1) % n] -= 1
    coeff[j] += 1
    left = right = Q((i == n-1) - (j == n-1))
    for k, (a, b) in zip(coeff, windows):
        left += min(k*a, k*b)
        right += max(k*a, k*b)
    return max(Q(0), left, -right)


def main(root):
    windows = phase_bounds(root / "spectrum" / "certificate_115.txt")
    n = len(windows)
    for name, sign, first, threshold in (("shift", 1, 1, Q("0.03188")),
                                         ("reflection", -1, 0, Q("0.0259"))):
        values = []
        for k in range(first, n):
            lower = max(difference(i, (k + sign*i) % n, windows) for i in range(n))
            values.append((lower, k))
        bound, at = min(values)
        require(bound > threshold, name + " separation is insufficient")
        # No binary floating point in either the comparison or the display.
        places = 17
        floor = bound * 10**places // 1
        print(f"{name}: {len(values)} maps, smallest lower bound at k={at}, "
              f"at least 0.{floor:0{places}d}")
    print("P: shift separation > 0.03188, reflection separation > 0.0259")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
