#!/usr/bin/env python3
"""Exact check that no four points of a set in {0,...,n-1}^3 are coplanar.

usage: python3 verify.py n file      (one point "x y z" per line)

Two independent tests, integers only, standard library only:
 A. every 4-subset has a nonzero 4x4 determinant;
 B. the planes through all 3-subsets are well defined and pairwise distinct
    (a plane holding four of the points would appear at least four times).
It shares no code with search.cpp.
"""
import sys
from itertools import combinations
from math import gcd, comb


def det4(p, q, r, s):
    """Determinant of the rows (x, y, z, 1), by expansion along the last column."""
    def det3(a, b, c):
        return (a[0] * (b[1] * c[2] - b[2] * c[1])
                - a[1] * (b[0] * c[2] - b[2] * c[0])
                + a[2] * (b[0] * c[1] - b[1] * c[0]))
    return -det3(q, r, s) + det3(p, r, s) - det3(p, q, s) + det3(p, q, r)


def plane(p, q, r):
    """Primitive (a, b, c, d) with ax+by+cz=d and a fixed sign, or None if collinear."""
    u = [q[i] - p[i] for i in range(3)]
    v = [r[i] - p[i] for i in range(3)]
    n = (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0])
    g = gcd(gcd(n[0], n[1]), n[2])
    if g == 0:
        return None
    if next(c for c in n if c) < 0:
        g = -g
    n = tuple(c // g for c in n)
    return n + (sum(n[i] * p[i] for i in range(3)),)


def main():
    n = int(sys.argv[1])
    with open(sys.argv[2]) as f:
        pts = [tuple(map(int, line.split())) for line in f if line.strip()]
    if any(len(p) != 3 or not all(0 <= c < n for c in p) for p in pts):
        sys.exit("INVALID: point outside the grid")
    if len(set(pts)) != len(pts):
        sys.exit("INVALID: repeated point")
    bad = sum(det4(*q) == 0 for q in combinations(pts, 4))
    planes = [plane(*t) for t in combinations(pts, 3)]
    distinct = None not in planes and len(set(planes)) == len(planes)
    ok = bad == 0 and distinct
    print(f"n={n} points={len(pts)} 4-subsets={comb(len(pts), 4)} coplanar={bad} "
          f"planes={len(planes)} all distinct={distinct} -> {'VALID' if ok else 'INVALID'}")
    sys.exit(0 if ok else 1)


main()
