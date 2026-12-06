#!/usr/bin/env python3
"""Exact checker for a two-colour Ramsey lower-bound witness.

Input: a plain text adjacency matrix (first line N, then N lines of N characters 0/1;
'1' = red edge, '0' = blue edge, diagonal 0).  Usage:
    verify_ramsey.py MATRIX k l [workers]
Checks: matrix symmetric, zero diagonal; the red graph has no clique of size k; the blue graph
(complement) has no clique of size l.  No symmetry of the graph is assumed: every vertex is tried
as the smallest vertex of a forbidden clique.  If both checks pass it prints R(k,l) >= N+1.
Pure integer bit-set arithmetic; independent of the search code.
"""
import sys
from multiprocessing import Pool


def read_matrix(path):
    with open(path) as fh:
        tok = fh.read().split()
    n = int(tok[0])
    rows = tok[1:1 + n]
    assert len(rows) == n, "row count"
    for r in rows:
        assert len(r) == n and set(r) <= {"0", "1"}, "row format"
    for i in range(n):
        assert rows[i][i] == "0", "diagonal"
        for j in range(n):
            assert rows[i][j] == rows[j][i], "symmetry"
    red = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if rows[i][j] == "1":
                m |= 1 << j
        red[i] = m
    full = (1 << n) - 1
    blue = [(full ^ red[i]) & ~(1 << i) for i in range(n)]
    return n, red, blue


def has_clique(P, t, adj):
    """True iff the vertex set P (bit mask) contains a clique of size t in graph adj."""
    if t <= 0:
        return True
    if P.bit_count() < t:
        return False
    if t == 1:
        return P != 0
    # greedy colouring: vertices listed with their colour number (non-decreasing)
    order = []
    U = P
    col = 0
    while U:
        col += 1
        Q = U
        while Q:
            low = Q & -Q
            v = low.bit_length() - 1
            Q &= ~low
            Q &= ~adj[v]
            U &= ~low
            order.append((v, col))
    # branch on vertices in reverse order; colour bound prunes
    for idx in range(len(order) - 1, -1, -1):
        v, c = order[idx]
        if c < t:
            return False
        if has_clique(P & adj[v], t - 1, adj):
            return True
        P &= ~(1 << v)
    return False


G = {}


def init(n, red, blue):
    G["n"], G["red"], G["blue"] = n, red, blue


def check_vertex(args):
    v, colour, t = args
    adj = G["red"] if colour == "red" else G["blue"]
    higher = adj[v] >> (v + 1) << (v + 1)          # neighbours of v with larger index
    return v, has_clique(higher, t - 1, adj)


def main():
    path, k, l = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    workers = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    n, red, blue = read_matrix(path)
    print(f"read {path}: N={n}, red degrees {min(r.bit_count() for r in red)}..{max(r.bit_count() for r in red)}")
    ok = True
    with Pool(workers, initializer=init, initargs=(n, red, blue)) as pool:
        for colour, t in (("red", k), ("blue", l)):
            bad = [v for v, found in pool.imap_unordered(check_vertex, [(v, colour, t) for v in range(n)]) if found]
            print(f"{colour} clique of size {t}: {'FOUND (smallest vertices ' + str(sorted(bad)[:5]) + ')' if bad else 'none'}")
            ok = ok and not bad
            sys.stdout.flush()
    if ok:
        print(f"VERIFIED: 2-colouring of K_{n} with no red K_{k} and no blue K_{l}; hence R({k},{l}) >= {n + 1}")
    else:
        print("REJECTED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
