#!/usr/bin/env python3
"""graph6 encode/decode for one graph.  usage: g6tool.py enc MATRIX.txt OUT.g6 | dec IN.g6 OUT_MATRIX.txt"""
import sys

def enc(adj):
    n = len(adj)
    if n <= 62: head = [n + 63]
    elif n <= 258047: head = [126, (n >> 12) + 63, ((n >> 6) & 63) + 63, (n & 63) + 63]
    else: raise ValueError("too large")
    bits = [adj[i][j] for j in range(1, n) for i in range(j)]
    bits += [0] * (-len(bits) % 6)
    body = [63 + int("".join(map(str, bits[p:p + 6])), 2) for p in range(0, len(bits), 6)]
    return bytes(head + body).decode("ascii")

def dec(s):
    b = [c - 63 for c in s.strip().encode("ascii")]
    if b[0] < 63: n, b = b[0], b[1:]
    else: n, b = (b[1] << 12) | (b[2] << 6) | b[3], b[4:]
    bits = [(x >> k) & 1 for x in b for k in (5, 4, 3, 2, 1, 0)]
    adj = [[0] * n for _ in range(n)]; p = 0
    for j in range(1, n):
        for i in range(j):
            adj[i][j] = adj[j][i] = bits[p]; p += 1
    assert not any(bits[p:]), "non-zero padding"
    return adj

def read_matrix(path):
    rows = open(path).read().split()
    n = int(rows[0]); adj = [[int(c) for c in r] for r in rows[1:n + 1]]
    assert len(adj) == n and all(len(r) == n for r in adj)
    return adj

if __name__ == "__main__":
    mode, a, b = sys.argv[1:4]
    if mode == "enc":
        open(b, "w").write(enc(read_matrix(a)) + "\n")
    else:
        adj = dec(open(a).read())
        open(b, "w").write(str(len(adj)) + "\n" + "\n".join("".join(map(str, r)) for r in adj) + "\n")
