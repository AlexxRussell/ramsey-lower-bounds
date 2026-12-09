# Lower bounds for classical Ramsey numbers: R(10,12) ≥ 859, R(6,12) ≥ 295, R(7,10) ≥ 293, R(6,11) ≥ 269, R(5,10) ≥ 150, R(4,11) ≥ 103, R(5,20) ≥ 441, R(5,15) ≥ 287, R(5,16) ≥ 298

## Summary

| Number | Radziszowski, *Small Ramsey Numbers*, revision 18 (2026) | Best earlier public witness we found | Here | Status |
| --- | --- | --- | --- | --- |
| R(10,12) | not tabulated (798 from R(10,10), Table Ia) | 857 (P. J. Chrisbacher, Zenodo 10.5281/zenodo.24509068; jamesal1/ramsey_records, 6 December 2026); 856 (google-research/ramsey_number_bounds, October 2026) | **859** | new; highest public bound found on 8 December 2026 |
| R(6,12) | 294 (Table Ia, E. Kuznetsov 2016) | 294 (E. Kuznetsov, arXiv:1505.07186, 2016) | **295** | new; highest public bound found on 9 December 2026 |
| R(7,10) | 292 (Table Ia, E. Kuznetsov 2016) | 292 (E. Kuznetsov, arXiv:1505.07186, 2016) | **293** | new; highest public bound found on 8 December 2026 |
| R(6,11) | 262 (Table Ia, M. Tatarević 2020) | 262 (M. Tatarević, 2020) | **269** | new; highest public bound found on 8 December 2026 |
| R(5,10) | 149 (Table Ia, Exoo–Tatarevic 2015) | 149 (G. Exoo and M. Tatarevic, 2015) | **150** | new; highest public bound found on 8 December 2026 |
| R(4,11) | 102 (Table Ia, Exoo–Tatarevic 2015) | 102 (G. Exoo and M. Tatarevic, 2015) | **103** | new; highest public bound found on 8 December 2026 |
| R(5,20) | 424 (Table IIa) | 433 (jamesal1/ramsey_records, 6 December 2026) | **441** | new; highest public bound we found on 7 December 2026 |
| R(5,15) | 275 (Table Ia) | 292 (E. Kuznetsov, in chrispbsmolen/ramsey-witnesses, 23 November 2026) | 287 | not a record (see correction) |
| R(5,16) | 293 (Table IIa) | 323 (E. Kuznetsov, in chrispbsmolen/ramsey-witnesses, 23 November 2026) | 298 | not a record (see correction) |

**Correction (7 December 2026).** When R(5,15) ≥ 287 and R(5,16) ≥ 298 were posted here on 6 December, we
compared them with the survey and with the repositories we knew of, and missed witnesses posted on GitHub in
November 2026: E. Kuznetsov's colourings for R(5,15) ≥ 292 and R(5,16) ≥ 323 (chrispbsmolen/ramsey-witnesses,
23 November) and jamesal1/ramsey_records' colourings for R(5,15) ≥ 287 and R(5,16) ≥ 313 (28 November). Our
two colourings were found independently and are correct, but they are neither first nor best. They stay here
as checked witnesses.

## R(10,12) ≥ 859

There is a 2-colouring of the edges of K_858 with no red K_10 and no blue K_12, so **R(10,12) ≥ 859**.

### The colouring

The graph has 858 vertices, constructed by Xu, Xie and Radziszowski's gluing construction (J. Graph Theory 47,
2004, Construction 1; DS1 item 2.3.h) with parameters k = 10, p = 3, q = 10 and m = 24, giving
797 + 24 + 37 = 858 vertices:

- **Core H (vertices 0 to 796, 797 vertices):** the Paley graph P(797), which has clique number 9 and
  independence number 9 (witnessing R(10,10) ≥ 798). Vertices are indexed so that vertices 0 to 23 form the
  24-vertex common induced subgraph M, corresponding to residues

      0 17 41 52 72 73 110 140 267 276 280 289 329 336 439 490 499 513 557 642 643 697 711 716

  in Z_797. The subgraph M has 211 red edges, no red K_9 (clique number 8), and no blue triangle (independence
  number 2).
- **Clone block M_W (vertices 797 to 820, 24 vertices):** an induced copy of M. For each i in 0..23, vertex
  797 + i copies all adjacencies of vertex i to H \ {i} and of vertex 821 + i to G \ {821 + i}, while the
  twin edges {i, 797 + i} and {797 + i, 821 + i} are blue.
- **Extension G (vertices 821 to 857, 37 vertices):** a 37-vertex (10,3)-graph (508 red edges, clique number
  9, independence number 2, blue degrees 7 to 9) whose induced subgraph on vertices 821 to 844 is isomorphic
  to M. Between H and G, the 24 matching edges {i, 821 + i} (0 ≤ i < 24) are red and all other edges are blue.

In total, K_858 has 367,653 edges: 169,561 red edges (red degrees 43 to 445, average 395.25) and 198,092 blue
edges (blue degrees 412 to 814, average 461.75).

### How it was checked

Independently of the construction proof, two separately written programs with zero shared code read the full
858 × 858 graph directly across both file formats (`R10_12_K858.g6` and `R10_12_K858.txt`), check symmetry and
zero diagonal on all pairs, and verify the absence of red K_10 and blue K_12:

1. `check/checker_bb.cpp` (C++20, Tomita/BBMC greedy-colouring branch and bound, zero symmetry assumptions,
   run on `R10_12_K858.g6`):
   - Red K_10: full exact search over all 858 vertices (`FULL_EXACT`, zero symmetry, zero partition). No red
     K_10 (460,394,907 nodes; 12.7 seconds on 18 threads).
   - Blue K_12: exact partition search (`PARTITION_EXACT`, `--split 797 --core-free 10`, zero symmetry). It
     first proves directly on the raw induced subgraph [0, 797) that it is blue-K_10-free, then exhaustively
     enumerates all 905 non-empty blue cliques in [797, 858) (confirming none has size 12) and checks all 396
     cliques of size s ≥ 3 for a blue (12 − s)-clique in their common blue neighbourhood in [0, 797). Together
     these cover all 12-subsets with zero construction assumptions. No blue K_12 (1,404,182,100 nodes;
     41.9 seconds on 18 threads).
   - Output: `check/output_checker_bb_R10_12.txt`.
2. `check/checker_ref.c` (pure C99 textbook bitset intersection backtracking with no colouring bound or vertex
   reordering, run on `R10_12_K858.txt --format adj`):
   - Exact partition search (`--split 797 --core-free 10 --core-aut check/core797_shift.aut`), after
     exhaustively auditing all 317,206 pairs of the cyclic core automorphism on [0, 797). No red K_10
     (614,418,333 nodes; 7.7 seconds on 16 threads) and no blue K_12 (4,333,263,033 nodes; 60.8 seconds on
     16 threads).
   - Output: `check/output_checker_ref_R10_12.txt`.

Controls: asked for a red K_9 and a blue K_11 instead, both programs find concrete witnesses and re-check every
pair on the raw matrix (for example, red K_9 `{182, 218, 320, 358, 553, 568, 608, 707, 708}` and blue K_11
`{0, 8, 203, 314, 691, 770, 773, 774, 777, 822, 838}`). Thus the clique number is exactly 9 and the
independence number is exactly 11. Both `R10_12_K858.g6` (SHA-256
`8d5cba2f4460f322e0c0db1d8e414e46c5e354fd78db1a95c4aaaa0bb2f6bd2e`) and `R10_12_K858.txt` decode to the exact
same 858 × 858 adjacency matrix entry by entry.

### How it was found

Constructed on 8 December 2026 via Xu–Xie–Radziszowski gluing on Paley(797) with a 37-vertex (10,3)-graph
obtained by computational search.

Research direction, target selection, and verification standards were led by Alexander Russell, with
implementation, computational search, and verification assisted by AI agents (Google Gemini, OpenAI Codex,
and Anthropic Claude).

### Public state checked

On 8 December 2026 we checked Radziszowski's survey (revision 18, April 2026; R(10,12) has no dedicated lower
bound tabulated, with R(10,10) ≥ 798 in Table Ia and R(10,12) ≤ 81,123 in Table Ib), the Leaps in Bounds
tracker (`leapsinbounds.org`, which lists 856 from `google-research/ramsey_number_bounds`, October 2026, and
certified 798), `ramseygraphs.org`, Zenodo, GitHub repositories tracking Ramsey lower bounds
(`Petebacher/ramsey-r10-12`, `jamesal1/ramsey_records`, `chrispbsmolen/ramsey-witnesses`,
`8rulerstar/ramsey-lower-bounds`), Hexagon, and arXiv. The highest public lower bounds found were 857 (on
K_856), by P. J. Chrisbacher (`Petebacher/ramsey-r10-12`, Zenodo `10.5281/zenodo.24509068`) and an independent
witness in `jamesal1/ramsey_records` (6 December 2026), ahead of 856 (`google-research/ramsey_number_bounds`,
22 October 2026). The 858-vertex colouring here improves this by 2 to R(10,12) ≥ 859.

## R(6,12) ≥ 295

There is a 2-colouring of the edges of K_294 with no red K_6 and no blue K_12, so **R(6,12) ≥ 295**.

### The colouring

This is a non-circulant 2-colouring of K_294 (43,071 edges in total):

- 16,067 red edges (red degrees 105 to 113, average 109.30);
- 27,004 blue edges (blue degrees 180 to 188, average 183.70).

### How it was checked

Three separately written programs read the full 294 × 294 graph with zero symmetry assumptions (`FULL_EXACT`)
and accept it:

1. `check/checker_bb.cpp` (C++20, Tomita/BBMC greedy-colouring branch and bound, run on `R6_12_K294.g6`):
   no red K_6 (104,573 nodes; 2.9 ms on 18 threads) and no blue K_12 (19,276,722 nodes; 0.57 seconds on 18
   threads). Output: `check/output_checker_bb_R6_12.txt`.
2. `check/checker_ref.c` (pure C99 textbook bitset intersection backtracking with no colouring bound or vertex
   reordering, run on `R6_12_K294.txt --format adj`): no red K_6 (330,819 nodes; 6.2 ms on 16 threads) and no
   blue K_12 (163,864,367 nodes; 1.76 seconds on 16 threads). Output: `check/output_checker_ref_R6_12.txt`.
3. The pure-Python checker of the Leaps in Bounds tracker (`leapsinbounds.org`): no red K_6 (1.5 seconds) and
   no blue K_12 (181.2 seconds; ~3.0 minutes total on one core).

Controls: asked for a red K_5 and a blue K_11 instead, all three checkers find concrete witnesses and re-check
every pair on the raw matrix (for example, red K_5 `{0, 4, 20, 24, 66}` and blue K_11
`{0, 56, 79, 94, 143, 155, 193, 195, 202, 242, 274}`). Thus the clique number is exactly 5 and the
independence number is exactly 11. Both `R6_12_K294.g6` (SHA-256
`9988fd034d5778066685f7c479b9bc9e3a5de47e5e417df38f699c6259864c00`) and `R6_12_K294.txt` (SHA-256
`01f2e2e9bb0138bd1171d0e959a5acdd1ef99861709fda1afbf43896f78b807a`) decode to the exact same 294 × 294
adjacency matrix entry by entry.

### How it was found

Found on 9 December 2026 (UTC) via heuristic local search starting from previously known lower-bound
constructions.

Research direction, target selection, and verification standards were led by Alexander Russell, with
implementation, computational search, and verification assisted by AI agents (Google Gemini, OpenAI Codex,
and Anthropic Claude).

### Public state checked

On 9 December 2026 (UTC) we checked Radziszowski's survey (revision 18, April 2026: Table Ia lists 294 from
E. Kuznetsov 2016; Table Ib upper bound 1,855 from Angeltveit and McKay 2024), `ramseygraphs.org` (294), the
Leaps in Bounds tracker (`leapsinbounds.org`, verified certificate `ramsey-6-12-lower-294` at 294), GitHub
repositories collecting 2026 Ramsey witnesses (`jamesal1/ramsey_records`, `8rulerstar/ramsey-lower-bounds`,
`chrispbsmolen/ramsey-witnesses`, `arhancanli/quantavane-ramsey-records`, `Petebacher`), Zenodo, Hexagon, and
arXiv, together with constructive inequalities (DS1 item 2.3.e gives at most 279; item 2.3.h gives at most
274). No public lower bound above 294 was found, breaking the 10-year-old record of 294.

## R(7,10) ≥ 293

There is a 2-colouring of the edges of K_292 with no red K_7 and no blue K_10, so **R(7,10) ≥ 293**.

### The colouring

This is a non-circulant 2-colouring of K_292 (42,486 edges in total):

- 20,292 red edges (red degrees 133 to 144, average 138.99);
- 22,194 blue edges (blue degrees 147 to 158, average 152.01).

### How it was checked

Three separately written programs read the full 292 × 292 graph with zero symmetry assumptions (`FULL_EXACT`)
and accept it:

1. `check/checker_bb.cpp` (C++20, Tomita/BBMC greedy-colouring branch and bound, run on `R7_10_K292.g6`):
   no red K_7 (597,796 nodes; 6.3 ms on 18 threads) and no blue K_10 (1,569,169 nodes; 18.5 ms on 18 threads).
   Output: `check/output_checker_bb_R7_10.txt`.
2. `check/checker_ref.c` (pure C99 textbook bitset intersection backtracking with no colouring bound or vertex
   reordering, run on `R7_10_K292.txt --format adj`): no red K_7 (2,260,110 nodes; 11.3 ms on 16 threads) and
   no blue K_10 (27,404,968 nodes; 88.2 ms on 16 threads). Output: `check/output_checker_ref_R7_10.txt`.
3. The pure-Python checker of the Leaps in Bounds tracker (`leapsinbounds.org`): no red K_7 (3.0 seconds) and
   no blue K_10 (21.6 seconds; 24.8 seconds total on one core).

Controls: asked for a red K_6 and a blue K_9 instead, all three checkers find concrete witnesses and re-check
every pair on the raw matrix (for example, red K_6 `{0, 1, 2, 13, 14, 15}` and blue K_9
`{0, 3, 6, 32, 39, 42, 84, 165, 168}`). Thus the clique number is exactly 6 and the independence number is
exactly 9. Both `R7_10_K292.g6` (SHA-256
`e5699ef616766d5d4764c8c08ecb0f7720f6500d74b1990181a30e71907e674a`) and `R7_10_K292.txt` (SHA-256
`dc3ccc28801063bda7843415e6f5dd807f76c17876a4dfb33042a48361d61704`) decode to the exact same 292 × 292
adjacency matrix entry by entry.

### How it was found

Found on 8 December 2026 via heuristic local search starting from previously known lower-bound constructions.

Research direction, target selection, and verification standards were led by Alexander Russell, with
implementation, computational search, and verification assisted by AI agents (Google Gemini, OpenAI Codex,
and Anthropic Claude).

### Public state checked

On 8 December 2026 we checked Radziszowski's survey (revision 18, April 2026: Table Ia lists 292 from
Kuznetsov 2016; Table Ib upper bound 2,119 from Angeltveit and McKay 2024), `ramseygraphs.org` (292), the
Leaps in Bounds tracker (`leapsinbounds.org`, verified certificate `ramsey-7-10-lower-292` at 292), GitHub
repositories collecting 2026 Ramsey witnesses (`jamesal1/ramsey_records`, `8rulerstar/ramsey-lower-bounds`,
`chrispbsmolen/ramsey-witnesses`, `arhancanli/quantavane-ramsey-records`, `Petebacher`), Zenodo, Hexagon, and
arXiv, together with constructive inequalities (DS1 item 2.3.i gives 4·R(4,9) − 3 = 289; item 2.3.h gives at
most 292). No public lower bound above 292 was found, breaking the 10-year-old record of 292.

## R(6,11) ≥ 269

There is a 2-colouring of the edges of K_268 with no red K_6 and no blue K_11, so **R(6,11) ≥ 269**.

### The colouring

This is a 2-block Z_134-invariant asymmetric 2-colouring of K_268 (35,778 edges in total). The 268 vertices
are pairs (x, b) with x in Z_134 and b in {0, 1}, indexed as 134·b + x:

- Inside block 0 (vertices 0 to 133), {(x, 0), (y, 0)} is red when min(|x − y|, 134 − |x − y|) is one of the
  24 distances

      1 4 5 6 9 13 14 16 17 19 20 21 22 23 24 25 30 31 33 36 37 43 45 58

- Inside block 1 (vertices 134 to 267), {(x, 1), (y, 1)} is red when min(|x − y|, 134 − |x − y|) is one of
  the 25 distances

      1 4 5 6 9 13 14 16 17 19 20 21 22 23 24 25 30 31 33 36 37 43 45 47 54

- Between the blocks, {(x, 0), (y, 1)} is red when y − x mod 134 is one of the 54 differences

      1 3 5 7 13 14 17 19 20 25 26 27 28 29 30 31 33 34 36 37 41 44 45 46 49 51 54
      79 82 84 87 88 89 92 96 97 99 100 102 103 104 105 106 107 108 113 114 116 119 120 126 128 130 132

- All other edges are blue.

Every vertex in block 0 has red degree 102 (blue degree 165) and every vertex in block 1 has red degree 104
(blue degree 163): 13,802 red edges (average degree 103.00) and 21,976 blue edges (average degree 164.00).

### How it was checked

Three separately written programs read the full 268 × 268 graph with zero symmetry assumptions (`FULL_EXACT`)
and accept it:

1. `check/checker_bb.cpp` (C++20, Tomita/BBMC greedy-colouring branch and bound, run on `R6_11_K268.g6`):
   no red K_6 (86,785 nodes; 1.7 ms on 18 threads) and no blue K_11 (13,511,829 nodes; 99.4 ms on 18 threads).
   Output: `check/output_checker_bb_R6_11.txt`.
2. `check/checker_ref.c` (pure C99 textbook bitset intersection backtracking with no colouring bound or vertex
   reordering, run on `R6_11_K268.txt --format adj`): no red K_6 (253,200 nodes; 1.6 ms on 16 threads) and
   no blue K_11 (103,872,754 nodes; 472.1 ms on 16 threads). Output: `check/output_checker_ref_R6_11.txt`.
3. The pure-Python checker of the Leaps in Bounds tracker (`leapsinbounds.org`): no red K_6 (0.60 seconds)
   and no blue K_11 (64.7 seconds; 65.4 seconds total on one core).

Controls: asked for a red K_5 and a blue K_10 instead, all three checkers find concrete witnesses and re-check
every pair on the raw matrix (for example, red K_5 `{0, 1, 5, 6, 22}` and blue K_10
`{0, 2, 10, 12, 44, 51, 54, 62, 196, 261}`). Thus the clique number is exactly 5 and the independence number
is exactly 10. Both `R6_11_K268.g6` (SHA-256
`9b694e9063f2a5c16dc14a0fd647a3299a51a52f16f3ac0a9792ede46ff5a161`) and `R6_11_K268.txt` (SHA-256
`559ce2523664f2b5fb2ea8f74c7fd34280e4ec2ace0ade6c744a4346464de7fa`) decode to the exact same 268 × 268
adjacency matrix entry by entry.

### How it was found

Found on 8 December 2026 (UTC) via computational search over 2-block Z_134-invariant asymmetric colourings.

Research direction, target selection, and verification standards were led by Alexander Russell, with
implementation, computational search, and verification assisted by AI agents (Google Gemini, OpenAI Codex,
and Anthropic Claude).

### Public state checked

On 8 December 2026 (UTC) we checked Radziszowski's survey (revision 18, April 2026: Table Ia lists 262 from
M. Tatarević 2020; Table Ib upper bound 1,346 from Angeltveit and McKay 2024), `ramseygraphs.org` (262), the
Leaps in Bounds tracker (`leapsinbounds.org`, verified certificate `ramsey-6-11-lower-262` at 262), GitHub
repositories collecting 2026 Ramsey witnesses (`jamesal1/ramsey_records`, `8rulerstar/ramsey-lower-bounds`,
`chrispbsmolen/ramsey-witnesses`, `arhancanli/quantavane-ramsey-records`, `Petebacher`), Zenodo, Hexagon, and
arXiv, together with constructive inequalities (DS1 item 2.3.i gives 4·R(5,6) − 3 = 233; item 2.3.h gives at
most 261). No public lower bound above 262 was found, improving the 6-year-old record by 7 vertices.

## R(5,10) ≥ 150

There is a 2-colouring of the edges of K_149 with no red K_5 and no blue K_10, so **R(5,10) ≥ 150**.

### The colouring

This is a non-circulant 2-colouring of K_149 (11,026 edges in total):

- 4,324 red edges (red degrees 55 to 62, average 58.04);
- 6,702 blue edges (blue degrees 86 to 93, average 89.96).

### How it was checked

Three separately written programs read the full 149 × 149 graph with zero symmetry assumptions (`FULL_EXACT`)
and accept it:

1. `check/checker_bb.cpp` (C++20, Tomita/BBMC greedy-colouring branch and bound, run on `R5_10_K149.g6`):
   no red K_5 (2,647 nodes; 1.4 ms on 18 threads) and no blue K_10 (82,050 nodes; 3.5 ms on 18 threads).
   Output: `check/output_checker_bb_R5_10.txt`.
2. `check/checker_ref.c` (pure C99 textbook bitset intersection backtracking with no colouring bound or vertex
   reordering, run on `R5_10_K149.txt --format adj`): no red K_5 (16,466 nodes; 0.5 ms on 16 threads) and no
   blue K_10 (1,523,841 nodes; 8.1 ms on 16 threads). Output: `check/output_checker_ref_R5_10.txt`.
3. The pure-Python checker of the Leaps in Bounds tracker (`leapsinbounds.org`): no red K_5 (0.02 seconds) and
   no blue K_10 (0.53 seconds; 0.56 seconds total on one core).

Controls: asked for a red K_4 and a blue K_9 instead, all three checkers find concrete witnesses and re-check
every pair on the raw matrix (for example, red K_4 `{0, 1, 8, 9}` and blue K_9
`{0, 2, 4, 6, 30, 44, 72, 75, 113}`). Thus the clique number is exactly 4 and the independence number is
exactly 9. Both `R5_10_K149.g6` (SHA-256
`c745fdf3ba240dee0a0e70245a6d539d8922ddaaf6f1a536aa29aa378eab87ab`) and `R5_10_K149.txt` (SHA-256
`58e0fca55333754a04bb3423a0564e066c496e229bc267eb14fac7364f5e4890`) decode to the exact same 149 × 149
adjacency matrix entry by entry.

### How it was found

Found on 8 December 2026 via heuristic local search starting from previously known lower-bound constructions.

Research direction, target selection, and verification standards were led by Alexander Russell, with
implementation, computational search, and verification assisted by AI agents (Google Gemini, OpenAI Codex,
and Anthropic Claude).

### Public state checked

On 8 December 2026 we checked Radziszowski's survey (revision 18, April 2026: Table Ia lists 149 from Exoo
and Tatarevic 2015; Table Ib upper bound 381 from Angeltveit and McKay 2024), `ramseygraphs.org` (149), the
Leaps in Bounds tracker (`leapsinbounds.org`, verified certificate `ramsey-5-10-lower-149` at 149), Hexagon,
GitHub repositories collecting 2026 Ramsey witnesses (`jamesal1/ramsey_records`,
`8rulerstar/ramsey-lower-bounds`, `chrispbsmolen/ramsey-witnesses`, `arhancanli/quantavane-ramsey-records`,
`Petebacher`), Zenodo, and arXiv, together with constructive inequalities (DS1 item 2.3.i gives
4·R(3,9) − 3 = 141; item 2.3.h gives at most 125). No public lower bound above 149 was found, breaking the
11-year-old record of 149.

## R(4,11) ≥ 103

There is a 2-colouring of the edges of K_102 with no red K_4 and no blue K_11, so **R(4,11) ≥ 103**.

### The colouring

This is a non-circulant 2-colouring of K_102 (5,151 edges in total):

- 1,583 red edges (red degrees 27 to 34, average 31.04);
- 3,568 blue edges (blue degrees 67 to 74, average 69.96).

### How it was checked

Three separately written programs read the full 102 × 102 graph with zero symmetry assumptions (`FULL_EXACT`)
and accept it:

1. `check/checker_bb.cpp` (C++20, Tomita/BBMC greedy-colouring branch and bound, run on `R4_11_K102.g6`):
   no red K_4 (555 nodes; 0.7 ms on 18 threads) and no blue K_11 (86,996 nodes; 2.3 ms on 18 threads).
   Output: `check/output_checker_bb_R4_11.txt`.
2. `check/checker_ref.c` (pure C99 textbook bitset intersection backtracking with no colouring bound or vertex
   reordering, run on `R4_11_K102.txt --format adj`): no red K_4 (1,066 nodes; 0.8 ms on 16 threads) and no
   blue K_11 (1,160,591 nodes; 5.2 ms on 16 threads). Output: `check/output_checker_ref_R4_11.txt`.
3. The pure-Python checker of the Leaps in Bounds tracker (`leapsinbounds.org`): no red K_4 (0.005 seconds)
   and no blue K_11 (0.39 seconds; 0.40 seconds total on one core).

Controls: asked for a red K_3 and a blue K_10 instead, all three checkers find concrete witnesses and re-check
every pair on the raw matrix (for example, red K_3 `{0, 5, 10}` and blue K_10
`{0, 1, 2, 3, 4, 9, 14, 70, 76, 77}`). Thus the clique number is exactly 3 and the independence number is
exactly 10. Both `R4_11_K102.g6` (SHA-256
`b3e547c0b6f31f0219dabecd9055cb8684afe1cc8061d07069cec742e00e625b`) and `R4_11_K102.txt` (SHA-256
`e72a69f95b5283abce6c2e2dfdf4138586d6feb5bdd83bb6821708e9fe663936`) decode to the exact same 102 × 102
adjacency matrix entry by entry.

### How it was found

Found on 8 December 2026 via heuristic local search starting from previously known lower-bound constructions.

Research direction, target selection, and verification standards were led by Alexander Russell, with
implementation, computational search, and verification assisted by AI agents (Google Gemini, OpenAI Codex,
and Anthropic Claude).

### Public state checked

On 8 December 2026 we checked Radziszowski's survey (revision 18, April 2026: Table Ia lists 102 from Exoo
and Tatarevic 2015; Table Ib upper bound 170 from Angeltveit and McKay 2024), `ramseygraphs.org` (102), the
Leaps in Bounds tracker (`leapsinbounds.org`, verified certificate `ramsey-4-11-lower-102` at 102), Hexagon,
GitHub repositories collecting 2026 Ramsey witnesses (`jamesal1/ramsey_records`,
`8rulerstar/ramsey-lower-bounds`, `chrispbsmolen/ramsey-witnesses`, `arhancanli/quantavane-ramsey-records`,
`Petebacher`), Zenodo, and arXiv, together with constructive inequalities (the increment bound gives
R(4,10) + 6 = 98; item 2.3.h gives at most 88). No public lower bound above 102 was found, breaking the
11-year-old record of 102.

## R(5,20) ≥ 441

There is a 2-colouring of the edges of K_440 with no red K_5 and no blue K_20, so **R(5,20) ≥ 441**.

### The colouring

The 440 vertices are pairs (x, b) with x in Z_220 and b in {0, 1}: two blocks of 220. In the matrix file,
vertex x of block b has index 220·b + x.

- An edge inside a block, {(x, b), (y, b)}, is red when min(|x − y|, 220 − |x − y|) is one of the 27 distances

      7 8 11 12 18 26 28 33 42 44 53 54 55 68 74 77 82 86 87 92 93 94 98 99 102 107 110

- An edge between the blocks, {(x, 0), (y, 1)}, is red when y − x mod 220 is one of the 73 differences

      2 5 7 11 18 20 21 22 25 35 38 40 41 42 44 45 53 58 59 60 61 62 66 77 78 80 82 87 88 93 95 98 100
      101 102 107 110 113 118 119 120 122 125 127 132 133 138 140 142 143 154 158 159 160 161 162 167
      175 176 178 179 180 182 185 195 198 199 200 202 209 213 215 218

  This set is closed under negation, so the rule does not depend on the order of the blocks.
- All other edges are blue.

Every vertex has red degree 126 (53 inside its block, 73 to the other block): 27,720 red edges and 68,860
blue edges. The colouring is invariant under x ↦ x + 1 in both blocks and under swapping the blocks, so its
automorphism group is transitive on the 440 vertices. Both sets above are unions of orbits of the
multiplier group generated by 19 in the units of Z_220 (order 10; it contains −1 because 19^5 ≡ −1):
11 of the 30 orbits on the distances 1 to 110, and 13 of the 31 orbits on Z_220.

### How it was checked

Two separately written programs read the full 440 × 440 matrix and accept it:

1. `check/rcheck640.cpp`: the plain ordered clique enumeration of `check/rcheck.cpp` (see below), with room
   for 640 vertices. It assumes no symmetry. Every one of the 440 vertices was tried as the smallest vertex
   of a clique, split over 36 processes. No red K_5 (706,431 search nodes) and no blue K_20
   (848,543,238,483 nodes); about 11 minutes on 18 cores. Output: `check/output_rcheck640_R5_20.txt`.
2. `check/verify_twoblock.cpp`: checks the format; checks on the matrix itself that the two maps above
   (translation in both blocks, block swap) are automorphisms and that together they move vertex 0 to
   every vertex; searches all vertices for a red K_5; then searches the blue cliques through vertex 0 by
   branch and bound with a greedy colouring bound. No red K_5; no blue K_20 (155,307,954 nodes, 70 seconds
   on one core). Output: `check/output_verify_twoblock_R5_20.txt`.

Control: asked for a red K_4 and a blue K_19 instead, the second program finds both (0, 7, 18, 128 and a
19-vertex blue clique, each re-checked edge by edge) and rejects. So neither forbidden size can be lowered.

### How it was found

An exhaustive search over two-block colourings with the symmetry described above, whose red sets are
unions of orbits of a multiplier group. For each family a SAT solver proposes a union of orbits, a clique
finder returns the red K_5 and blue K_20 through vertex 0, and each becomes a clause, until a colouring
passes or the family is proved empty. The family with blocks of 220 and multiplier 19 (61 orbit variables)
gave this colouring on 7 December 2026; of the other families tried for R(5,20), 1,123 were proved empty
and 27 hit the time limit.

The search programs and checkers were written and run by AI agents (Claude, Anthropic, and Gemini through
Google Antigravity), directed by Alexander Russell. The colouring was found by the second, faster version
of the search on a Google Colab CPU machine, and checked on a Mac, on 7 December 2026.

### Public state checked

On 7 December 2026 we looked at the survey (revision 18 is still the current one), at the GitHub
repositories that collect recent Ramsey witnesses (jamesal1/ramsey_records, chrispbsmolen/ramsey-witnesses,
Petebacher/ramsey-r5-20-21, 8rulerstar/ramsey-lower-bounds, njfarnsworth/ramsey-registry), at the Leaps in
Bounds tracker (no row for R(5,20)), at the Hexagon preprint server and at recent arXiv papers on Ramsey
lower bounds. The highest bound we found for R(5,20) was 433, from four copies of a 108-vertex
(3,19)-graph (jamesal1/ramsey_records, 6 December 2026). Before that came 427 (Petebacher/ramsey-r5-20-21,
24 November 2026) and 424 in the survey [XSR2]. We cannot see unpublished work.

A remark: the step R(k, l) ≥ R(k, l − 1) + 2k − 3 turns this into R(5,21) ≥ 448, below the public
R(5,21) ≥ 449 (jamesal1/ramsey_records), so it gives nothing new there.

## R(5,15) ≥ 287 and R(5,16) ≥ 298

- There is a 2-colouring of the edges of K_286 with no red K_5 and no blue K_15, so R(5,15) ≥ 287.
- There is a 2-colouring of the edges of K_297 with no red K_5 and no blue K_16, so R(5,16) ≥ 298.

How these compare with earlier public witnesses is in the summary and correction at the top.

### The colouring for R(5,15)

Vertices are the integers 0 to 285. The edge {i, j} is red when min(|i − j|, 286 − |i − j|) is one of

    1 2 6 10 11 13 15 16 18 19 20 22 27 28 32 34 39 42 46 51 53 54 55 58 59 60 62 63 65 66 67 72 77
    84 86 91 93 96 98 99 102 106 111 117 119 121 123 124 129 136 137 140 143

and blue otherwise. This is a circulant colouring: 53 red distances, every vertex has red degree 105,
15,015 red edges and 25,740 blue edges. The red distance set is closed under multiplication by 27
modulo 286 (and by −1): it is a union of 17 of the 39 orbits, on the distances 1 to 143, of the
multiplier group of order 10 generated by 27 and −1.

### The colouring for R(5,16)

Vertices are the integers 0 to 296. The edge {i, j} is red when min(|i − j|, 297 − |i − j|) is one of

    1 6 7 10 11 12 19 20 23 32 33 34 46 47 48 49 61 71 73 74 75 77 82 85 87 89 93 96 99 101 102 103
    104 107 110 112 115 118 121 123 125 127 128 130 132 134 136 139 140 142 145 147

and blue otherwise. This is a circulant colouring: 52 red distances, every vertex has red degree 104,
15,444 red edges and 28,512 blue edges. The red distance set is closed under multiplication by 82
modulo 297 (and by −1): it is a union of 16 of the 40 orbits, on the distances 1 to 148, of the
multiplier group of order 10 generated by 82 and −1.

### How they were checked

Two separately written programs read each full adjacency matrix and accept it:

1. `rcheck.cpp`: plain ordered clique enumeration (every vertex tried as the smallest vertex of a clique,
   with only the bound "current size + candidates left < target"). No red K_5 and no blue K_15 in the
   286-vertex colouring; no red K_5 and no blue K_16 in the 297-vertex colouring; about 2.1 × 10^9 search
   nodes each.
2. `verify_ramsey.py`: branch and bound with a colouring bound, pure Python. Same verdicts.

The checker of the Leaps in Bounds tracker (leapsinbounds.org), a third program, accepts both graphs too.

Controls: the same programs accept known colourings for R(5,7) ≥ 80 and R(6,6) ≥ 102 and reject them
when asked for a clique one smaller. The 286-vertex colouring contains red K_4 (336,765 of them) and
blue K_14 (2,495,350), and the 297-vertex colouring contains a red K_4 and a blue K_15, so no forbidden
size can be lowered for either.

### How they were found

An exhaustive search over circulant colourings of K_N whose red distance set is a union of orbits of a
multiplier group ⟨u, −1⟩ of the units of Z_N. For each family a SAT solver proposes a union of orbits, a
clique finder returns the red K_5 and blue K_15 through vertex 0, and each becomes a clause; this
repeats until a colouring passes or the family is proved empty. The family N = 286, u = 27 (39 orbit
variables) gave the R(5,15) colouring, and the family N = 297, u = 82 (40 orbit variables) gave the R(5,16) colouring.
For R(5,15) and N = 275 to 330, all 342 families with at most 34 orbits (and a multiplier group of order at
least 4) are empty.

The search and both checkers were written and run by an AI agent (Claude Fable 5.2 with Claude Opus 5.5
sub-agents, Anthropic), directed by Alexander Russell. Both colourings were found and checked on
6 December 2026.

### A remark

Item 2.3.h of the survey, in the form with the term k − 2 due to Xu, Shao and Radziszowski, gives
R(5, p + q − 1) ≥ R(5, p) + R(5, q) + 3. The survey's value R(5,15) ≥ 275 is this step with p = 2 and
q = 14 (5 + 267 + 3). The same step from R(5,15) ≥ 287 gives R(5,16) ≥ 295; the 297-vertex colouring
above is a direct witness for the stronger bound 298.

## Files

- `R10_12_K858.txt`: first line 858, then the 858 × 858 matrix (1 = red, 0 = blue).
- `R10_12_K858.g6`: the red graph in graph6 (no 10-clique, no independent set of size 12).
- `R6_12_K294.txt`: first line 294, then the 294 × 294 matrix (1 = red, 0 = blue).
- `R6_12_K294.g6`: the red graph in graph6 (no 6-clique, no independent set of size 12).
- `R7_10_K292.txt`: first line 292, then the 292 × 292 matrix (1 = red, 0 = blue).
- `R7_10_K292.g6`: the red graph in graph6 (no 7-clique, no independent set of size 10).
- `R6_11_K268.txt`: first line 268, then the 268 × 268 matrix (1 = red, 0 = blue).
- `R6_11_K268.g6`: the red graph in graph6 (no 6-clique, no independent set of size 11).
- `R5_10_K149.txt`: first line 149, then the 149 × 149 matrix (1 = red, 0 = blue).
- `R5_10_K149.g6`: the red graph in graph6 (no 5-clique, no independent set of size 10).
- `R4_11_K102.txt`: first line 102, then the 102 × 102 matrix (1 = red, 0 = blue).
- `R4_11_K102.g6`: the red graph in graph6 (no 4-clique, no independent set of size 11).
- `R5_20_K440.txt`: first line 440, then the 440 × 440 matrix (1 = red, 0 = blue).
- `R5_20_K440.g6`: the red graph in graph6 (no 5-clique, no independent set of size 20).
- `R5_15_K286.txt`, `R5_15_K286.g6`: the same for the 286-vertex colouring (no 5-clique, no independent
  set of size 15).
- `R5_16_K297.txt`, `R5_16_K297.g6`: the same for the 297-vertex colouring (no 5-clique, no independent
  set of size 16).
- `check/checker_bb.cpp`, `check/checker_ref.c`: the two independent checkers used for R(10,12), R(6,12),
  R(7,10), R(6,11), R(5,10), and R(4,11).
- `check/core797_shift.aut`: cyclic shift automorphism generator on the 797-vertex core [0, 797), exhaustively
  audited before use by `checker_ref`.
- `check/output_checker_bb_R10_12.txt`, `check/output_checker_ref_R10_12.txt`: their output on the
  858-vertex colouring (including K_9 and K_11 tightness controls).
- `check/output_checker_bb_R6_12.txt`, `check/output_checker_ref_R6_12.txt`: their output on the
  294-vertex colouring (including K_5 and K_11 tightness controls).
- `check/output_checker_bb_R7_10.txt`, `check/output_checker_ref_R7_10.txt`: their output on the
  292-vertex colouring (including K_6 and K_9 tightness controls).
- `check/output_checker_bb_R6_11.txt`, `check/output_checker_ref_R6_11.txt`: their output on the
  268-vertex colouring (including K_5 and K_10 tightness controls).
- `check/output_checker_bb_R5_10.txt`, `check/output_checker_ref_R5_10.txt`: their output on the
  149-vertex colouring (including K_4 and K_9 tightness controls).
- `check/output_checker_bb_R4_11.txt`, `check/output_checker_ref_R4_11.txt`: their output on the
  102-vertex colouring (including K_3 and K_10 tightness controls).
- `check/rcheck.cpp`, `check/verify_ramsey.py`: the two checkers used for R(5,15) and R(5,16).
- `check/rcheck640.cpp`, `check/verify_twoblock.cpp`: the two checkers used for R(5,20).
- `check/output_rcheck.txt`, `check/output_verify_ramsey.txt`: their output on the 286-vertex colouring.
- `check/output_rcheck_R5_16.txt`, `check/output_verify_ramsey_R5_16.txt`: their output on the 297-vertex
  colouring.
- `check/output_rcheck640_R5_20.txt`, `check/output_verify_twoblock_R5_20.txt`: output on the 440-vertex
  colouring.
- `check/g6tool.py`: graph6 encoder and decoder used to write the `.g6` files.
- `SHA256SUMS`.

## Check it yourself

```sh
# R(10,12) >= 859 (two independent checkers, ~1 minute total on a multicore machine)
g++ -O3 -std=c++20 -pthread -o checker_bb check/checker_bb.cpp
./checker_bb R10_12_K858.g6 --color 1 --target 10                             # FULL_EXACT; STATUS=FREE
./checker_bb R10_12_K858.g6 --color 2 --target 12 --split 797 --core-free 10  # PARTITION_EXACT; STATUS=FREE

cc -O3 -std=c99 -pthread -o checker_ref check/checker_ref.c
./checker_ref R10_12_K858.txt --format adj --color 1 --target 10 --split 797 --core-free 10 --core-aut check/core797_shift.aut --threads 16
./checker_ref R10_12_K858.txt --format adj --color 2 --target 12 --split 797 --core-free 10 --core-aut check/core797_shift.aut --threads 16

# R(6,12) >= 295, R(7,10) >= 293, R(6,11) >= 269, R(5,10) >= 150, R(4,11) >= 103 (two independent FULL_EXACT checkers)
./checker_bb R6_12_K294.g6 --color 1 --target 6                               # FULL_EXACT; STATUS=FREE
./checker_bb R6_12_K294.g6 --color 2 --target 12                              # FULL_EXACT; STATUS=FREE
./checker_ref R6_12_K294.txt --format adj --color 1 --target 6 --threads 16   # FULL_EXACT; STATUS=FREE
./checker_ref R6_12_K294.txt --format adj --color 2 --target 12 --threads 16  # FULL_EXACT; STATUS=FREE

./checker_bb R7_10_K292.g6 --color 1 --target 7                               # FULL_EXACT; STATUS=FREE
./checker_bb R7_10_K292.g6 --color 2 --target 10                              # FULL_EXACT; STATUS=FREE
./checker_ref R7_10_K292.txt --format adj --color 1 --target 7 --threads 16   # FULL_EXACT; STATUS=FREE
./checker_ref R7_10_K292.txt --format adj --color 2 --target 10 --threads 16  # FULL_EXACT; STATUS=FREE

./checker_bb R6_11_K268.g6 --color 1 --target 6                               # FULL_EXACT; STATUS=FREE
./checker_bb R6_11_K268.g6 --color 2 --target 11                              # FULL_EXACT; STATUS=FREE
./checker_ref R6_11_K268.txt --format adj --color 1 --target 6 --threads 16   # FULL_EXACT; STATUS=FREE
./checker_ref R6_11_K268.txt --format adj --color 2 --target 11 --threads 16  # FULL_EXACT; STATUS=FREE

./checker_bb R5_10_K149.g6 --color 1 --target 5                               # FULL_EXACT; STATUS=FREE
./checker_bb R5_10_K149.g6 --color 2 --target 10                              # FULL_EXACT; STATUS=FREE
./checker_ref R5_10_K149.txt --format adj --color 1 --target 5 --threads 16   # FULL_EXACT; STATUS=FREE
./checker_ref R5_10_K149.txt --format adj --color 2 --target 10 --threads 16  # FULL_EXACT; STATUS=FREE

./checker_bb R4_11_K102.g6 --color 1 --target 4                               # FULL_EXACT; STATUS=FREE
./checker_bb R4_11_K102.g6 --color 2 --target 11                              # FULL_EXACT; STATUS=FREE
./checker_ref R4_11_K102.txt --format adj --color 1 --target 4 --threads 16   # FULL_EXACT; STATUS=FREE
./checker_ref R4_11_K102.txt --format adj --color 2 --target 11 --threads 16  # FULL_EXACT; STATUS=FREE

g++ -O3 -std=c++17 -o rcheck640 check/rcheck640.cpp
g++ -O3 -std=c++17 -o verify_twoblock check/verify_twoblock.cpp
./verify_twoblock R5_20_K440.txt 5 20    # about a minute on one core; prints VERDICT: ACCEPT
# rcheck640 with no symmetry: split the 440 roots over, say, 36 processes (S = 0..35)
for S in $(seq 0 35); do ./rcheck640 R5_20_K440.txt 5 20 $S 36 > out_$S.txt & done; wait
grep -h VERDICT out_*.txt | sort | uniq -c   # 36 lines ending in ACCEPT; about 3 CPU-hours in total

g++ -O3 -std=c++17 -o rcheck check/rcheck.cpp
./rcheck R5_15_K286.txt 5 15            # a few minutes on one core; prints ACCEPT
./rcheck R5_16_K297.txt 5 16
python3 check/verify_ramsey.py R5_15_K286.txt 5 15 2   # about 90 seconds on two cores; prints VERIFIED
python3 check/verify_ramsey.py R5_16_K297.txt 5 16 2
```

## References

- S. P. Radziszowski, *Small Ramsey Numbers*, Electronic Journal of Combinatorics, Dynamic Survey DS1,
  revision 18 (2026).
- X. Xu, Z. Xie and S. P. Radziszowski, *A constructive approach for the lower bounds on the Ramsey numbers
  R(s, t)*, Journal of Graph Theory 47 (2004) 231-239.
- X. Xu, Z. Shao and S. P. Radziszowski, *More constructive lower bounds on classical Ramsey numbers*,
  SIAM Journal on Discrete Mathematics 25 (2011) 394-400.
- G. Exoo and M. Tatarevic, *New lower bounds for classical Ramsey numbers*, Electronic Journal of
  Combinatorics 22(3) (2015) #P3.11.
- E. Kuznetsov, *Computational lower limits on small Ramsey numbers*, preprint, arXiv:1505.07186 (2016).
- M. Tatarević, *Ramsey numbers lower bounds* (2020), github.com/milostatarevic/ramsey-numbers.
- Earlier public witnesses (2026): github.com/google-research/google-research (`ramsey_number_bounds`),
  P. J. Chrisbacher (github.com/Petebacher/ramsey-r10-12, Zenodo 10.5281/zenodo.24509068;
  github.com/Petebacher/ramsey-r5-20-21), github.com/jamesal1/ramsey_records,
  github.com/chrispbsmolen/ramsey-witnesses (E. Kuznetsov's R(5,15) and R(5,16) colourings),
  github.com/arhancanli/quantavane-ramsey-records.

## History

- 6 December 2026, 17:59 UTC: R(5,15) ≥ 287 published here.
- 6 December 2026: R(5,16) ≥ 298 added.
- 7 December 2026: R(5,20) ≥ 441 added; comparison for R(5,15) and R(5,16) corrected (earlier public
  witnesses of November 2026, see the top).
- 8 December 2026: R(10,12) ≥ 859, R(7,10) ≥ 293, R(6,11) ≥ 269, R(5,10) ≥ 150, and R(4,11) ≥ 103 added.
- 9 December 2026: R(6,12) ≥ 295 added.

## Contact

Alexander Russell, github.com/AlexxRussell.
