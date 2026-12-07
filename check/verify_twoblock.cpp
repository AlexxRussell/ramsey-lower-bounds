// Independent check of a 2-colouring of K_N given as an N x N 0/1 matrix.
// '1' = red, '0' = blue (off-diagonal). Checks:
//   * format: N rows of N chars in {0,1}, symmetric, zero diagonal
//   * two candidate automorphisms (cyclic shift inside each half, swap of halves)
//     really are automorphisms, and the group they generate is transitive
//     (orbit of vertex 0 computed by BFS)
//   * red K_K: exhaustive over all vertices (no symmetry used)
//   * blue K_L: branch and bound with a greedy colouring bound, rooted at vertex 0
//     (valid only if the transitivity check passed); also finds a largest blue
//     clique through vertex 0 and re-checks it edge by edge.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <string>
#include <vector>

static const int MAXN = 512;
static const int WD = MAXN / 64;
typedef uint64_t Set[WD];

static int N;
static uint64_t R[MAXN][WD], B[MAXN][WD];
static int nw;

static inline void sset(uint64_t* s, int i) { s[i >> 6] |= 1ULL << (i & 63); }
static inline void sclr(uint64_t* s, int i) { s[i >> 6] &= ~(1ULL << (i & 63)); }
static inline bool stst(const uint64_t* s, int i) { return (s[i >> 6] >> (i & 63)) & 1ULL; }
static inline bool sempty(const uint64_t* s) { for (int i = 0; i < nw; i++) if (s[i]) return false; return true; }
static inline int scount(const uint64_t* s) { int c = 0; for (int i = 0; i < nw; i++) c += __builtin_popcountll(s[i]); return c; }

// ---------- red K_K exhaustive ----------
static bool find_clique_exhaustive(uint64_t (*A)[WD], int k, std::vector<int>& wit) {
  // depth-first over increasing vertex sequences; P = common neighbours with larger index
  std::vector<std::vector<uint64_t>> stack(k + 1, std::vector<uint64_t>(nw));
  std::vector<int> cur;
  // recursive lambda via explicit function
  struct Rec {
    uint64_t (*A)[WD]; int k; std::vector<int>& cur; std::vector<int>& wit;
    std::vector<std::vector<uint64_t>>& st;
    bool go(int depth) {
      if (depth == k) { wit = cur; return true; }
      std::vector<uint64_t>& P = st[depth];
      for (int w = 0; w < nw; w++) {
        uint64_t x = P[w];
        while (x) {
          int v = (w << 6) + __builtin_ctzll(x); x &= x - 1;
          std::vector<uint64_t>& Q = st[depth + 1];
          // Q = P ∩ N(v) ∩ {u > v}
          for (int i = 0; i < nw; i++) Q[i] = P[i] & A[v][i];
          for (int i = 0; i < (v >> 6); i++) Q[i] = 0;
          Q[v >> 6] &= (v & 63) == 63 ? 0ULL : (~0ULL << ((v & 63) + 1));
          cur.push_back(v);
          if (depth + 1 == k || !std::all_of(Q.begin(), Q.end(), [](uint64_t q){return q==0;}))
            if (go(depth + 1)) return true;
          cur.pop_back();
          // restore P for next iteration is unnecessary: P unchanged
        }
      }
      return false;
    }
  } rec{A, k, cur, wit, stack};
  for (int i = 0; i < nw; i++) stack[0][i] = 0;
  for (int v = 0; v < N; v++) sset(stack[0].data(), v);
  return rec.go(0);
}

// ---------- blue clique branch and bound ----------
static long long nodes;
static int best_size;
static std::vector<int> best_clique, cur_clique;
static int target; // stop as soon as a clique of this size is found (0 = find maximum)

static void expand(uint64_t (*A)[WD], const uint64_t* Pin) {
  nodes++;
  // greedy colouring of P in index order: colour classes are independent sets
  std::vector<int> order; std::vector<int> col;
  uint64_t U[WD]; for (int i = 0; i < nw; i++) U[i] = Pin[i];
  int c = 0;
  while (!sempty(U)) {
    c++;
    uint64_t Q[WD]; for (int i = 0; i < nw; i++) Q[i] = U[i];
    while (!sempty(Q)) {
      int v = -1;
      for (int i = 0; i < nw; i++) if (Q[i]) { v = (i << 6) + __builtin_ctzll(Q[i]); break; }
      sclr(U, v); sclr(Q, v);
      for (int i = 0; i < nw; i++) Q[i] &= ~A[v][i];
      order.push_back(v); col.push_back(c);
    }
  }
  uint64_t P[WD]; for (int i = 0; i < nw; i++) P[i] = Pin[i];
  for (int i = (int)order.size() - 1; i >= 0; i--) {
    int bound = (int)cur_clique.size() + col[i];
    if (bound <= best_size) return;
    int v = order[i];
    cur_clique.push_back(v);
    uint64_t NP[WD]; for (int j = 0; j < nw; j++) NP[j] = P[j] & A[v][j];
    if (sempty(NP)) {
      if ((int)cur_clique.size() > best_size) { best_size = cur_clique.size(); best_clique = cur_clique; }
    } else {
      expand(A, NP);
    }
    cur_clique.pop_back();
    if (target && best_size >= target) return;
    sclr(P, v);
  }
}

static bool is_clique(uint64_t (*A)[WD], const std::vector<int>& S) {
  for (size_t i = 0; i < S.size(); i++)
    for (size_t j = i + 1; j < S.size(); j++)
      if (S[i] == S[j] || !stst(A[S[i]], S[j])) return false;
  return true;
}

int main(int argc, char** argv) {
  if (argc < 4) { fprintf(stderr, "usage: %s MATRIX K L [max]\n", argv[0]); return 2; }
  int K = atoi(argv[2]), L = atoi(argv[3]);
  bool want_max = argc > 4;
  std::ifstream in(argv[1]);
  if (!(in >> N) || N <= 0 || N > MAXN) { fprintf(stderr, "bad N\n"); return 2; }
  nw = (N + 63) / 64;
  std::vector<std::string> M(N);
  for (int i = 0; i < N; i++) {
    if (!(in >> M[i]) || (int)M[i].size() != N) { fprintf(stderr, "bad row %d\n", i); return 2; }
    for (char ch : M[i]) if (ch != '0' && ch != '1') { fprintf(stderr, "bad char row %d\n", i); return 2; }
  }
  std::string extra; if (in >> extra) { fprintf(stderr, "trailing data\n"); return 2; }
  for (int i = 0; i < N; i++) {
    if (M[i][i] != '0') { printf("FAIL diagonal %d\n", i); return 1; }
    for (int j = 0; j < N; j++) if (M[i][j] != M[j][i]) { printf("FAIL symmetry %d %d\n", i, j); return 1; }
  }
  for (int i = 0; i < N; i++) {
    std::memset(R[i], 0, sizeof R[i]); std::memset(B[i], 0, sizeof B[i]);
    for (int j = 0; j < N; j++) if (i != j) { if (M[i][j] == '1') sset(R[i], j); else sset(B[i], j); }
  }
  int dmin = N, dmax = 0; long long edges = 0;
  for (int i = 0; i < N; i++) { int d = scount(R[i]); dmin = std::min(dmin, d); dmax = std::max(dmax, d); edges += d; }
  printf("N=%d  red edges=%lld  red degree min=%d max=%d\n", N, edges / 2, dmin, dmax);

  // automorphisms: sigma (shift by 1 inside each half), tau (swap halves)
  bool transitive = false;
  if (N % 2 == 0) {
    int m = N / 2;
    std::vector<int> sg(N), ta(N);
    for (int i = 0; i < N; i++) { sg[i] = i < m ? (i + 1) % m : m + (i - m + 1) % m; ta[i] = i < m ? i + m : i - m; }
    auto is_aut = [&](const std::vector<int>& p) {
      for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) if (M[i][j] != M[p[i]][p[j]]) return false;
      return true;
    };
    bool as = is_aut(sg), at = is_aut(ta);
    std::vector<char> seen(N, 0); std::vector<int> q{0}; seen[0] = 1;
    for (size_t h = 0; h < q.size(); h++) {
      int x = q[h];
      std::vector<int> imgs;
      if (as) imgs.push_back(sg[x]);
      if (at) imgs.push_back(ta[x]);
      for (int y : imgs) if (!seen[y]) { seen[y] = 1; q.push_back(y); }
    }
    printf("sigma automorphism=%d tau automorphism=%d orbit(0)=%zu\n", as, at, q.size());
    transitive = ((int)q.size() == N);
  }

  auto t0 = std::chrono::steady_clock::now();
  std::vector<int> w;
  bool redK = find_clique_exhaustive(R, K, w);
  double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  if (redK) { printf("red K_%d FOUND:", K); for (int v : w) printf(" %d", v); printf("  (valid=%d)\n", is_clique(R, w)); }
  else printf("red K_%d: none (exhaustive, %.2fs)\n", K, dt);

  // red K_{K-1} exists? (tightness, informational)
  w.clear();
  bool redK1 = find_clique_exhaustive(R, K - 1, w);
  printf("red K_%d present=%d\n", K - 1, redK1);

  if (!transitive) { printf("transitivity not established: blue check would need all roots; stopping\n"); return 1; }

  // blue: cliques through vertex 0 only
  t0 = std::chrono::steady_clock::now();
  nodes = 0; cur_clique = {0};
  best_size = want_max ? 1 : L - 1; // decision mode: prune anything that cannot reach L
  best_clique = {0};
  target = want_max ? 0 : L;
  uint64_t P0[WD]; for (int i = 0; i < nw; i++) P0[i] = B[0][i];
  expand(B, P0);
  dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  if (want_max) {
    printf("max blue clique through 0: %d  (%lld nodes, %.1fs) clique:", best_size, nodes, dt);
    for (int v : best_clique) printf(" %d", v);
    printf("  valid=%d\n", is_clique(B, best_clique));
    bool ok = !redK && best_size < L;
    printf("VERDICT: %s\n", ok ? "ACCEPT" : "REJECT");
    return ok ? 0 : 1;
  } else {
    bool blueL = best_size >= L;
    if (blueL) { printf("blue K_%d FOUND:", L); for (int v : best_clique) printf(" %d", v); printf("  valid=%d\n", is_clique(B, best_clique)); }
    else printf("blue K_%d through vertex 0: none (%lld nodes, %.1fs)\n", L, nodes, dt);
    bool ok = !redK && !blueL;
    printf("VERDICT: %s\n", ok ? "ACCEPT" : "REJECT");
    return ok ? 0 : 1;
  }
}
