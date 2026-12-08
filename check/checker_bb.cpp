// Independent C++20 Exact Bitset Branch-and-Bound Ramsey Clique Verifier (Checker 1)
// Author: Alexander Russell (December 2026)
//
// Features:
// - Zero external dependencies (standard C++20 + std::thread).
// - Supports arbitrary k-colorings (k >= 2) and N up to 8192 via templated bitsets.
// - Reads .col (general k-color matrix), .adj (2-color 0/1 matrix), or .g6 (McKay graph6).
// - Full matrix integrity audit: symmetry A[i][j]==A[j][i], zero diagonal A[i][i]==0,
//   strict color alphabet 1..K on all off-diagonal entries.
// - Exact Tomita/BBMC greedy independent-set coloring upper bound on compressed
//   descending-degree induced root subproblems.
// - Default mode: FULL_EXACT (zero symmetry assumptions).
// - Optional mode (--aut <file>): SYMMETRY_AUDITED — exhaustively audits EVERY claimed
//   automorphism generator on ALL N*(N-1)/2 matrix entries before using orbit + stabilizer
//   reduction.
// - Independently verifies every returned witness clique directly on the raw matrix.

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <queue>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace {

template <int W>
struct Bits {
    uint64_t w[W];

    inline void zero() {
        for (int i = 0; i < W; ++i) w[i] = 0ULL;
    }
    inline void set(int idx) {
        w[idx >> 6] |= (1ULL << (idx & 63));
    }
    inline void clear(int idx) {
        w[idx >> 6] &= ~(1ULL << (idx & 63));
    }
    inline bool test(int idx) const {
        return (w[idx >> 6] >> (idx & 63)) & 1ULL;
    }
    inline bool any() const {
        uint64_t acc = 0ULL;
        for (int i = 0; i < W; ++i) acc |= w[i];
        return acc != 0ULL;
    }
    inline int popcount() const {
        int s = 0;
        for (int i = 0; i < W; ++i) s += __builtin_popcountll(w[i]);
        return s;
    }
    inline int first_bit() const {
        for (int i = 0; i < W; ++i) {
            if (w[i]) return (i << 6) + __builtin_ctzll(w[i]);
        }
        return -1;
    }
    inline int first_and_bit(const Bits<W>& other) const {
        for (int i = 0; i < W; ++i) {
            uint64_t x = w[i] & other.w[i];
            if (x) return (i << 6) + __builtin_ctzll(x);
        }
        return -1;
    }
    inline void and_with(const Bits<W>& a, const Bits<W>& b) {
        for (int i = 0; i < W; ++i) w[i] = a.w[i] & b.w[i];
    }
    inline void and_not_inplace(const Bits<W>& b) {
        for (int i = 0; i < W; ++i) w[i] &= ~b.w[i];
    }
};

struct ColorGraph {
    int N = 0;
    int K = 0;
    std::vector<uint8_t> mat; // N * N, diag == 0, off-diag in 1..K

    inline uint8_t at(int i, int j) const {
        return mat[static_cast<size_t>(i) * N + j];
    }
    inline uint8_t& at(int i, int j) {
        return mat[static_cast<size_t>(i) * N + j];
    }
};

static std::string trim(const std::string& s) {
    size_t a = 0;
    while (a < s.size() && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    size_t b = s.size();
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

static bool ends_with(const std::string& s, const std::string& suf) {
    return s.size() >= suf.size() && s.compare(s.size() - suf.size(), suf.size(), suf) == 0;
}

static ColorGraph load_g6(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open .g6 file: " + path);
    std::string line;
    while (std::getline(in, line)) {
        line = trim(line);
        if (!line.empty()) break;
    }
    if (line.empty()) throw std::runtime_error("Empty .g6 file: " + path);
    if (line.rfind(">>graph6<<", 0) == 0) {
        line = line.substr(10);
    }
    size_t pos = 0;
    auto next_byte = [&]() -> int {
        if (pos >= line.size()) throw std::runtime_error("Truncated .g6 header");
        int c = static_cast<unsigned char>(line[pos++]);
        if (c < 63 || c > 126) throw std::runtime_error("Invalid .g6 byte out of [63,126]");
        return c - 63;
    };

    int N = 0;
    int b0 = next_byte();
    if (b0 < 63) {
        N = b0;
    } else {
        int b1 = next_byte();
        if (b1 < 63) {
            int b2 = next_byte();
            int b3 = next_byte();
            N = (b1 << 12) | (b2 << 6) | b3;
        } else {
            int64_t val = 0;
            for (int k = 0; k < 6; ++k) val = (val << 6) | next_byte();
            if (val > 100000) throw std::runtime_error("Unreasonably large N in .g6");
            N = static_cast<int>(val);
        }
    }
    if (N < 1 || N > 8192) {
        throw std::runtime_error("Unsupported N in .g6: " + std::to_string(N));
    }

    int64_t num_pairs = static_cast<int64_t>(N) * (N - 1) / 2;
    size_t expected_chars = static_cast<size_t>((num_pairs + 5) / 6);
    if (line.size() - pos != expected_chars) {
        throw std::runtime_error("Invalid .g6 payload length: expected " +
                                 std::to_string(expected_chars) + " got " +
                                 std::to_string(line.size() - pos));
    }

    ColorGraph g;
    g.N = N;
    g.K = 2;
    g.mat.assign(static_cast<size_t>(N) * N, 0);

    int bit_idx = 0;
    int cur_val = 0;
    auto next_bit = [&]() -> int {
        if (bit_idx == 0) {
            cur_val = next_byte();
            bit_idx = 6;
        }
        --bit_idx;
        return (cur_val >> bit_idx) & 1;
    };

    for (int j = 1; j < N; ++j) {
        for (int i = 0; i < j; ++i) {
            int e = next_bit();
            // Convention: edge (1) = Color 1 (Red / r), non-edge (0) = Color 2 (Blue / s)
            uint8_t col = e ? 1 : 2;
            g.at(i, j) = col;
            g.at(j, i) = col;
        }
    }
    // Strict padding check: remaining bits in last byte must be 0
    while (bit_idx > 0) {
        --bit_idx;
        if ((cur_val >> bit_idx) & 1) {
            throw std::runtime_error("Non-zero padding bit in .g6 file");
        }
    }
    return g;
}

static std::vector<int> parse_row_values(const std::string& line, int expected_N) {
    std::vector<int> vals;
    vals.reserve(expected_N);
    bool has_space = false;
    for (char ch : line) {
        if (std::isspace(static_cast<unsigned char>(ch))) {
            has_space = true;
            break;
        }
    }
    if (!has_space && static_cast<int>(line.size()) == expected_N) {
        for (char ch : line) {
            if (ch < '0' || ch > '9') {
                throw std::runtime_error(std::string("Invalid matrix character: ") + ch);
            }
            vals.push_back(ch - '0');
        }
    } else {
        std::istringstream iss(line);
        std::string tok;
        while (iss >> tok) {
            if (tok.size() == 1 && tok[0] >= '0' && tok[0] <= '9') {
                vals.push_back(tok[0] - '0');
            } else {
                size_t idx = 0;
                int v = std::stoi(tok, &idx);
                if (idx != tok.size()) throw std::runtime_error("Invalid integer token: " + tok);
                vals.push_back(v);
            }
        }
    }
    if (static_cast<int>(vals.size()) != expected_N) {
        throw std::runtime_error("Row length mismatch: expected " + std::to_string(expected_N) +
                                 ", got " + std::to_string(vals.size()));
    }
    return vals;
}

static ColorGraph load_col(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open .col file: " + path);
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(in, line)) {
        line = trim(line);
        if (line.empty() || line[0] == '#') continue;
        lines.push_back(line);
    }
    if (lines.empty()) throw std::runtime_error("Empty .col file: " + path);

    int N = 0, K = 0;
    {
        std::istringstream iss(lines[0]);
        if (!(iss >> N >> K)) {
            throw std::runtime_error("Invalid .col header (expected 'N K'): " + lines[0]);
        }
        std::string extra;
        if (iss >> extra) {
            throw std::runtime_error("Unexpected trailing tokens in .col header: " + lines[0]);
        }
    }
    if (N < 1 || N > 8192) throw std::runtime_error("Unsupported N: " + std::to_string(N));
    if (K < 2 || K > 16) throw std::runtime_error("Unsupported K: " + std::to_string(K));
    if (static_cast<int>(lines.size()) != N + 1) {
        throw std::runtime_error("Expected " + std::to_string(N) + " matrix rows in .col, got " +
                                 std::to_string(static_cast<int>(lines.size()) - 1));
    }

    ColorGraph g;
    g.N = N;
    g.K = K;
    g.mat.assign(static_cast<size_t>(N) * N, 0);
    for (int i = 0; i < N; ++i) {
        auto row = parse_row_values(lines[i + 1], N);
        for (int j = 0; j < N; ++j) {
            if (row[j] < 0 || row[j] > 255) {
                throw std::runtime_error("Matrix entry out of uint8 range at (" +
                                         std::to_string(i) + "," + std::to_string(j) + ")");
            }
            g.at(i, j) = static_cast<uint8_t>(row[j]);
        }
    }
    return g;
}

static ColorGraph load_adj(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open .adj file: " + path);
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(in, line)) {
        line = trim(line);
        if (line.empty() || line[0] == '#') continue;
        lines.push_back(line);
    }
    if (lines.empty()) throw std::runtime_error("Empty .adj file: " + path);

    size_t start_row = 0;
    int N = 0;
    // Check if first line is a single integer header N
    {
        std::istringstream iss(lines[0]);
        int maybe_n = 0;
        std::string extra;
        if ((iss >> maybe_n) && !(iss >> extra) && maybe_n >= 2 &&
            static_cast<int>(lines.size()) == maybe_n + 1) {
            N = maybe_n;
            start_row = 1;
        } else {
            N = static_cast<int>(lines.size());
            start_row = 0;
        }
    }
    if (N < 1 || N > 8192) throw std::runtime_error("Unsupported N in .adj: " + std::to_string(N));

    ColorGraph g;
    g.N = N;
    g.K = 2;
    g.mat.assign(static_cast<size_t>(N) * N, 0);
    for (int i = 0; i < N; ++i) {
        auto row = parse_row_values(lines[start_row + i], N);
        for (int j = 0; j < N; ++j) {
            int v = row[j];
            if (v != 0 && v != 1) {
                throw std::runtime_error("Invalid .adj entry (must be 0 or 1) at (" +
                                         std::to_string(i) + "," + std::to_string(j) + "): " +
                                         std::to_string(v));
            }
            if (i == j) {
                if (v != 0) {
                    throw std::runtime_error("Non-zero diagonal in .adj at (" +
                                             std::to_string(i) + "," + std::to_string(i) + ")");
                }
                g.at(i, j) = 0;
            } else {
                // 1 = Color 1 (Red / r), 0 = Color 2 (Blue / s)
                g.at(i, j) = (v == 1) ? 1 : 2;
            }
        }
    }
    return g;
}

static void audit_matrix(const ColorGraph& g) {
    for (int i = 0; i < g.N; ++i) {
        if (g.at(i, i) != 0) {
            throw std::runtime_error("INTEGRITY_FAILED: non-zero diagonal at (" +
                                     std::to_string(i) + "," + std::to_string(i) + ") = " +
                                     std::to_string(g.at(i, i)));
        }
        for (int j = i + 1; j < g.N; ++j) {
            uint8_t a = g.at(i, j);
            uint8_t b = g.at(j, i);
            if (a != b) {
                throw std::runtime_error("INTEGRITY_FAILED: asymmetry at (" +
                                         std::to_string(i) + "," + std::to_string(j) + "): " +
                                         std::to_string(a) + " != " + std::to_string(b));
            }
            if (a < 1 || a > g.K) {
                throw std::runtime_error("INTEGRITY_FAILED: invalid off-diagonal color at (" +
                                         std::to_string(i) + "," + std::to_string(j) + "): " +
                                         std::to_string(a) + " not in [1," + std::to_string(g.K) + "]");
            }
        }
    }
}

static bool verify_clique_on_raw_matrix(const ColorGraph& g, int color, int target,
                                        const std::vector<int>& clique) {
    if (static_cast<int>(clique.size()) != target) return false;
    for (int i = 0; i < target; ++i) {
        if (clique[i] < 0 || clique[i] >= g.N) return false;
        for (int j = i + 1; j < target; ++j) {
            if (clique[i] == clique[j]) return false;
            if (g.at(clique[i], clique[j]) != color) return false;
            if (g.at(clique[j], clique[i]) != color) return false;
        }
    }
    return true;
}

static std::vector<std::vector<int>> load_and_audit_automorphisms(const ColorGraph& g,
                                                                  const std::string& aut_path,
                                                                  int64_t& audited_pairs) {
    std::ifstream in(aut_path);
    if (!in) throw std::runtime_error("Cannot open .aut file: " + aut_path);
    std::vector<std::vector<int>> gens;
    std::string line;
    while (std::getline(in, line)) {
        line = trim(line);
        if (line.empty() || line[0] == '#') continue;
        std::istringstream iss(line);
        std::vector<int> perm;
        perm.reserve(g.N);
        int x = 0;
        while (iss >> x) perm.push_back(x);
        if (static_cast<int>(perm.size()) != g.N) {
            throw std::runtime_error("AUDIT_FAILED: automorphism length " +
                                     std::to_string(perm.size()) + " != N (" +
                                     std::to_string(g.N) + ")");
        }
        std::vector<uint8_t> seen(g.N, 0);
        for (int i = 0; i < g.N; ++i) {
            if (perm[i] < 0 || perm[i] >= g.N || seen[perm[i]]) {
                throw std::runtime_error("AUDIT_FAILED: generator " +
                                         std::to_string(gens.size()) +
                                         " is not a bijection on [0, N-1]");
            }
            seen[perm[i]] = 1;
        }
        gens.push_back(std::move(perm));
    }
    if (gens.empty()) {
        throw std::runtime_error("AUDIT_FAILED: .aut file contained no generators");
    }

    // Exhaustively audit EVERY generator on ALL N*(N-1)/2 pairs!
    audited_pairs = 0;
    for (size_t gi = 0; gi < gens.size(); ++gi) {
        const auto& p = gens[gi];
        for (int i = 0; i < g.N; ++i) {
            int pi = p[i];
            for (int j = i + 1; j < g.N; ++j) {
                int pj = p[j];
                if (g.at(pi, pj) != g.at(i, j)) {
                    throw std::runtime_error(
                        "AUDIT_FAILED: generator " + std::to_string(gi) +
                        " violates color preservation at (" + std::to_string(i) + "," +
                        std::to_string(j) + ") -> (" + std::to_string(pi) + "," +
                        std::to_string(pj) + "): A=" + std::to_string(g.at(i, j)) +
                        " vs " + std::to_string(g.at(pi, pj)));
                }
            }
        }
        audited_pairs += static_cast<int64_t>(g.N) * (g.N - 1) / 2;
    }
    return gens;
}

template <int W>
struct BBMCSolver {
    int M = 0;
    int max_need = 0;
    std::vector<Bits<W>> adj;
    std::vector<std::vector<int>> ord_buf;
    std::vector<std::vector<int>> ub_buf;
    std::vector<int> cur_clique;
    uint64_t nodes = 0;
    std::atomic<bool>* found_global = nullptr;

    void init(int m, int need, std::atomic<bool>* fg) {
        M = m;
        max_need = need;
        adj.assign(M, Bits<W>{});
        for (int i = 0; i < M; ++i) adj[i].zero();
        int max_depth = std::max(1, need + 1);
        ord_buf.assign(max_depth, std::vector<int>(M, 0));
        ub_buf.assign(max_depth, std::vector<int>(M, 0));
        cur_clique.assign(need + 2, -1);
        nodes = 0;
        found_global = fg;
    }

    bool dfs(const Bits<W>& P, int need, int depth) {
        if (found_global->load(std::memory_order_relaxed)) return false;
        ++nodes;
        if (need == 0) return true;
        if (need == 1) {
            int v = P.first_bit();
            if (v >= 0) {
                cur_clique[depth] = v;
                return true;
            }
            return false;
        }
        if (need == 2) {
            Bits<W> rem = P;
            while (true) {
                int v = rem.first_bit();
                if (v < 0) return false;
                rem.clear(v);
                int u = rem.first_and_bit(adj[v]);
                if (u >= 0) {
                    cur_clique[depth] = v;
                    cur_clique[depth + 1] = u;
                    return true;
                }
            }
        }
        if (P.popcount() < need) return false;

        // Greedy independent-set coloring (classes 1 .. need-1)
        Bits<W> U = P;
        int col = 0;
        while (col < need - 1 && U.any()) {
            ++col;
            Bits<W> Q = U;
            while (true) {
                int v = Q.first_bit();
                if (v < 0) break;
                U.clear(v);
                Q.clear(v);
                Q.and_not_inplace(adj[v]);
            }
        }
        if (!U.any()) return false;

        // Color remaining vertices (classes >= need)
        int* ord = ord_buf[depth].data();
        int* ub = ub_buf[depth].data();
        int ord_len = 0;
        while (U.any()) {
            ++col;
            Bits<W> Q = U;
            while (true) {
                int v = Q.first_bit();
                if (v < 0) break;
                U.clear(v);
                Q.clear(v);
                Q.and_not_inplace(adj[v]);
                ord[ord_len] = v;
                ub[ord_len] = col;
                ++ord_len;
            }
        }

        Bits<W> rem = P;
        for (int i = ord_len - 1; i >= 0; --i) {
            if (ub[i] < need) break;
            if (found_global->load(std::memory_order_relaxed)) return false;
            int v = ord[i];
            rem.clear(v);
            Bits<W> nextP;
            nextP.and_with(rem, adj[v]);
            if (nextP.popcount() < need - 1) continue;
            cur_clique[depth] = v;
            if (dfs(nextP, need - 1, depth + 1)) return true;
        }
        return false;
    }
};

struct SearchTask {
    std::vector<int> fixed;
    std::vector<int> cand;
    int need = 0;
};

template <int W>
static bool solve_task_templated(const ColorGraph& g, int color, const SearchTask& task,
                                 std::atomic<bool>& found_global, uint64_t& out_nodes,
                                 std::vector<int>& out_clique) {
    const int M = static_cast<int>(task.cand.size());
    if (M < task.need) return false;
    if (task.need == 0) {
        out_clique = task.fixed;
        return true;
    }

    // Order candidates by descending degree inside induced subgraph G_color[cand]
    std::vector<int> deg(M, 0);
    for (int i = 0; i < M; ++i) {
        int vi = task.cand[i];
        int d = 0;
        for (int j = 0; j < M; ++j) {
            if (i != j && g.at(vi, task.cand[j]) == color) ++d;
        }
        deg[i] = d;
    }
    std::vector<int> order(M);
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](int a, int b) {
        if (deg[a] != deg[b]) return deg[a] > deg[b];
        return task.cand[a] < task.cand[b];
    });

    std::vector<int> orig_id(M);
    for (int i = 0; i < M; ++i) orig_id[i] = task.cand[order[i]];

    BBMCSolver<W> solver;
    solver.init(M, task.need, &found_global);
    Bits<W> P;
    P.zero();
    for (int i = 0; i < M; ++i) {
        P.set(i);
        int vi = orig_id[i];
        for (int j = i + 1; j < M; ++j) {
            if (g.at(vi, orig_id[j]) == color) {
                solver.adj[i].set(j);
                solver.adj[j].set(i);
            }
        }
    }

    bool ok = solver.dfs(P, task.need, 0);
    out_nodes += solver.nodes;
    if (ok) {
        out_clique = task.fixed;
        for (int d = 0; d < task.need; ++d) {
            out_clique.push_back(orig_id[solver.cur_clique[d]]);
        }
        return true;
    }
    return false;
}

static bool dispatch_task(const ColorGraph& g, int color, const SearchTask& task,
                          std::atomic<bool>& found_global, uint64_t& out_nodes,
                          std::vector<int>& out_clique) {
    int M = static_cast<int>(task.cand.size());
    if (M <= 64)   return solve_task_templated<1>(g, color, task, found_global, out_nodes, out_clique);
    if (M <= 128)  return solve_task_templated<2>(g, color, task, found_global, out_nodes, out_clique);
    if (M <= 256)  return solve_task_templated<4>(g, color, task, found_global, out_nodes, out_clique);
    if (M <= 512)  return solve_task_templated<8>(g, color, task, found_global, out_nodes, out_clique);
    if (M <= 1024) return solve_task_templated<16>(g, color, task, found_global, out_nodes, out_clique);
    if (M <= 2048) return solve_task_templated<32>(g, color, task, found_global, out_nodes, out_clique);
    if (M <= 4096) return solve_task_templated<64>(g, color, task, found_global, out_nodes, out_clique);
    if (M <= 8192) return solve_task_templated<128>(g, color, task, found_global, out_nodes, out_clique);
    throw std::runtime_error("Candidate set size > 8192 unsupported");
}

static std::vector<int> compute_degeneracy_order(const ColorGraph& g, int color) {
    int N = g.N;
    std::vector<int> deg(N, 0);
    std::vector<uint8_t> removed(N, 0);
    for (int i = 0; i < N; ++i) {
        int d = 0;
        for (int j = 0; j < N; ++j) {
            if (g.at(i, j) == color) ++d;
        }
        deg[i] = d;
    }
    std::vector<int> order;
    order.reserve(N);
    for (int step = 0; step < N; ++step) {
        int best = -1;
        int best_deg = N + 1;
        for (int i = 0; i < N; ++i) {
            if (!removed[i] && deg[i] < best_deg) {
                best_deg = deg[i];
                best = i;
            }
        }
        removed[best] = 1;
        order.push_back(best);
        for (int j = 0; j < N; ++j) {
            if (!removed[j] && g.at(best, j) == color) --deg[j];
        }
    }
    return order;
}

static void build_full_tasks(const ColorGraph& g, int color, int target,
                             std::vector<SearchTask>& tasks) {
    auto order = compute_degeneracy_order(g, color);
    std::vector<int> pos(g.N);
    for (int i = 0; i < g.N; ++i) pos[order[i]] = i;

    for (int i = 0; i < g.N; ++i) {
        int r = order[i];
        SearchTask t;
        t.fixed = {r};
        t.need = target - 1;
        for (int j = i + 1; j < g.N; ++j) {
            int u = order[j];
            if (g.at(r, u) == color) t.cand.push_back(u);
        }
        if (static_cast<int>(t.cand.size()) >= t.need) {
            tasks.push_back(std::move(t));
        }
    }
}

static void build_symmetry_audited_tasks(const ColorGraph& g, int color, int target,
                                         const std::vector<std::vector<int>>& gens,
                                         std::vector<SearchTask>& tasks,
                                         int& out_vertex_orbits,
                                         int& out_stab_tasks) {
    int N = g.N;
    // Build inverse generators too so BFS is explicitly bidirectional
    std::vector<std::vector<int>> inv_gens(gens.size(), std::vector<int>(N));
    for (size_t gi = 0; gi < gens.size(); ++gi) {
        for (int i = 0; i < N; ++i) inv_gens[gi][gens[gi][i]] = i;
    }

    std::vector<int> orbit_id(N, -1);
    std::vector<int> orbit_rep;
    for (int v = 0; v < N; ++v) {
        if (orbit_id[v] != -1) continue;
        int oid = static_cast<int>(orbit_rep.size());
        orbit_rep.push_back(v);
        std::queue<int> q;
        orbit_id[v] = oid;
        q.push(v);
        while (!q.empty()) {
            int x = q.front();
            q.pop();
            for (size_t gi = 0; gi < gens.size(); ++gi) {
                int y1 = gens[gi][x];
                if (orbit_id[y1] == -1) {
                    orbit_id[y1] = oid;
                    q.push(y1);
                }
                int y2 = inv_gens[gi][x];
                if (orbit_id[y2] == -1) {
                    orbit_id[y2] = oid;
                    q.push(y2);
                }
            }
        }
    }
    out_vertex_orbits = static_cast<int>(orbit_rep.size());
    out_stab_tasks = 0;

    for (int a = 0; a < out_vertex_orbits; ++a) {
        int ra = orbit_rep[a];
        std::vector<int> Ua;
        std::vector<uint8_t> in_Ua(N, 0);
        for (int v = 0; v < N; ++v) {
            if (g.at(ra, v) == color && orbit_id[v] >= a) {
                Ua.push_back(v);
                in_Ua[v] = 1;
            }
        }
        if (static_cast<int>(Ua.size()) < target - 1) continue;

        // Collect generators that fix ra (automatically subgroup of Stab_Gamma(ra))
        std::vector<size_t> stab_idx;
        for (size_t gi = 0; gi < gens.size(); ++gi) {
            if (gens[gi][ra] == ra) {
                stab_idx.push_back(gi);
            }
        }

        if (stab_idx.empty() || target <= 2) {
            SearchTask t;
            t.fixed = {ra};
            t.cand = std::move(Ua);
            t.need = target - 1;
            tasks.push_back(std::move(t));
            ++out_stab_tasks;
        } else {
            // Defensive verification that every stab generator preserves Ua
            for (size_t gi : stab_idx) {
                for (int u : Ua) {
                    if (!in_Ua[gens[gi][u]] || !in_Ua[inv_gens[gi][u]]) {
                        throw std::runtime_error("INTERNAL_AUDIT_ERROR: stabilizer does not preserve Ua");
                    }
                }
            }
            // Compute stab_gens orbits on Ua
            std::vector<int> stab_oid(N, -1);
            std::vector<int> stab_rep;
            for (int u : Ua) {
                if (stab_oid[u] != -1) continue;
                int sid = static_cast<int>(stab_rep.size());
                stab_rep.push_back(u);
                std::queue<int> q;
                stab_oid[u] = sid;
                q.push(u);
                while (!q.empty()) {
                    int x = q.front();
                    q.pop();
                    for (size_t gi : stab_idx) {
                        int y1 = gens[gi][x];
                        if (stab_oid[y1] == -1) {
                            stab_oid[y1] = sid;
                            q.push(y1);
                        }
                        int y2 = inv_gens[gi][x];
                        if (stab_oid[y2] == -1) {
                            stab_oid[y2] = sid;
                            q.push(y2);
                        }
                    }
                }
            }
            for (size_t b = 0; b < stab_rep.size(); ++b) {
                int ub = stab_rep[b];
                SearchTask t;
                t.fixed = {ra, ub};
                t.need = target - 2;
                for (int w : Ua) {
                    if (g.at(ub, w) == color && stab_oid[w] >= static_cast<int>(b)) {
                        t.cand.push_back(w);
                    }
                }
                if (static_cast<int>(t.cand.size()) >= t.need) {
                    tasks.push_back(std::move(t));
                    ++out_stab_tasks;
                }
            }
        }
    }
}

static void print_usage(const char* argv0) {
    std::cerr << "Usage: " << argv0
              << " <witness.(col|adj|g6)> --color <c> --target <k>"
              << " [--aut <file.aut>] [--split <m> --core-free <q> [--core-aut <file.aut>]]"
              << " [--threads <T>] [--format col|adj|g6]\n";
}

// Exhaustively enumerate all cliques in B = [split_m, N) of size up to target.
// If any clique reaches size == target, stores it in found_k and returns true immediately.
// Every clique with size in [s_min, target - 1] is appended to out_cliques.
static bool enumerate_b_cliques(const ColorGraph& g, int color, int split_m, int target, int s_min,
                                const std::vector<int>& cur, const std::vector<int>& cand,
                                std::vector<std::vector<int>>& out_cliques,
                                uint64_t& total_b_cliques, std::vector<int>& found_k) {
    int sz = static_cast<int>(cur.size());
    if (sz > 0) {
        ++total_b_cliques;
        if (sz == target) {
            found_k = cur;
            return true;
        }
        if (sz >= s_min) {
            out_cliques.push_back(cur);
        }
    }
    if (sz >= target) return false;
    std::vector<int> next_cur = cur;
    next_cur.push_back(-1);
    for (size_t i = 0; i < cand.size(); ++i) {
        int v = cand[i];
        next_cur.back() = v;
        std::vector<int> next_cand;
        for (size_t j = i + 1; j < cand.size(); ++j) {
            if (g.at(v, cand[j]) == color) next_cand.push_back(cand[j]);
        }
        if (enumerate_b_cliques(g, color, split_m, target, s_min, next_cur, next_cand,
                                out_cliques, total_b_cliques, found_k)) {
            return true;
        }
    }
    return false;
}

static bool run_tasks_parallel(const ColorGraph& g, int color, std::vector<SearchTask>& tasks,
                               int threads, uint64_t& out_nodes, std::vector<int>& out_witness) {
    if (tasks.empty()) return false;
    std::sort(tasks.begin(), tasks.end(), [](const SearchTask& a, const SearchTask& b) {
        return a.cand.size() > b.cand.size();
    });

    std::atomic<bool> found_global{false};
    std::atomic<size_t> next_idx{0};
    std::mutex res_mu;
    int actual_threads = std::min(threads, std::max(1, static_cast<int>(tasks.size())));
    std::vector<uint64_t> thread_nodes(actual_threads, 0);

    auto worker = [&](int tid) {
        uint64_t local_nodes = 0;
        std::vector<int> local_clique;
        while (!found_global.load(std::memory_order_relaxed)) {
            size_t idx = next_idx.fetch_add(1, std::memory_order_relaxed);
            if (idx >= tasks.size()) break;
            local_clique.clear();
            if (dispatch_task(g, color, tasks[idx], found_global, local_nodes, local_clique)) {
                std::lock_guard<std::mutex> lk(res_mu);
                if (!found_global.load(std::memory_order_relaxed)) {
                    found_global.store(true, std::memory_order_relaxed);
                    out_witness = local_clique;
                }
                break;
            }
        }
        thread_nodes[tid] = local_nodes;
    };

    if (actual_threads == 1) {
        worker(0);
    } else {
        std::vector<std::thread> pool;
        pool.reserve(actual_threads);
        for (int t = 0; t < actual_threads; ++t) pool.emplace_back(worker, t);
        for (auto& th : pool) th.join();
    }

    for (uint64_t n : thread_nodes) out_nodes += n;
    return found_global.load();
}

static bool solve_graph_exact(const ColorGraph& g, int color, int target,
                              const std::string& aut_path, int threads,
                              uint64_t& out_nodes, std::vector<int>& out_witness,
                              int& out_gens, int64_t& out_audited_pairs,
                              int& out_orbits, size_t& out_tasks) {
    out_gens = 0;
    out_audited_pairs = 0;
    out_orbits = g.N;
    out_tasks = 0;

    if (target == 1) {
        out_nodes += 1;
        if (g.N >= 1) {
            out_witness = {0};
            return true;
        }
        return false;
    }
    if (target == 2) {
        out_nodes += 1;
        for (int i = 0; i < g.N; ++i) {
            for (int j = i + 1; j < g.N; ++j) {
                if (g.at(i, j) == color) {
                    out_witness = {i, j};
                    return true;
                }
            }
        }
        return false;
    }

    std::vector<SearchTask> tasks;
    if (!aut_path.empty()) {
        auto gens = load_and_audit_automorphisms(g, aut_path, out_audited_pairs);
        out_gens = static_cast<int>(gens.size());
        int stab_tasks = 0;
        build_symmetry_audited_tasks(g, color, target, gens, tasks, out_orbits, stab_tasks);
    } else {
        build_full_tasks(g, color, target, tasks);
    }
    out_tasks = tasks.size();
    return run_tasks_parallel(g, color, tasks, threads, out_nodes, out_witness);
}

} // namespace

int main(int argc, char** argv) {
    try {
        if (argc < 2) {
            print_usage(argv[0]);
            return 2;
        }
        std::string path = argv[1];
        std::string aut_path;
        std::string core_aut_path;
        std::string fmt;
        int color = -1;
        int target = -1;
        int split_m = -1;
        int core_free = -1;
        int threads = static_cast<int>(std::thread::hardware_concurrency());
        if (threads <= 0) threads = 4;

        for (int i = 2; i < argc; ++i) {
            std::string arg = argv[i];
            if (arg == "--color" && i + 1 < argc) {
                color = std::stoi(argv[++i]);
            } else if (arg == "--target" && i + 1 < argc) {
                target = std::stoi(argv[++i]);
            } else if (arg == "--aut" && i + 1 < argc) {
                aut_path = argv[++i];
            } else if (arg == "--split" && i + 1 < argc) {
                split_m = std::stoi(argv[++i]);
            } else if (arg == "--core-free" && i + 1 < argc) {
                core_free = std::stoi(argv[++i]);
            } else if (arg == "--core-aut" && i + 1 < argc) {
                core_aut_path = argv[++i];
            } else if (arg == "--threads" && i + 1 < argc) {
                threads = std::max(1, std::stoi(argv[++i]));
            } else if (arg == "--format" && i + 1 < argc) {
                fmt = argv[++i];
            } else {
                print_usage(argv[0]);
                return 2;
            }
        }

        if (color < 1 || target < 1) {
            std::cerr << "ERROR: --color (>=1) and --target (>=1) are required\n";
            return 2;
        }
        if ((split_m != -1) != (core_free != -1)) {
            std::cerr << "ERROR: --split and --core-free must be specified together\n";
            return 2;
        }
        if (split_m != -1 && !aut_path.empty()) {
            std::cerr << "ERROR: cannot combine --aut with --split (use --core-aut for core)\n";
            return 2;
        }

        auto t0 = std::chrono::steady_clock::now();

        if (fmt.empty()) {
            if (ends_with(path, ".g6")) fmt = "g6";
            else if (ends_with(path, ".adj") || ends_with(path, ".mat")) fmt = "adj";
            else fmt = "col";
        }

        ColorGraph g;
        if (fmt == "g6") g = load_g6(path);
        else if (fmt == "adj") g = load_adj(path);
        else if (fmt == "col") g = load_col(path);
        else throw std::runtime_error("Unknown format: " + fmt);

        audit_matrix(g);

        if (color > g.K) {
            throw std::runtime_error("Requested color " + std::to_string(color) +
                                     " exceeds graph K=" + std::to_string(g.K));
        }

        std::string mode = "FULL_EXACT";
        int64_t audited_pairs = 0;
        int num_gens = 0;
        int vertex_orbits = g.N;
        size_t total_tasks = 0;
        bool found = false;
        std::vector<int> witness;
        uint64_t total_nodes = 0;
        uint64_t b_cliques_total = 0;
        size_t b_cliques_checked = 0;

        if (split_m != -1) {
            if (split_m < 1 || split_m >= g.N) {
                throw std::runtime_error("Invalid --split " + std::to_string(split_m) +
                                         " for N=" + std::to_string(g.N));
            }
            if (core_free < 2 || core_free > target) {
                throw std::runtime_error("Invalid --core-free " + std::to_string(core_free) +
                                         " (must be in [2, target])");
            }
            mode = core_aut_path.empty() ? "PARTITION_EXACT" : "PARTITION_CORE_SYMMETRY_AUDITED";

            // Step 1: Extract induced core A = [0, split_m) and prove it is K_{core_free}-free
            ColorGraph core_g;
            core_g.N = split_m;
            core_g.K = g.K;
            core_g.mat.assign(static_cast<size_t>(split_m) * split_m, 0);
            for (int i = 0; i < split_m; ++i) {
                for (int j = 0; j < split_m; ++j) {
                    core_g.at(i, j) = g.at(i, j);
                }
            }

            std::vector<int> core_wit;
            size_t core_tasks = 0;
            bool core_has_q = solve_graph_exact(core_g, color, core_free, core_aut_path, threads,
                                                total_nodes, core_wit, num_gens, audited_pairs,
                                                vertex_orbits, core_tasks);
            total_tasks += core_tasks;
            if (core_has_q) {
                std::sort(core_wit.begin(), core_wit.end());
                if (!verify_clique_on_raw_matrix(g, color, core_free, core_wit)) {
                    throw std::runtime_error("INTERNAL_ERROR: core witness failed raw check");
                }
                if (core_free == target) {
                    found = true;
                    witness = std::move(core_wit);
                } else {
                    std::ostringstream oss;
                    oss << "PARTITION_CORE_BOUND_FAILED: core [0," << split_m << ") contains K_"
                        << core_free << ": ";
                    for (size_t i = 0; i < core_wit.size(); ++i) {
                        if (i) oss << ",";
                        oss << core_wit[i];
                    }
                    throw std::runtime_error(oss.str());
                }
            }

            // Step 2: Exhaustively enumerate ALL cliques in B = [split_m, N)
            if (!found) {
                int s_min = target - core_free + 1;
                std::vector<int> all_b;
                all_b.reserve(g.N - split_m);
                for (int v = split_m; v < g.N; ++v) all_b.push_back(v);

                std::vector<std::vector<int>> b_cliques;
                std::vector<int> found_in_b;
                if (enumerate_b_cliques(g, color, split_m, target, s_min, {}, all_b,
                                        b_cliques, b_cliques_total, found_in_b)) {
                    found = true;
                    witness = std::move(found_in_b);
                } else {
                    b_cliques_checked = b_cliques.size();
                    std::vector<SearchTask> ext_tasks;
                    ext_tasks.reserve(b_cliques.size());
                    for (auto& kb : b_cliques) {
                        SearchTask t;
                        t.need = target - static_cast<int>(kb.size());
                        for (int a = 0; a < split_m; ++a) {
                            bool ok = true;
                            for (int u : kb) {
                                if (g.at(a, u) != color) {
                                    ok = false;
                                    break;
                                }
                            }
                            if (ok) t.cand.push_back(a);
                        }
                        if (static_cast<int>(t.cand.size()) >= t.need) {
                            t.fixed = std::move(kb);
                            ext_tasks.push_back(std::move(t));
                        }
                    }
                    total_tasks += ext_tasks.size();
                    found = run_tasks_parallel(g, color, ext_tasks, threads, total_nodes, witness);
                }
            }
        } else {
            mode = aut_path.empty() ? "FULL_EXACT" : "SYMMETRY_AUDITED";
            found = solve_graph_exact(g, color, target, aut_path, threads, total_nodes, witness,
                                      num_gens, audited_pairs, vertex_orbits, total_tasks);
        }

        if (found) {
            std::sort(witness.begin(), witness.end());
            if (!verify_clique_on_raw_matrix(g, color, target, witness)) {
                std::cerr << "INTERNAL_ERROR: returned witness failed raw matrix verification!\n";
                return 3;
            }
        }

        auto t1 = std::chrono::steady_clock::now();
        double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

        std::cout << "ENGINE=checker_bb\n";
        std::cout << "STATUS=" << (found ? "FOUND" : "FREE") << "\n";
        std::cout << "N=" << g.N << "\n";
        std::cout << "K=" << g.K << "\n";
        std::cout << "COLOR=" << color << "\n";
        std::cout << "TARGET=" << target << "\n";
        std::cout << "MODE=" << mode << "\n";
        if (split_m != -1) {
            std::cout << "SPLIT_M=" << split_m << "\n";
            std::cout << "CORE_FREE=" << core_free << "\n";
            std::cout << "B_CLIQUES_TOTAL=" << b_cliques_total << "\n";
            std::cout << "B_CLIQUES_CHECKED=" << b_cliques_checked << "\n";
        }
        std::cout << "AUT_GENS=" << num_gens << "\n";
        std::cout << "AUT_AUDITED_PAIRS=" << audited_pairs << "\n";
        std::cout << "VERTEX_ORBITS=" << vertex_orbits << "\n";
        std::cout << "TASKS=" << total_tasks << "\n";
        std::cout << "THREADS=" << threads << "\n";
        std::cout << "NODES=" << total_nodes << "\n";
        std::cout << std::fixed << std::setprecision(3) << "TIME_MS=" << ms << "\n";
        if (found) {
            std::cout << "WITNESS=";
            for (size_t i = 0; i < witness.size(); ++i) {
                if (i) std::cout << ",";
                std::cout << witness[i];
            }
            std::cout << "\n";
        }
        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "ERROR: " << ex.what() << "\n";
        return 1;
    }
}
