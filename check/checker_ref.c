/*
 * Independent C99 Reference Ramsey Clique Verifier (Checker 2)
 * Author: Alexander Russell (December 2026)
 *
 * Intentionally written from scratch in pure C99 with ZERO shared code and ZERO
 * heuristic optimizations (no greedy coloring, no vertex reordering, no subproblem
 * compression) so no algorithmic bug can ever be shared with Checker 1 (checker_bb.cpp).
 *
 * Algorithm: Textbook bitset intersection backtracking with cardinality check only.
 * Supports .col, .adj, and .g6 inputs, N up to 8192, K in [2, 16], POSIX pthreads,
 * full matrix integrity check, and optional exhaustive-matrix-audited vertex-orbit mode.
 */

#include <ctype.h>
#include <pthread.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAX_N 8192
#define MAX_K 16

typedef struct {
    int N;
    int K;
    uint8_t *mat; /* N * N, diag == 0, off-diag in 1..K */
} Graph;

static double now_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec / 1e6;
}

static void die(const char *msg) {
    fprintf(stderr, "ERROR: %s\n", msg);
    exit(1);
}

static int ends_with(const char *s, const char *suf) {
    size_t ls = strlen(s), lf = strlen(suf);
    return ls >= lf && strcmp(s + ls - lf, suf) == 0;
}

static char *read_whole_file(const char *path, size_t *out_len) {
    FILE *fp = fopen(path, "rb");
    if (!fp) die("Cannot open input file");
    if (fseek(fp, 0, SEEK_END) != 0) die("fseek failed");
    long sz = ftell(fp);
    if (sz < 0) die("ftell failed");
    rewind(fp);
    char *buf = (char *)malloc((size_t)sz + 2);
    if (!buf) die("Out of memory reading file");
    size_t nr = fread(buf, 1, (size_t)sz, fp);
    fclose(fp);
    buf[nr] = '\0';
    if (out_len) *out_len = nr;
    return buf;
}

static char *trim_inplace(char *s) {
    while (*s && isspace((unsigned char)*s)) s++;
    size_t n = strlen(s);
    while (n > 0 && isspace((unsigned char)s[n - 1])) s[--n] = '\0';
    return s;
}

static Graph load_g6(const char *path) {
    size_t len = 0;
    char *raw = read_whole_file(path, &len);
    char *line = NULL;
    char *p = raw;
    while (*p) {
        char *eol = strchr(p, '\n');
        if (eol) *eol = '\0';
        char *t = trim_inplace(p);
        if (*t) {
            line = t;
            break;
        }
        if (!eol) break;
        p = eol + 1;
    }
    if (!line) die("Empty .g6 file");
    if (strncmp(line, ">>graph6<<", 10) == 0) line += 10;

    size_t slen = strlen(line);
    size_t pos = 0;
    if (pos >= slen) die("Truncated .g6 header");

    int b0 = (unsigned char)line[pos++] - 63;
    if (b0 < 0 || b0 > 63) die("Invalid .g6 header byte");
    int N = 0;
    if (b0 < 63) {
        N = b0;
    } else {
        if (pos >= slen) die("Truncated .g6 extended header");
        int b1 = (unsigned char)line[pos++] - 63;
        if (b1 < 0 || b1 > 63) die("Invalid .g6 header byte");
        if (b1 < 63) {
            if (pos + 2 > slen) die("Truncated .g6 3-byte header");
            int b2 = (unsigned char)line[pos++] - 63;
            int b3 = (unsigned char)line[pos++] - 63;
            if (b2 < 0 || b2 > 63 || b3 < 0 || b3 > 63) die("Invalid .g6 header byte");
            N = (b1 << 12) | (b2 << 6) | b3;
        } else {
            if (pos + 6 > slen) die("Truncated .g6 6-byte header");
            int64_t val = 0;
            for (int k = 0; k < 6; ++k) {
                int bk = (unsigned char)line[pos++] - 63;
                if (bk < 0 || bk > 63) die("Invalid .g6 header byte");
                val = (val << 6) | bk;
            }
            if (val > MAX_N) die("N exceeds MAX_N in .g6");
            N = (int)val;
        }
    }
    if (N < 1 || N > MAX_N) die("Unsupported N in .g6");

    int64_t pairs = (int64_t)N * (N - 1) / 2;
    size_t expected = (size_t)((pairs + 5) / 6);
    if (slen - pos != expected) die("Invalid .g6 payload length");

    Graph g;
    g.N = N;
    g.K = 2;
    g.mat = (uint8_t *)calloc((size_t)N * (size_t)N, 1);
    if (!g.mat) die("Out of memory allocating matrix");

    int bit_idx = 0;
    int cur_val = 0;
    for (int j = 1; j < N; ++j) {
        for (int i = 0; i < j; ++i) {
            if (bit_idx == 0) {
                int c = (unsigned char)line[pos++];
                if (c < 63 || c > 126) die("Invalid .g6 data byte");
                cur_val = c - 63;
                bit_idx = 6;
            }
            bit_idx--;
            int e = (cur_val >> bit_idx) & 1;
            uint8_t col = e ? 1 : 2;
            g.mat[(size_t)i * N + j] = col;
            g.mat[(size_t)j * N + i] = col;
        }
    }
    while (bit_idx > 0) {
        bit_idx--;
        if ((cur_val >> bit_idx) & 1) die("Non-zero padding bit in .g6");
    }

    free(raw);
    return g;
}

static void parse_row(const char *line, int N, uint8_t *dst) {
    int has_space = 0;
    for (const char *p = line; *p; ++p) {
        if (isspace((unsigned char)*p)) {
            has_space = 1;
            break;
        }
    }
    if (!has_space && (int)strlen(line) == N) {
        for (int j = 0; j < N; ++j) {
            if (line[j] < '0' || line[j] > '9') die("Invalid character in matrix row");
            dst[j] = (uint8_t)(line[j] - '0');
        }
        return;
    }
    const char *p = line;
    int count = 0;
    while (*p) {
        while (*p && isspace((unsigned char)*p)) p++;
        if (!*p) break;
        char *endp = NULL;
        long v = strtol(p, &endp, 10);
        if (endp == p || (*endp && !isspace((unsigned char)*endp))) die("Invalid integer in matrix row");
        if (v < 0 || v > 255) die("Matrix entry out of range");
        if (count >= N) die("Row has too many entries");
        dst[count++] = (uint8_t)v;
        p = endp;
    }
    if (count != N) die("Row length mismatch");
}

static char **collect_lines(char *raw, int *out_nlines) {
    int cap = 128;
    int n = 0;
    char **lines = (char **)malloc((size_t)cap * sizeof(char *));
    if (!lines) die("Out of memory");
    char *p = raw;
    while (*p) {
        char *eol = strchr(p, '\n');
        if (eol) *eol = '\0';
        char *t = trim_inplace(p);
        if (*t && t[0] != '#') {
            if (n == cap) {
                cap *= 2;
                lines = (char **)realloc(lines, (size_t)cap * sizeof(char *));
                if (!lines) die("Out of memory");
            }
            lines[n++] = t;
        }
        if (!eol) break;
        p = eol + 1;
    }
    *out_nlines = n;
    return lines;
}

static Graph load_col(const char *path) {
    char *raw = read_whole_file(path, NULL);
    int nlines = 0;
    char **lines = collect_lines(raw, &nlines);
    if (nlines < 2) die("Empty or truncated .col file");
    int N = 0, K = 0;
    char extra[16];
    if (sscanf(lines[0], "%d %d %15s", &N, &K, extra) != 2) die("Invalid .col header");
    if (N < 1 || N > MAX_N) die("Unsupported N in .col");
    if (K < 2 || K > MAX_K) die("Unsupported K in .col");
    if (nlines != N + 1) die("Row count mismatch in .col");

    Graph g;
    g.N = N;
    g.K = K;
    g.mat = (uint8_t *)calloc((size_t)N * (size_t)N, 1);
    if (!g.mat) die("Out of memory");
    for (int i = 0; i < N; ++i) {
        parse_row(lines[i + 1], N, g.mat + (size_t)i * N);
    }
    free(lines);
    free(raw);
    return g;
}

static Graph load_adj(const char *path) {
    char *raw = read_whole_file(path, NULL);
    int nlines = 0;
    char **lines = collect_lines(raw, &nlines);
    if (nlines < 2) die("Empty or truncated .adj file");

    int N = 0, start = 0;
    int maybe_n = 0;
    char extra[16];
    if (sscanf(lines[0], "%d %15s", &maybe_n, extra) == 1 && maybe_n >= 2 && nlines == maybe_n + 1) {
        N = maybe_n;
        start = 1;
    } else {
        N = nlines;
        start = 0;
    }
    if (N < 1 || N > MAX_N) die("Unsupported N in .adj");

    Graph g;
    g.N = N;
    g.K = 2;
    g.mat = (uint8_t *)calloc((size_t)N * (size_t)N, 1);
    if (!g.mat) die("Out of memory");
    uint8_t *tmp = (uint8_t *)malloc((size_t)N);
    if (!tmp) die("Out of memory");
    for (int i = 0; i < N; ++i) {
        parse_row(lines[start + i], N, tmp);
        for (int j = 0; j < N; ++j) {
            if (tmp[j] != 0 && tmp[j] != 1) die("Invalid .adj entry (must be 0 or 1)");
            if (i == j) {
                if (tmp[j] != 0) die("Non-zero diagonal in .adj");
                g.mat[(size_t)i * N + j] = 0;
            } else {
                g.mat[(size_t)i * N + j] = tmp[j] ? 1 : 2;
            }
        }
    }
    free(tmp);
    free(lines);
    free(raw);
    return g;
}

static void audit_matrix(const Graph *g) {
    int N = g->N, K = g->K;
    for (int i = 0; i < N; ++i) {
        if (g->mat[(size_t)i * N + i] != 0) {
            fprintf(stderr, "ERROR: INTEGRITY_FAILED non-zero diagonal at (%d,%d)\n", i, i);
            exit(1);
        }
        for (int j = i + 1; j < N; ++j) {
            uint8_t a = g->mat[(size_t)i * N + j];
            uint8_t b = g->mat[(size_t)j * N + i];
            if (a != b) {
                fprintf(stderr, "ERROR: INTEGRITY_FAILED asymmetry at (%d,%d): %u != %u\n", i, j, a, b);
                exit(1);
            }
            if (a < 1 || a > K) {
                fprintf(stderr, "ERROR: INTEGRITY_FAILED invalid color %u at (%d,%d)\n", a, i, j);
                exit(1);
            }
        }
    }
}

static int verify_clique_raw(const Graph *g, int color, int target, const int *clq) {
    int N = g->N;
    for (int i = 0; i < target; ++i) {
        if (clq[i] < 0 || clq[i] >= N) return 0;
        for (int j = i + 1; j < target; ++j) {
            if (clq[i] == clq[j]) return 0;
            if (g->mat[(size_t)clq[i] * N + clq[j]] != color) return 0;
            if (g->mat[(size_t)clq[j] * N + clq[i]] != color) return 0;
        }
    }
    return 1;
}

static int **load_and_audit_aut(const Graph *g, const char *aut_path, int *out_ngens, int64_t *out_pairs) {
    char *raw = read_whole_file(aut_path, NULL);
    int nlines = 0;
    char **lines = collect_lines(raw, &nlines);
    if (nlines < 1) die("AUDIT_FAILED: empty .aut file");

    int N = g->N;
    int **gens = (int **)malloc((size_t)nlines * sizeof(int *));
    uint8_t *seen = (uint8_t *)malloc((size_t)N);
    if (!gens || !seen) die("Out of memory");

    for (int gi = 0; gi < nlines; ++gi) {
        gens[gi] = (int *)malloc((size_t)N * sizeof(int));
        if (!gens[gi]) die("Out of memory");
        memset(seen, 0, (size_t)N);
        const char *p = lines[gi];
        int cnt = 0;
        while (*p) {
            while (*p && isspace((unsigned char)*p)) p++;
            if (!*p) break;
            char *endp = NULL;
            long v = strtol(p, &endp, 10);
            if (endp == p || (*endp && !isspace((unsigned char)*endp))) die("AUDIT_FAILED: bad int in .aut");
            if (cnt >= N) die("AUDIT_FAILED: generator longer than N");
            if (v < 0 || v >= N || seen[v]) die("AUDIT_FAILED: generator is not a bijection");
            seen[v] = 1;
            gens[gi][cnt++] = (int)v;
            p = endp;
        }
        if (cnt != N) die("AUDIT_FAILED: generator length != N");
    }

    int64_t pairs = 0;
    for (int gi = 0; gi < nlines; ++gi) {
        const int *perm = gens[gi];
        for (int i = 0; i < N; ++i) {
            int pi = perm[i];
            for (int j = i + 1; j < N; ++j) {
                int pj = perm[j];
                if (g->mat[(size_t)pi * N + pj] != g->mat[(size_t)i * N + j]) {
                    fprintf(stderr,
                            "ERROR: AUDIT_FAILED generator %d fails at (%d,%d)->(%d,%d)\n",
                            gi, i, j, pi, pj);
                    exit(1);
                }
            }
        }
        pairs += (int64_t)N * (N - 1) / 2;
    }

    free(seen);
    free(lines);
    free(raw);
    *out_ngens = nlines;
    *out_pairs = pairs;
    return gens;
}

/* Dead-simple textbook bitset backtracking (zero coloring, zero reordering) */
static int naive_dfs(const uint64_t *adj, int W, const uint64_t *cand, int cand_pop,
                     int need, int *cur_clique, int depth,
                     uint64_t *scratch, uint64_t *nodes, atomic_int *found_flag) {
    if (atomic_load_explicit(found_flag, memory_order_relaxed)) return 0;
    (*nodes)++;
    if (need == 0) return 1;
    if (cand_pop < need) return 0;
    if (need == 1) {
        for (int w = 0; w < W; ++w) {
            if (cand[w]) {
                cur_clique[depth] = (w << 6) + __builtin_ctzll(cand[w]);
                return 1;
            }
        }
        return 0;
    }

    uint64_t *rem = scratch + (size_t)depth * 2 * W;
    uint64_t *nxt = rem + W;
    memcpy(rem, cand, (size_t)W * sizeof(uint64_t));
    int rem_pop = cand_pop;

    for (int w = 0; w < W; ++w) {
        while (rem[w]) {
            if (rem_pop < need) return 0;
            if (atomic_load_explicit(found_flag, memory_order_relaxed)) return 0;
            int bit = __builtin_ctzll(rem[w]);
            int v = (w << 6) + bit;
            rem[w] &= rem[w] - 1ULL;
            rem_pop--;

            const uint64_t *av = adj + (size_t)v * W;
            int nxt_pop = 0;
            for (int k = w; k < W; ++k) {
                uint64_t x = rem[k] & av[k];
                nxt[k] = x;
                nxt_pop += __builtin_popcountll(x);
            }
            for (int k = 0; k < w; ++k) nxt[k] = 0ULL;

            if (nxt_pop >= need - 1) {
                cur_clique[depth] = v;
                if (naive_dfs(adj, W, nxt, nxt_pop, need - 1, cur_clique, depth + 1,
                              scratch, nodes, found_flag)) {
                    return 1;
                }
            }
        }
    }
    return 0;
}

#define MAX_FIXED 64

typedef struct {
    int fixed[MAX_FIXED];
    int nfixed;
    int need;
    uint64_t *cand; /* length W */
    int cand_pop;
} RootTask;

typedef struct {
    const uint64_t *adj;
    int W;
    int target;
    const RootTask *tasks;
    int ntasks;
    atomic_int *next_task;
    atomic_int *found_flag;
    pthread_mutex_t *mu;
    int *out_witness;
    uint64_t nodes;
} WorkerCtx;

static void *worker_main(void *arg) {
    WorkerCtx *ctx = (WorkerCtx *)arg;
    int target = ctx->target;
    int W = ctx->W;
    uint64_t *scratch = (uint64_t *)malloc((size_t)(target + 4) * 2 * (size_t)W * sizeof(uint64_t));
    int *clq = (int *)malloc((size_t)(target + 4) * sizeof(int));
    if (!scratch || !clq) die("Out of memory in worker");
    uint64_t local_nodes = 0;

    while (!atomic_load_explicit(ctx->found_flag, memory_order_relaxed)) {
        int idx = atomic_fetch_add_explicit(ctx->next_task, 1, memory_order_relaxed);
        if (idx >= ctx->ntasks) break;
        const RootTask *t = &ctx->tasks[idx];
        for (int i = 0; i < t->nfixed; ++i) clq[i] = t->fixed[i];
        if (naive_dfs(ctx->adj, W, t->cand, t->cand_pop, t->need, clq, t->nfixed,
                      scratch, &local_nodes, ctx->found_flag)) {
            pthread_mutex_lock(ctx->mu);
            if (!atomic_load_explicit(ctx->found_flag, memory_order_relaxed)) {
                memcpy(ctx->out_witness, clq, (size_t)target * sizeof(int));
                atomic_store_explicit(ctx->found_flag, 1, memory_order_relaxed);
            }
            pthread_mutex_unlock(ctx->mu);
            break;
        }
    }

    ctx->nodes = local_nodes;
    free(clq);
    free(scratch);
    return NULL;
}

static int cmp_int(const void *a, const void *b) {
    int x = *(const int *)a, y = *(const int *)b;
    return (x > y) - (x < y);
}

static int run_tasks_ref(const uint64_t *adj, int W, int target,
                         const RootTask *tasks, int ntasks, int threads,
                         int *out_witness, uint64_t *io_nodes) {
    if (ntasks <= 0) return 0;
    atomic_int next_task = 0;
    atomic_int found_flag = 0;
    pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
    int nthr = threads < ntasks ? threads : ntasks;
    WorkerCtx *ctxs = (WorkerCtx *)calloc((size_t)nthr, sizeof(WorkerCtx));
    pthread_t *tids = (pthread_t *)calloc((size_t)nthr, sizeof(pthread_t));
    if (!ctxs || !tids) die("Out of memory in run_tasks_ref");

    for (int t = 0; t < nthr; ++t) {
        ctxs[t].adj = adj;
        ctxs[t].W = W;
        ctxs[t].target = target;
        ctxs[t].tasks = tasks;
        ctxs[t].ntasks = ntasks;
        ctxs[t].next_task = &next_task;
        ctxs[t].found_flag = &found_flag;
        ctxs[t].mu = &mu;
        ctxs[t].out_witness = out_witness;
        ctxs[t].nodes = 0;
        if (nthr == 1) {
            worker_main(&ctxs[0]);
        } else {
            if (pthread_create(&tids[t], NULL, worker_main, &ctxs[t]) != 0) {
                die("pthread_create failed");
            }
        }
    }
    if (nthr > 1) {
        for (int t = 0; t < nthr; ++t) pthread_join(tids[t], NULL);
    }
    int found = atomic_load(&found_flag);
    for (int t = 0; t < nthr; ++t) *io_nodes += ctxs[t].nodes;
    free(ctxs);
    free(tids);
    return found;
}

static int solve_graph_ref(const Graph *g, int color, int target,
                           const char *aut_path, int threads,
                           int *out_witness, uint64_t *io_nodes,
                           int *out_gens, int64_t *out_audited_pairs,
                           int *out_orbits, int *out_ntasks) {
    int N = g->N;
    int W = (N + 63) / 64;
    *out_gens = 0;
    *out_audited_pairs = 0;
    *out_orbits = N;
    *out_ntasks = 0;

    if (target == 1) {
        (*io_nodes) += 1;
        if (N >= 1) {
            out_witness[0] = 0;
            return 1;
        }
        return 0;
    }
    if (target == 2) {
        (*io_nodes) += 1;
        for (int i = 0; i < N; ++i) {
            for (int j = i + 1; j < N; ++j) {
                if (g->mat[(size_t)i * N + j] == color) {
                    out_witness[0] = i;
                    out_witness[1] = j;
                    return 1;
                }
            }
        }
        return 0;
    }

    uint64_t *adj = (uint64_t *)calloc((size_t)N * (size_t)W, sizeof(uint64_t));
    if (!adj) die("Out of memory allocating bitset adjacency");
    for (int i = 0; i < N; ++i) {
        for (int j = 0; j < N; ++j) {
            if (g->mat[(size_t)i * N + j] == color) {
                adj[(size_t)i * W + (j >> 6)] |= (1ULL << (j & 63));
            }
        }
    }

    int cap = N + 16;
    RootTask *tasks = (RootTask *)calloc((size_t)cap, sizeof(RootTask));
    int ntasks = 0;
    if (!tasks) die("Out of memory allocating tasks");

    if (aut_path) {
        int **gens = load_and_audit_aut(g, aut_path, out_gens, out_audited_pairs);
        int ng = *out_gens;
        int **inv_gens = (int **)malloc((size_t)ng * sizeof(int *));
        for (int gi = 0; gi < ng; ++gi) {
            inv_gens[gi] = (int *)malloc((size_t)N * sizeof(int));
            for (int i = 0; i < N; ++i) inv_gens[gi][gens[gi][i]] = i;
        }
        int *orbit_id = (int *)malloc((size_t)N * sizeof(int));
        int *orbit_rep = (int *)malloc((size_t)N * sizeof(int));
        int *queue = (int *)malloc((size_t)N * sizeof(int));
        for (int i = 0; i < N; ++i) orbit_id[i] = -1;
        int norbits = 0;
        for (int v = 0; v < N; ++v) {
            if (orbit_id[v] != -1) continue;
            int oid = norbits++;
            orbit_rep[oid] = v;
            int qh = 0, qt = 0;
            orbit_id[v] = oid;
            queue[qt++] = v;
            while (qh < qt) {
                int x = queue[qh++];
                for (int gi = 0; gi < ng; ++gi) {
                    int y1 = gens[gi][x];
                    if (orbit_id[y1] == -1) {
                        orbit_id[y1] = oid;
                        queue[qt++] = y1;
                    }
                    int y2 = inv_gens[gi][x];
                    if (orbit_id[y2] == -1) {
                        orbit_id[y2] = oid;
                        queue[qt++] = y2;
                    }
                }
            }
        }
        *out_orbits = norbits;

        for (int a = 0; a < norbits; ++a) {
            int ra = orbit_rep[a];
            int *ua = (int *)malloc((size_t)N * sizeof(int));
            int ua_len = 0;
            for (int v = 0; v < N; ++v) {
                if (g->mat[(size_t)ra * N + v] == color && orbit_id[v] >= a) {
                    ua[ua_len++] = v;
                }
            }
            if (ua_len >= target - 1) {
                /* If few orbits, split one level deeper over u in U_a for multi-core parallelism */
                if (norbits < threads && target >= 3) {
                    for (int ui = 0; ui < ua_len; ++ui) {
                        int u = ua[ui];
                        uint64_t *cand = (uint64_t *)calloc((size_t)W, sizeof(uint64_t));
                        int pop = 0;
                        for (int wi = ui + 1; wi < ua_len; ++wi) {
                            int w = ua[wi];
                            if (g->mat[(size_t)u * N + w] == color) {
                                cand[w >> 6] |= (1ULL << (w & 63));
                                pop++;
                            }
                        }
                        if (pop >= target - 2) {
                            if (ntasks == cap) {
                                cap *= 2;
                                tasks = (RootTask *)realloc(tasks, (size_t)cap * sizeof(RootTask));
                            }
                            tasks[ntasks].fixed[0] = ra;
                            tasks[ntasks].fixed[1] = u;
                            tasks[ntasks].nfixed = 2;
                            tasks[ntasks].need = target - 2;
                            tasks[ntasks].cand = cand;
                            tasks[ntasks].cand_pop = pop;
                            ntasks++;
                        } else {
                            free(cand);
                        }
                    }
                } else {
                    uint64_t *cand = (uint64_t *)calloc((size_t)W, sizeof(uint64_t));
                    for (int ui = 0; ui < ua_len; ++ui) {
                        int v = ua[ui];
                        cand[v >> 6] |= (1ULL << (v & 63));
                    }
                    if (ntasks == cap) {
                        cap *= 2;
                        tasks = (RootTask *)realloc(tasks, (size_t)cap * sizeof(RootTask));
                    }
                    tasks[ntasks].fixed[0] = ra;
                    tasks[ntasks].nfixed = 1;
                    tasks[ntasks].need = target - 1;
                    tasks[ntasks].cand = cand;
                    tasks[ntasks].cand_pop = ua_len;
                    ntasks++;
                }
            }
            free(ua);
        }

        for (int gi = 0; gi < ng; ++gi) {
            free(gens[gi]);
            free(inv_gens[gi]);
        }
        free(gens);
        free(inv_gens);
        free(orbit_id);
        free(orbit_rep);
        free(queue);
    } else {
        for (int r = 0; r < N; ++r) {
            uint64_t *cand = (uint64_t *)calloc((size_t)W, sizeof(uint64_t));
            int pop = 0;
            for (int v = r + 1; v < N; ++v) {
                if (g->mat[(size_t)r * N + v] == color) {
                    cand[v >> 6] |= (1ULL << (v & 63));
                    pop++;
                }
            }
            if (pop >= target - 1) {
                tasks[ntasks].fixed[0] = r;
                tasks[ntasks].nfixed = 1;
                tasks[ntasks].need = target - 1;
                tasks[ntasks].cand = cand;
                tasks[ntasks].cand_pop = pop;
                ntasks++;
            } else {
                free(cand);
            }
        }
    }

    *out_ntasks = ntasks;
    int found = run_tasks_ref(adj, W, target, tasks, ntasks, threads, out_witness, io_nodes);
    for (int i = 0; i < ntasks; ++i) free(tasks[i].cand);
    free(tasks);
    free(adj);
    return found;
}

typedef struct {
    int verts[MAX_FIXED];
    int len;
} BClique;

typedef struct {
    BClique *items;
    int count;
    int cap;
    uint64_t total_b_cliques;
    int found_full;
    int found_verts[MAX_FIXED];
} BCliqueList;

static void enum_b_rec(const Graph *g, int color, int target, int s_min,
                       int *cur, int cur_len, const int *cand, int cand_len,
                       BCliqueList *out) {
    if (out->found_full) return;
    if (cur_len > 0) {
        out->total_b_cliques++;
        if (cur_len == target) {
            out->found_full = 1;
            memcpy(out->found_verts, cur, (size_t)target * sizeof(int));
            return;
        }
        if (cur_len >= s_min) {
            if (out->count == out->cap) {
                out->cap = out->cap ? out->cap * 2 : 256;
                out->items = (BClique *)realloc(out->items, (size_t)out->cap * sizeof(BClique));
                if (!out->items) die("Out of memory in BCliqueList");
            }
            memcpy(out->items[out->count].verts, cur, (size_t)cur_len * sizeof(int));
            out->items[out->count].len = cur_len;
            out->count++;
        }
    }
    if (cur_len >= target || cand_len == 0) return;

    int *next_cand = (int *)malloc((size_t)cand_len * sizeof(int));
    if (!next_cand) die("Out of memory in enum_b_rec");
    int N = g->N;
    for (int i = 0; i < cand_len && !out->found_full; ++i) {
        int v = cand[i];
        cur[cur_len] = v;
        int nlen = 0;
        for (int j = i + 1; j < cand_len; ++j) {
            if (g->mat[(size_t)v * N + cand[j]] == color) {
                next_cand[nlen++] = cand[j];
            }
        }
        enum_b_rec(g, color, target, s_min, cur, cur_len + 1, next_cand, nlen, out);
    }
    free(next_cand);
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr,
                "Usage: %s <witness.(col|adj|g6)> --color <c> --target <k>"
                " [--aut <file.aut>] [--split <m> --core-free <q> [--core-aut <file.aut>]]"
                " [--threads <T>] [--format col|adj|g6]\n",
                argv[0]);
        return 2;
    }

    const char *path = argv[1];
    const char *aut_path = NULL;
    const char *core_aut_path = NULL;
    const char *fmt = NULL;
    int color = -1;
    int target = -1;
    int split_m = -1;
    int core_free = -1;
    int threads = 8;

    for (int i = 2; i < argc; ++i) {
        if (strcmp(argv[i], "--color") == 0 && i + 1 < argc) {
            color = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--target") == 0 && i + 1 < argc) {
            target = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--aut") == 0 && i + 1 < argc) {
            aut_path = argv[++i];
        } else if (strcmp(argv[i], "--split") == 0 && i + 1 < argc) {
            split_m = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--core-free") == 0 && i + 1 < argc) {
            core_free = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--core-aut") == 0 && i + 1 < argc) {
            core_aut_path = argv[++i];
        } else if (strcmp(argv[i], "--threads") == 0 && i + 1 < argc) {
            threads = atoi(argv[++i]);
            if (threads < 1) threads = 1;
        } else if (strcmp(argv[i], "--format") == 0 && i + 1 < argc) {
            fmt = argv[++i];
        } else {
            die("Unknown argument");
        }
    }

    if (color < 1 || target < 1 || target >= MAX_FIXED) {
        die("--color (>=1) and --target (1..63) are required");
    }
    if ((split_m != -1) != (core_free != -1)) {
        die("--split and --core-free must be specified together");
    }
    if (split_m != -1 && aut_path != NULL) {
        die("Cannot combine --aut with --split (use --core-aut)");
    }

    double t0 = now_ms();

    if (!fmt) {
        if (ends_with(path, ".g6")) fmt = "g6";
        else if (ends_with(path, ".adj") || ends_with(path, ".mat")) fmt = "adj";
        else fmt = "col";
    }

    Graph g;
    if (strcmp(fmt, "g6") == 0) g = load_g6(path);
    else if (strcmp(fmt, "adj") == 0) g = load_adj(path);
    else if (strcmp(fmt, "col") == 0) g = load_col(path);
    else die("Unknown format");

    audit_matrix(&g);
    if (color > g.K) die("Requested color exceeds graph K");

    const char *mode = "FULL_EXACT";
    int num_gens = 0;
    int64_t audited_pairs = 0;
    int vertex_orbits = g.N;
    int total_tasks = 0;
    uint64_t b_cliques_total = 0;
    int b_cliques_checked = 0;

    int found = 0;
    int *witness = (int *)calloc((size_t)target + 1, sizeof(int));
    uint64_t total_nodes = 0;

    if (split_m != -1) {
        if (split_m < 1 || split_m >= g.N) die("Invalid --split");
        if (core_free < 2 || core_free > target) die("Invalid --core-free");
        mode = core_aut_path ? "PARTITION_CORE_SYMMETRY_AUDITED_VORBIT" : "PARTITION_EXACT";

        /* Step 1: Verify core A = [0, split_m) is K_{core_free}-free */
        Graph core;
        core.N = split_m;
        core.K = g.K;
        core.mat = (uint8_t *)malloc((size_t)split_m * (size_t)split_m);
        if (!core.mat) die("Out of memory allocating core matrix");
        for (int i = 0; i < split_m; ++i) {
            memcpy(core.mat + (size_t)i * split_m, g.mat + (size_t)i * g.N, (size_t)split_m);
        }

        int *core_wit = (int *)calloc((size_t)core_free + 1, sizeof(int));
        int core_tasks = 0;
        int core_found = solve_graph_ref(&core, color, core_free, core_aut_path, threads,
                                         core_wit, &total_nodes, &num_gens, &audited_pairs,
                                         &vertex_orbits, &core_tasks);
        total_tasks += core_tasks;
        free(core.mat);

        if (core_found) {
            qsort(core_wit, (size_t)core_free, sizeof(int), cmp_int);
            if (!verify_clique_raw(&g, color, core_free, core_wit)) {
                die("INTERNAL_ERROR: core witness failed raw check");
            }
            if (core_free == target) {
                found = 1;
                memcpy(witness, core_wit, (size_t)target * sizeof(int));
            } else {
                fprintf(stderr, "ERROR: PARTITION_CORE_BOUND_FAILED core [0,%d) contains K_%d\n",
                        split_m, core_free);
                free(core_wit);
                exit(1);
            }
        }
        free(core_wit);

        /* Step 2: Cover all cliques intersecting B = [split_m, N) */
        if (!found) {
            if (core_free == target) {
                /* Exact max-vertex decomposition: every K_target intersecting B has unique max b in [split_m, N) */
                int W_full = (g.N + 63) / 64;
                uint64_t *adj_full = (uint64_t *)calloc((size_t)g.N * (size_t)W_full, sizeof(uint64_t));
                if (!adj_full) die("Out of memory allocating adj_full");
                for (int i = 0; i < g.N; ++i) {
                    for (int j = 0; j < g.N; ++j) {
                        if (g.mat[(size_t)i * g.N + j] == color) {
                            adj_full[(size_t)i * W_full + (j >> 6)] |= (1ULL << (j & 63));
                        }
                    }
                }
                int b_len = g.N - split_m;
                RootTask *ext_tasks = (RootTask *)calloc((size_t)b_len, sizeof(RootTask));
                int next_t = 0;
                for (int b = split_m; b < g.N; ++b) {
                    uint64_t *cand = (uint64_t *)calloc((size_t)W_full, sizeof(uint64_t));
                    int pop = 0;
                    for (int u = 0; u < b; ++u) {
                        if (g.mat[(size_t)b * g.N + u] == color) {
                            cand[u >> 6] |= (1ULL << (u & 63));
                            pop++;
                        }
                    }
                    if (pop >= target - 1) {
                        ext_tasks[next_t].fixed[0] = b;
                        ext_tasks[next_t].nfixed = 1;
                        ext_tasks[next_t].need = target - 1;
                        ext_tasks[next_t].cand = cand;
                        ext_tasks[next_t].cand_pop = pop;
                        next_t++;
                    } else {
                        free(cand);
                    }
                }
                b_cliques_total = (uint64_t)b_len;
                b_cliques_checked = next_t;
                total_tasks += next_t;
                found = run_tasks_ref(adj_full, W_full, target, ext_tasks, next_t, threads,
                                      witness, &total_nodes);
                for (int i = 0; i < next_t; ++i) free(ext_tasks[i].cand);
                free(ext_tasks);
                free(adj_full);
            } else {
                int s_min = target - core_free + 1;
                int b_len = g.N - split_m;
                int *all_b = (int *)malloc((size_t)b_len * sizeof(int));
                int *cur_b = (int *)malloc((size_t)(target + 2) * sizeof(int));
                for (int i = 0; i < b_len; ++i) all_b[i] = split_m + i;

                BCliqueList blist;
                memset(&blist, 0, sizeof(blist));
                enum_b_rec(&g, color, target, s_min, cur_b, 0, all_b, b_len, &blist);
                free(all_b);
                free(cur_b);

                b_cliques_total = blist.total_b_cliques;
                b_cliques_checked = blist.count;

                if (blist.found_full) {
                    found = 1;
                    memcpy(witness, blist.found_verts, (size_t)target * sizeof(int));
                } else if (blist.count > 0) {
                    int W_core = (split_m + 63) / 64;
                    uint64_t *adj_core = (uint64_t *)calloc((size_t)split_m * (size_t)W_core, sizeof(uint64_t));
                    if (!adj_core) die("Out of memory allocating adj_core");
                    for (int i = 0; i < split_m; ++i) {
                        for (int j = 0; j < split_m; ++j) {
                            if (g.mat[(size_t)i * g.N + j] == color) {
                                adj_core[(size_t)i * W_core + (j >> 6)] |= (1ULL << (j & 63));
                            }
                        }
                    }

                    RootTask *ext_tasks = (RootTask *)calloc((size_t)blist.count, sizeof(RootTask));
                    int next_t = 0;
                    for (int bi = 0; bi < blist.count; ++bi) {
                        const BClique *bc = &blist.items[bi];
                        int need = target - bc->len;
                        uint64_t *cand = (uint64_t *)calloc((size_t)W_core, sizeof(uint64_t));
                        int pop = 0;
                        for (int a = 0; a < split_m; ++a) {
                            int ok = 1;
                            for (int u = 0; u < bc->len; ++u) {
                                if (g.mat[(size_t)a * g.N + bc->verts[u]] != color) {
                                    ok = 0;
                                    break;
                                }
                            }
                            if (ok) {
                                cand[a >> 6] |= (1ULL << (a & 63));
                                pop++;
                            }
                        }
                        if (pop >= need) {
                            memcpy(ext_tasks[next_t].fixed, bc->verts, (size_t)bc->len * sizeof(int));
                            ext_tasks[next_t].nfixed = bc->len;
                            ext_tasks[next_t].need = need;
                            ext_tasks[next_t].cand = cand;
                            ext_tasks[next_t].cand_pop = pop;
                            next_t++;
                        } else {
                            free(cand);
                        }
                    }
                    total_tasks += next_t;
                    found = run_tasks_ref(adj_core, W_core, target, ext_tasks, next_t, threads,
                                          witness, &total_nodes);
                    for (int i = 0; i < next_t; ++i) free(ext_tasks[i].cand);
                    free(ext_tasks);
                    free(adj_core);
                }
                free(blist.items);
            }
        }
    } else {
        mode = aut_path ? "SYMMETRY_AUDITED_VORBIT" : "FULL_EXACT";
        found = solve_graph_ref(&g, color, target, aut_path, threads, witness, &total_nodes,
                                &num_gens, &audited_pairs, &vertex_orbits, &total_tasks);
    }

    if (found) {
        qsort(witness, (size_t)target, sizeof(int), cmp_int);
        if (!verify_clique_raw(&g, color, target, witness)) {
            fprintf(stderr, "INTERNAL_ERROR: returned witness failed raw matrix verification!\n");
            return 3;
        }
    }

    double t1 = now_ms();

    printf("ENGINE=checker_ref\n");
    printf("STATUS=%s\n", found ? "FOUND" : "FREE");
    printf("N=%d\n", g.N);
    printf("K=%d\n", g.K);
    printf("COLOR=%d\n", color);
    printf("TARGET=%d\n", target);
    printf("MODE=%s\n", mode);
    if (split_m != -1) {
        printf("SPLIT_M=%d\n", split_m);
        printf("CORE_FREE=%d\n", core_free);
        printf("B_CLIQUES_TOTAL=%llu\n", (unsigned long long)b_cliques_total);
        printf("B_CLIQUES_CHECKED=%d\n", b_cliques_checked);
    }
    printf("AUT_GENS=%d\n", num_gens);
    printf("AUT_AUDITED_PAIRS=%lld\n", (long long)audited_pairs);
    printf("VERTEX_ORBITS=%d\n", vertex_orbits);
    printf("TASKS=%d\n", total_tasks);
    printf("THREADS=%d\n", threads);
    printf("NODES=%llu\n", (unsigned long long)total_nodes);
    printf("TIME_MS=%.3f\n", t1 - t0);
    if (found) {
        printf("WITNESS=");
        for (int i = 0; i < target; ++i) {
            if (i) putchar(',');
            printf("%d", witness[i]);
        }
        putchar('\n');
    }

    free(witness);
    free(g.mat);
    return 0;
}
