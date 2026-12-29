// CERT added to BOA*enh+.
//
// Modified version (December 2026) of search/biobj_search_boa_enh+.h from the deposit of M.
// Colebrook, P. Maristany de las Casas and A. Sedeno-Noda (2026, doi 10.5281/zenodo.24461185),
// which modifies the code of S. Ahmadi, G. Tack, D. Harabor and P. Kilby
// (https://bitbucket.org/s-ahmadi/biobj, commit 195090052450). Changed by Rajeshwari B. S., Anubhav
// Kumar and Mohammed Sulaiman. Distributed under the GNU Affero General Public License version 3
// (see LICENSE), without any warranty.
//
// The search of BOA*enh+ is unchanged: buckets on f1 with LIFO order, pruning by g2_min and the
// global bounds, early solutions, terminal nodes and the path log. Added are the certificates,
// their seeds, the set of known solutions and the corner test. The options are listed in README.md.

#ifndef CERT_ENH_H
#define CERT_ENH_H

#include <sys/mman.h>
#include <algorithm>
#include <vector>
#include <cstdlib>

/* the preprocessing and data structures of BOA*enh+ (PP_SETUP=1, PP_LAZYINIT=1) */
#define PP_SETUP 1
#define PP_LAZYINIT 1
#include "biobj_search_boa_enh+.h"

static inline uint64_t ce_gcd(uint64_t a, uint64_t b) {
    while (b) {
        uint64_t t = a % b;
        a = b;
        b = t;
    }
    return a;
}

/* one truncated backward Dijkstra under w = (a,b); values for unsettled nodes = kstop (valid lower
 * bound) */
struct ce_tree {
    uint64_t a = 0, b = 0, kstop = 0;
    size_t settled = 0;
    uint64_t *d = nullptr;                 /* d+1, 0 = not reached (mmap, zero pages) */
    uint64_t *p1 = nullptr, *p2 = nullptr; /* (c1,c2) of the tree path to t */
    unsigned char *done = nullptr;
    inline uint64_t val(uint32_t v) const {
        return done[v] ? d[v] - 1 : kstop;
    }
};
static void *ce_alloc(size_t bytes) {
    void *p = mmap(NULL, bytes, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE,
                   -1, 0);
    if (p == MAP_FAILED) {
        fprintf(stderr, "oom\n");
        exit(2);
    }
    return p;
}
/* run until s is settled and the next key exceeds kappa */
static void ce_tree_run(ce_tree &T, size_t n, uint32_t s, uint32_t t, uint64_t kappa,
                        const unsigned char *allowed) {
    T.d = (uint64_t *)ce_alloc(8 * n);
    T.p1 = (uint64_t *)ce_alloc(8 * n);
    T.p2 = (uint64_t *)ce_alloc(8 * n);
    T.done = (unsigned char *)ce_alloc(n);
    pp_heap H;
    memset(&H, 0, sizeof H);
    T.d[t] = 1;
    pp_hpush(&H, 0, t);
    T.kstop = UINT64_MAX / 4;
    while (H.n) {
        if (T.done[s] && H.a[0].key > kappa) {
            T.kstop = H.a[0].key;
            break;
        }
        pp_hent e = pp_hpop(&H);
        uint32_t u = e.v;
        if (T.done[u] || e.key != T.d[u] - 1) continue;
        T.done[u] = 1;
        T.settled++;
        const uint64_t du = e.key;
        for (uint32_t j = BP_IBEG[u]; j < BP_IBEG[u + 1]; j++) {
            const bp_rarc *r = &BP_IN[j];
            uint32_t w = r->v;
            if (T.done[w]) continue;
            if (allowed && !allowed[w])
                continue; /* nodes with h1 > Q1: every path through them is dominated by Q */
            uint64_t nd = du + T.a * r->c1 + T.b * r->c2;
            if (T.d[w] == 0 || nd + 1 < T.d[w]) {
                T.d[w] = nd + 1;
                T.p1[w] = T.p1[u] + r->c1;
                T.p2[w] = T.p2[u] + r->c2;
                pp_hpush(&H, nd, w);
            }
        }
    }
    free(H.a);
}

/* sorted non-dominated known set (c1 increasing, c2 decreasing) */
struct ce_known {
    std::vector<std::pair<uint64_t, uint64_t>> S;
    unsigned ver = 0;
    void insert(uint64_t a, uint64_t b) {
        auto it = std::lower_bound(S.begin(), S.end(), std::make_pair(a, (uint64_t)0));
        if (it != S.begin() && std::prev(it)->second <= b)
            return; /* dominated by a point with smaller c1 */
        if (it != S.end() && it->first == a && it->second <= b) return; /* same c1, not better */
        auto jt = it;
        while (jt != S.end() && jt->second >= b) ++jt; /* points it dominates */
        it = S.erase(it, jt);
        S.insert(it, std::make_pair(a, b));
        ver++;
    }
};

class CERT_ENH {
public:
    CERT_ENH(graph *G, experiment exp) {
        const char *ek = getenv("CERT_K"), *eb = getenv("CERT_BETA"), *el = getenv("CERT_LOCAL");
        K = ek ? atoi(ek) : 8;
        beta = eb ? atof(eb) : 0.0;
        local = el ? atoi(el) != 0 : true;
        {
            const char *er = getenv("CERT_RESTRICT"), *ea = getenv("CERT_AT");
            restrict_ = er && atoi(er);
            at = ea ? atoi(ea) : 3;
        }
        wall_stamp timing_begin = wall_now();
        const size_t n = G->Num_vertices;
        const uint32_t s = (uint32_t)exp.start, t = (uint32_t)exp.goal;
        N = n;
        src = s;
        tgt = t;
        /* preprocessing of BOA*enh+ (copied) */
        {
            h1_f = new cost_t[n];
            ub1_f = new cost_t[n];
            h2_f = new cost_t[n];
            ub2_f = new cost_t[n];
            parent_f = new sn_id_t[n];
            unsigned char *done1 = new unsigned char[n], *done2 = new unsigned char[n];
            pp_rdij A, B;
            pp_rdij_init(&A, n, t, 2, h2_f, ub1_f, NULL, done2);
            pp_rdij_init(&B, n, t, 1, h1_f, ub2_f, parent_f, done1);
            pp_rdij_run(&A, 0, s, 0);
            pp_rdij_run(&B, 0, s, 0);
            if ((!done1[s] && B.overflow) || (!done2[s] && A.overflow)) {
                fprintf(stderr, "path costs to the target exceed 32 bits (not supported)\n");
                exit(2);
            }
            if (!done1[s] || !done2[s]) {
                fprintf(stderr, "target unreachable\n");
                exit(0);
            }
            if (ub1_f[s] >= COST_MAX - 1 || ub2_f[s] >= COST_MAX - 1) {
                fprintf(stderr, "the nadir point does not fit in 32-bit costs (not supported)\n");
                exit(2);
            }
            pp_rdij_run(&B, 1, UINT32_MAX, (uint64_t)ub1_f[s]);
            A.allowed = done1;
            pp_rdij_run(&A, 2, UINT32_MAX, (uint64_t)ub2_f[s] + 1);
            free(A.h.a);
            free(B.h.a);
            size_t c1 = 0, c2 = 0;
            for (size_t v = 0; v < n; v++) {
                c1 += done1[v];
                c2 += done2[v];
            }
            S1 = 0.5 * (double)(c1 + c2);
            pp_done1 = done1;
            delete[] done2;
        }
        /* extreme seeds: P = lexicographic (c1,c2) optimum, Q = lexicographic (c2,c1) optimum */
        P1 = h1_f[s];
        P2 = ub2_f[s];
        Q1 = ub1_f[s];
        Q2 = h2_f[s];
        tau = (beta > 0 && K > 0) ? (unsigned long long)llround(beta * K * S1) : 0;
        if (K > 0 && beta <= 0) build_certificates(); /* up front: part of the setup */
        wall_stamp timing_search_begin = wall_now();
        search(G, exp.start);
        wall_stamp timing_end = wall_now();
        wall_report(beta > 0 ? "CERT_enh+_defer" : "CERT_enh+", timing_begin, timing_search_begin,
                    timing_end);
        /* output: non-dominated subset of seeds and found solutions */
        ce_known F;
        for (auto &x : Sfound) F.insert(x.first, x.second);
        for (auto &x : seeds) F.insert(x.first, x.second);
        if (getenv("BDA_FRONT_HASH")) {
            unsigned long long hash = 1469598103934665603ULL;
            for (auto &pt : F.S) {
                hash ^= pt.first;
                hash *= 1099511628211ULL;
                hash ^= pt.second;
                hash *= 1099511628211ULL;
            }
            fprintf(stderr, "FRONTHASH cert n=%zu h=%016llx\n", F.S.size(), hash);
        }
        fprintf(stderr,
                "CERTSTATS K=%d beta=%.3f tau=%llu switched=%d trees=%zu settled=%zu expanded=%llu "
                "generated=%llu pruned_cert=%llu checks=%llu S1=%.0f\n",
                K, beta, tau, (int)certified, trees.size(), cert_settled, st_exp, st_gen, st_pc,
                st_chk, S1);
    }

private:
    cost_t *h1_f, *ub1_f, *h2_f, *ub2_f;
    sn_id_t *parent_f;
    unsigned char *pp_done1 = nullptr;
    size_t N;
    uint32_t src, tgt;
    int K;
    double beta;
    bool local;
    bool restrict_ = false;
    int at = 3;
    double S1 = 0;
    unsigned long long tau = 0;
    uint64_t P1, P2, Q1, Q2;
    std::vector<ce_tree> trees;
    std::vector<std::pair<uint64_t, uint64_t>> seeds, Sfound;
    ce_known KS;
    bool certified = false;
    size_t cert_settled = 0;
    uint64_t *cv = nullptr;
    unsigned char *cvok = nullptr; /* per-node certificate values, filled lazily */
    unsigned Pver = ~0u;
    size_t Pn = 0;
    std::vector<int> Pcache;
    unsigned long long st_exp = 0, st_gen = 0, st_pc = 0, st_chk = 0;

    /* dichotomic placement with truncation at kappa_w = max over finite corners of the seed set  */
    void build_certificates() {
        ce_known seedset;
        seedset.insert(P1, P2);
        seedset.insert(Q1, Q2);
        std::vector<std::pair<std::pair<uint64_t, uint64_t>, std::pair<uint64_t, uint64_t>>> open;
        if (P1 < Q1 && P2 > Q2) open.push_back({{P1, P2}, {Q1, Q2}});
        while ((int)trees.size() < K && !open.empty()) {
            size_t bi = 0;
            long double best = -1;
            for (size_t i = 0; i < open.size(); i++) {
                long double r = (long double)(open[i].second.first - open[i].first.first) *
                                (long double)(open[i].first.second - open[i].second.second);
                if (r > best) {
                    best = r;
                    bi = i;
                }
            }
            auto seg = open[bi];
            open.erase(open.begin() + bi);
            uint64_t a = seg.first.second - seg.second.second,
                     b = seg.second.first - seg.first.first, g = ce_gcd(a, b);
            a /= g;
            b /= g;
            uint64_t kappa = 0;
            const auto &SS = seedset.S;
            for (size_t j = 0; j + 1 < SS.size(); j++)
                kappa = std::max(kappa, a * SS[j + 1].first + b * SS[j].second);
            ce_tree T;
            T.a = a;
            T.b = b;
            ce_tree_run(T, N, src, tgt, kappa, restrict_ ? pp_done1 : nullptr);
            cert_settled += T.settled;
            uint64_t R1 = T.p1[src], R2 = T.p2[src];
            trees.push_back(T);
            seeds.push_back({R1, R2});
            seedset.insert(R1, R2);
            uint64_t wR = a * R1 + b * R2, wP = a * seg.first.first + b * seg.first.second;
            if (wR < wP && seg.first.first < R1 && R1 < seg.second.first) {
                open.push_back({seg.first, {R1, R2}});
                open.push_back({{R1, R2}, seg.second});
            }
        }
        seeds.push_back({P1, P2});
        seeds.push_back({Q1, Q2});
        std::sort(trees.begin(), trees.end(), [](const ce_tree &x, const ce_tree &y) {
            /* by angle */
            return (unsigned __int128)x.b * y.a < (unsigned __int128)y.b * x.a;
        });
        cv = (uint64_t *)ce_alloc(8 * N * std::max<size_t>(1, trees.size()));
        cvok = (unsigned char *)ce_alloc(N);
    }
    inline const uint64_t *vals(uint32_t v) {
        uint64_t *r = cv + (size_t)v * trees.size();
        if (!cvok[v]) {
            cvok[v] = 1;
            for (size_t k = 0; k < trees.size(); k++) r[k] = trees[k].val(v);
        }
        return r;
    }
    inline void corners() {
        if (KS.ver == Pver && KS.S.size() == Pn) return;
        Pver = KS.ver;
        Pn = KS.S.size();
        const auto &S = KS.S;
        Pcache.assign(Pn ? Pn - 1 : 0, 0);
        const int H = (int)trees.size();
        for (size_t j = 0; j + 1 < Pn; j++) {
            uint64_t na = S[j].second - S[j + 1].second, nb = S[j + 1].first - S[j].first;
            int lo = 0, hi = H;
            while (lo < hi) {
                int mid = (lo + hi) >> 1;
                if ((unsigned __int128)trees[mid].b * na < (unsigned __int128)trees[mid].a * nb)
                    lo = mid + 1;
                else
                    hi = mid;
            }
            Pcache[j] = lo;
        }
    }
    static inline bool hs_ok(const ce_tree &T, uint64_t val, uint64_t u1, uint64_t u2, uint64_t g1,
                             uint64_t g2) {
        return (unsigned __int128)T.a * u1 + (unsigned __int128)T.b * u2 >
               (unsigned __int128)T.a * g1 + (unsigned __int128)T.b * g2 + val;
    }
    /* true = every completion of the label is covered by a known solution */
    inline bool prune(uint32_t v, uint64_t g1, uint64_t g2, uint64_t f1, uint64_t f2) {
        const auto &S = KS.S;
        const int n = (int)S.size(), H = (int)trees.size();
        const uint64_t INF = UINT64_MAX;
        int idx = int(std::upper_bound(S.begin(), S.end(), std::make_pair(f1, INF)) - S.begin());
        const uint64_t *c = nullptr;
        for (int j = idx - 1; j <= n - 1; j++) {
            uint64_t u1 = (j + 1 < n) ? S[j + 1].first : INF, u2 = (j >= 0) ? S[j].second : INF;
            if (u2 <= f2) break;
            if (u1 <= f1) continue;
            bool inside = true;
            if (H > 0 && u1 < INF && u2 < INF) {
                if (!c) c = vals(v);
                if (local) {
                    corners();
                    int p = Pcache[j];
                    if (p < H) {
                        st_chk++;
                        if (!hs_ok(trees[p], c[p], u1, u2, g1, g2)) inside = false;
                    }
                    if (inside && p > 0) {
                        st_chk++;
                        if (!hs_ok(trees[p - 1], c[p - 1], u1, u2, g1, g2)) inside = false;
                    }
                } else
                    for (int k = 0; k < H; k++) {
                        st_chk++;
                        if (!hs_ok(trees[k], c[k], u1, u2, g1, g2)) {
                            inside = false;
                            break;
                        }
                    }
            }
            if (inside) return false;
        }
        return true;
    }
    void go_certified() {
        build_certificates();
        for (auto &x : seeds) KS.insert(x.first, x.second);
        for (auto &x : Sfound) KS.insert(x.first, x.second);
        certified = true;
    }

    void search(graph *G, sn_id_t s) {
        const uint32_t NIL = UINT32_MAX;
        const sn_id_t n = G->Num_vertices;
        pp_vs *VS = (pp_vs *)pp_alloc(sizeof(pp_vs) * n);
        unsigned char *TERM = (unsigned char *)pp_alloc(n);
        for (sn_id_t v = 0; v < n; v++) {
            if (pp_done1 && !pp_done1[v]) continue;
            VS[v].h1 = h1_f[v];
            VS[v].h2 = h2_f[v];
            VS[v].ub2 = ub2_f[v];
            VS[v].gmin = COST_MAX;
            TERM[v] = (h1_f[v] == ub1_f[v]);
        }
        const size_t PCAP = (size_t)1 << 31;
        pp_lab *P = (pp_lab *)pp_alloc(sizeof(pp_lab) * PCAP);
        uint32_t ptop = 0, pfree = NIL;
        /* path log of BOA*enh+ (one 8-byte record per expanded label with children), kept so that
           the comparison includes the same path information */
        pp_prec *LOG = (pp_prec *)pp_alloc(sizeof(pp_prec) * PP_LCAP);
        pp_ix ltop = 0;
#define CE_REC(rec, vv, pp)                          \
    do {                                             \
        rec = ltop++;                                \
        if (ltop >= PP_LCAP || ltop >= PP_NILX) {    \
            fprintf(stderr, "path log exhausted\n"); \
            exit(2);                                 \
        }                                            \
        PP_SET(LOG[rec], vv, pp);                    \
    } while (0)
        const cost_t fmin = h1_f[s];
        const cost_t pub = ub1_f[s];
        uint64_t sub = (uint64_t)ub2_f[s] + 1;
        const size_t R = (size_t)(pub - fmin) + 1;
        uint32_t *head = (uint32_t *)pp_alloc(sizeof(uint32_t) * (R + 1));
        memset(head, 0xff, sizeof(uint32_t) * (R + 1));
        size_t cur = 0, qsize = 0;
#define CE_GET(i)                                          \
    do {                                                   \
        if (pfree != NIL) {                                \
            i = pfree;                                     \
            pfree = P[i].next;                             \
        } else {                                           \
            i = ptop++;                                    \
            if (ptop == NIL) {                             \
                fprintf(stderr, "label pool exhausted\n"); \
                exit(2);                                   \
            }                                              \
        }                                                  \
    } while (0)
        {
            uint32_t i;
            CE_GET(i);
            P[i].g2 = 0;
            PP_SET(P[i], s, PP_NILX);
            P[i].next = NIL;
            head[0] = i;
            qsize = 1;
        }
        cost_t f_last_sol = COST_MAX;
        if (K > 0 && beta <= 0) {
            for (auto &x : seeds) KS.insert(x.first, x.second);
            certified = true;
        }
        while (qsize) {
            while (head[cur] == NIL) cur++;
            const uint32_t li = head[cur];
            const pp_lab L = P[li];
            head[cur] = L.next;
            qsize--;
            P[li].next = pfree;
            pfree = li;
            const cost_t f1 = (cost_t)(cur + fmin);
            const uint32_t Lv = PP_V(L);
            pp_vs &cv0 = VS[Lv];
            const cost_t g2 = L.g2;
            if (g2 >= cv0.gmin || (uint64_t)g2 + cv0.h2 >= sub) continue;
            const cost_t g1 = f1 - cv0.h1;
            const pp_ix Lpar = PP_PAR(L);
            if (certified && (at & 2) && prune(Lv, g1, g2, f1, (uint64_t)g2 + cv0.h2)) {
                st_pc++;
                continue;
            }
            cv0.gmin = g2;
            st_exp++;
            if (!certified && tau > 0 && st_exp >= tau) go_certified();
            if ((uint64_t)g2 + cv0.ub2 < sub) {
                sub = (uint64_t)g2 + cv0.ub2;
                if (f1 == f_last_sol)
                    Sfound.back() = {f1, sub};
                else {
                    Sfound.push_back({f1, sub});
                    f_last_sol = f1;
                }
                if (certified) KS.insert(f1, sub);
                if (TERM[Lv]) continue;
            }
            pp_ix rec = PP_NILX;
            const bp_edge *e = BP_OUT + BP_OBEG[Lv], *ee = BP_OUT + BP_OBEG[Lv + 1];
            for (; e < ee; ++e) {
                const uint32_t tail = e->tail;
                pp_vs &tv = VS[tail];
                const cost_t g2t = g2 + e->c2;
                if (g2t >= tv.gmin) continue;
                if ((uint64_t)g2t + tv.h2 >= sub) continue;
                const uint64_t f1t = (uint64_t)g1 + e->c1 + tv.h1;
                if (f1t > pub) continue;
                if (certified && (at & 1) &&
                    prune(tail, (uint64_t)g1 + e->c1, g2t, f1t, (uint64_t)g2t + tv.h2)) {
                    st_pc++;
                    continue;
                }
                if (rec == PP_NILX) CE_REC(rec, Lv, Lpar);
                uint32_t ni;
                CE_GET(ni);
                const size_t b = f1t - fmin;
                P[ni].g2 = g2t;
                PP_SET(P[ni], tail, rec);
                P[ni].next = head[b];
                head[b] = ni;
                qsize++;
                st_gen++;
            }
        }
    }
};
#endif
