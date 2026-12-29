#pragma once

// BOA* (Hernandez et al.) and CERT. Both run the same label search and differ only in the pruning
// test.

#include <chrono>

#ifdef CERT_PROF
#include <x86intrin.h>
#endif

#include "corner_test.hpp"
#include "open_list.hpp"

static double secs(chrono::steady_clock::time_point a) {
    return chrono::duration<double>(chrono::steady_clock::now() - a).count();
}

struct SearchStats {
    long long expansions = 0, generated = 0, pruned = 0, checks = 0;
    vector<pair<ll, ll>> front;
    bool timeout = false;
    double t_search = 0;
};

// h1 and h2 are filled in when a vertex is first reached (h1 < 0 = not yet).
struct VertexRecord {
    ll h1, h2, g2min;
};

static thread_local vector<VertexRecord> vertex_buffer;

// Cycle counters for the profile command. Without -DCERT_PROF they cost nothing.
struct Counters {
    unsigned long long prune = 0, pq = 0, calls = 0, pqops = 0;
    size_t open_peak = 0;
};
static Counters counters;

template <class F>
static inline bool prof_prune(F f) {
#ifdef CERT_PROF
    unsigned long long t0 = __rdtsc();
    bool r = f();
    counters.prune += __rdtsc() - t0;
    counters.calls++;
    return r;
#else
    return f();
#endif
}

template <class F>
static inline void prof_pq(F f) {
#ifdef CERT_PROF
    unsigned long long t0 = __rdtsc();
    f();
    counters.pq += __rdtsc() - t0;
    counters.pqops++;
#else
    f();
#endif
}

// BOA* (cert = false) or CERT (cert = true).
//
// box1, box2  ignore labels outside this box (two-phase method)
// tails       join every expanded label with the paths of these trees to get extra solutions
// tri         weighted-sum bound of one triangle of the two-phase method (`seeds` = its end points)
static SearchStats run_search(const Graph &G, int s, int t, const Bounds &B, bool cert,
                              const vector<pair<ll, ll>> &seeds, double time_limit, ll box1 = INF,
                              ll box2 = INF, const vector<const Tree *> *tails = nullptr,
                              const Tree *tri = nullptr) {
    SearchStats R;
    auto t0 = chrono::steady_clock::now();
    const Tree &H1 = *B.h1, &H2 = *B.h2;

    vertex_buffer.assign(G.n, VertexRecord{-1, 0, INF});
    VertexRecord *V = vertex_buffer.data();
    auto hv = [&](int v) -> VertexRecord & {
        VertexRecord &r = V[v];
        if (r.h1 < 0) {
            r.h1 = H1.val(v);
            r.h2 = H2.val(v);
        }
        return r;
    };
    ll g2goal = INF;
    KnownSet K;
    for (auto &p : seeds) K.insert(p.first, p.second);
    ll tri_thr = (tri && !cert) ? corner_cap(K.S, tri->a, tri->b) : INF;
    if (cert) tri = nullptr;
    vector<pair<ll, ll>> found;
    OpenList open;
    CornerCache CC;
    if (cert) CC.init(G, B);
    if (hv(s).h1 >= INF) {
        R.t_search = 0;
        return R;
    }
    // The path with the smallest c2 has the largest c1 on the front.
    if (!H2.landmark && (size_t)s < H2.done.size() && H2.done[s]) open.hint(V[s].h1, H2.path1[s]);
    open.push({V[s].h1, V[s].h2, 0, 0, s});
    long long iter = 0;
    while (!open.empty()) {
        if ((++iter & 0xFFFF) == 0) {
            double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (el > time_limit) {
                R.timeout = true;
                break;
            }
        }
        if ((iter & 0x3FF) == 0 && stop_requested()) {
            R.timeout = true;
            break;
        }
        Label x;
        prof_pq([&] { x = open.pop_min(); });
        if (x.g2 >= V[x.v].g2min) continue;
        if (x.f1 >= box1 || x.f2 >= box2) continue;
        if (tri && tri->a * x.g1 + tri->b * x.g2 + tri->val(x.v) >= tri_thr) {
            R.pruned++;
            continue;
        }
        if (cert) {
            if (prof_prune([&] {
                    return certified_prune(K, CC, x.v, x.g1, x.g2, x.f1, x.f2, R.checks);
                })) {
                R.pruned++;
                continue;
            }
        } else if (x.f2 >= g2goal)
            continue;
        V[x.v].g2min = x.g2;
        R.expansions++;
        if (tails)
            for (const Tree *T : *tails)
                if (T->done[x.v]) K.insert(x.g1 + T->path1[x.v], x.g2 + T->path2[x.v]);
        if (x.v == t) {
            found.push_back({x.g1, x.g2});
            g2goal = x.g2;
            if (cert) K.insert(x.g1, x.g2);
            if (tri) {
                K.insert(x.g1, x.g2);
                tri_thr = corner_cap(K.S, tri->a, tri->b);
            }
            continue;
        }
        for (int k = G.out_begin[x.v]; k < G.out_begin[x.v + 1]; k++) {
            const Graph::OutArc &a = G.out[k];
            int y = a.v;
            VertexRecord &Y = hv(y);
            ll hy1 = Y.h1;
            if (hy1 >= INF) continue;
            ll ng1 = x.g1 + a.c1, ng2 = x.g2 + a.c2;
            if (ng2 >= Y.g2min) continue;
            ll nf2 = ng2 + Y.h2;
            if (ng1 + hy1 >= box1 || nf2 >= box2) continue;
            if (tri && tri->a * ng1 + tri->b * ng2 + tri->val(y) >= tri_thr) {
                R.pruned++;
                continue;
            }
            if (cert) {
                if (prof_prune([&] {
                        return certified_prune(K, CC, y, ng1, ng2, ng1 + hy1, nf2, R.checks);
                    })) {
                    R.pruned++;
                    continue;
                }
            } else if (nf2 >= g2goal)
                continue;
            R.generated++;
            prof_pq([&] { open.push({ng1 + hy1, nf2, ng1, ng2, y}); });
#ifdef CERT_PROF
            counters.open_peak = max(counters.open_peak, open.size());
#endif
        }
    }
    if (cert)
        R.front = K.S;
    else {
        KnownSet F;
        for (auto &p : found) F.insert(p.first, p.second);
        R.front = F.S;
    }
    R.t_search = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    return R;
}
