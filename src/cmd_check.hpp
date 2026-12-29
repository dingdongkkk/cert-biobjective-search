#pragma once

// certmos selftest, qtest and profile.

#include "commands.hpp"

// selftest N SEED
//
// Compares every search with brute-force enumeration of all simple paths on N small random graphs.
static int cmd_selftest(int argc, char **argv) {
    int N = atoi(argv[2]);
    unsigned seed = (unsigned)atoi(argv[3]);
    mt19937 rng(seed);
    long long runs = 0, fails = 0, inst = 0, nonempty = 0, maxfront = 0;
    for (int it = 0; it < N; it++) {
        int n = 3 + rng() % 8;
        double p = 0.15 + (rng() % 60) / 100.0;
        int cmax = 1 + rng() % 12;
        bool zeros = rng() % 2, anti = rng() % 2;
        Graph G;
        G.n = n;
        for (int u = 0; u < n; u++)
            for (int v = 0; v < n; v++) {
                if (u == v || (rng() % 1000) / 1000.0 > p) continue;
                int rep = 1 + (rng() % 6 == 0);
                for (int r = 0; r < rep; r++) {
                    G.tail.push_back(u);
                    G.head.push_back(v);
                    ll x = zeros ? rng() % (cmax + 1) : 1 + rng() % cmax;
                    ll y = anti ? max<ll>(zeros ? 0 : 1, cmax - x + (ll)(rng() % 3))
                                : (zeros ? rng() % (cmax + 1) : 1 + rng() % cmax);
                    G.c1.push_back(x);
                    G.c2.push_back(y);
                }
            }
        G.m = (int)G.tail.size();
        build_adjacency(G);
        int s = rng() % n, t = rng() % n;
        if (s == t) t = (t + 1) % n;

        KnownSet BF;
        vector<char> on(n, 0);
        function<void(int, ll, ll)> dfs = [&](int u, ll a, ll b) {
            if (u == t) {
                BF.insert(a, b);
                return;
            }
            on[u] = 1;
            for (int k = G.out_begin[u]; k < G.out_begin[u + 1]; k++) {
                int e = G.out_arc[k], v = G.head[e];
                if (!on[v]) dfs(v, a + G.c1[e], b + G.c2[e]);
            }
            on[u] = 0;
        };
        dfs(s, 0, 0);
        inst++;
        vector<pair<ll, ll>> truth = BF.S;
        if (!truth.empty()) nonempty++;
        maxfront = max<long long>(maxfront, truth.size());
        auto check = [&](const vector<pair<ll, ll>> &F, const char *what, int K) {
            runs++;
            if (F != truth) {
                fails++;
                if (fails <= 20)
                    fprintf(stderr, "FAIL it=%d %s K=%d n=%d m=%d s=%d t=%d |F|=%zu |truth|=%zu\n",
                            it, what, K, n, G.m, s, t, F.size(), truth.size());
            }
        };
        for (int bounded = 0; bounded < 2; bounded++) {
            IdealPoint P;
            build_ideal_point(G, s, t, bounded, P);
            if (!P.ok) {
                check({}, bounded ? "unreachable-b" : "unreachable", 0);
                continue;
            }
            Bounds B0;
            B0.h1 = &P.T1;
            B0.h2 = &P.T2;
            SearchStats rb = run_search(G, s, t, B0, false, {}, 60);
            check(rb.front, "BOA", 0);
            for (int K : {1, 2, 4, 8, 16}) {
                Certificates C;
                place_dichotomic(G, s, t, P, K, bounded, C);
                for (int loc = 0; loc < 2; loc++) {
                    Bounds B = B0;
                    B.local = loc;
                    for (auto &T : C.trees) B.certs.push_back(&T);
                    B.sort_by_angle();
                    check(run_search(G, s, t, B, true, C.seeds, 60).front,
                          loc ? "CERT-local" : "CERT-all", K);
                }
                vector<Tree> U;
                place_uniform(G, t, K, 1.0, 1.0, U);
                Bounds BU = with_certificates(B0, U);
                check(run_search(G, s, t, BU, true, C.seeds, 60).front, "CERT-uniform", K);
                for (long long tau : {1LL, 2LL, 5LL}) {
                    Certificates CD;
                    DeferInfo DI;
                    auto buy = [&](Bounds &BB, vector<pair<ll, ll>> &seeds, DeferInfo &di) {
                        place_dichotomic(G, s, t, P, K, bounded, CD);
                        BB = with_certificates(BB, CD.trees);
                        seeds = CD.seeds;
                    };
                    Bounds BD = B0;
                    check(run_search_deferred(G, s, t, BD, tau, buy, 60, DI).front, "DEFER", K);
                    for (char mode : {'S', 'L', 'T'}) {
                        IncrementalInfo II;
                        vector<Tree> tr;
                        check(run_search_incremental(G, s, t, P, mode == 'T' ? 1 : tau, K, mode, 60,
                                                     II, tr, nullptr, tau)
                                  .front,
                              mode == 'S'   ? "SINC"
                              : mode == 'L' ? "LINC"
                                            : "TOPUP",
                              K);
                    }
                    for (int q : {1, 3})
                        for (long long cap : {1LL, 3LL, 1000000LL}) {
                            Certificates CS;
                            HardBudgetInfo SI;
                            auto buy2 = [&](Bounds &BB, vector<pair<ll, ll>> &seeds,
                                            HardBudgetInfo &si) {
                                place_dichotomic(G, s, t, P, K, bounded, CS, cap);
                                BB = with_certificates(BB, CS.trees);
                                seeds = CS.seeds;
                            };
                            Bounds BS = B0;
                            check(run_search_hard_budget(G, s, t, BS, tau, q, buy2, 60, SI).front,
                                  "SAFE", K);
                        }
                }
            }
        }
    }
    printf("instances %lld nonempty %lld max_front %lld runs %lld failures %lld\n", inst, nonempty,
           maxfront, runs, fails);
    return fails ? 1 : 0;
}

// qtest N SEED
//
// The bucket queue must return the same keys as a binary heap on random sequences of operations.
static int cmd_qtest(int argc, char **argv) {
    long long N = atoll(argv[2]);
    mt19937_64 rng(atoll(argv[3]));
    long long bad = 0, ops = 0;
    for (long long it = 0; it < N; it++) {
        g_queue_heap = 0;
        OpenList A;
        g_queue_heap = 1;
        OpenList H;
        g_queue_heap = 0;
        ll scale = 1LL << (rng() % 41), last = rng() % 1000;
        int steps = 1 + rng() % 3000;
        if (rng() % 2) A.hint(last, last + scale * (1 + rng() % 5), 1 + rng() % 70000);
        for (int k = 0; k < steps; k++) {
            if (!A.empty() && rng() % 3 == 0) {
                Label a = A.pop_min(), h = H.pop_min();
                ops++;
                if (a.f1 != h.f1 || a.f2 != h.f2) bad++;
                last = a.f1;
            } else {
                ll f1 = (rng() % 20 == 0) ? max<ll>(0, last - (ll)(rng() % 50))
                                          : last + (ll)(rng() % (scale + 1));
                Label x{f1, (ll)(rng() % 100), 0, 0, (int)(rng() % 1000)};
                A.push(x);
                H.push(x);
            }
            if (A.size() != H.size()) bad++;
        }
        while (!A.empty()) {
            Label a = A.pop_min(), h = H.pop_min();
            ops++;
            if (a.f1 != h.f1 || a.f2 != h.f2) bad++;
        }
        if (!H.empty()) bad++;
    }
    printf("qtest runs=%lld pops=%lld mismatches=%lld\n", N, ops, bad);
    return bad != 0;
}

// profile GRAPH QUERIES K TIME_LIMIT
//
// Time spent in the open list, in the corner test and in building the trees (needs -DCERT_PROF).
static int cmd_prof(int argc, char **argv) {
#ifndef CERT_PROF
    fprintf(stderr, "build with -DCERT_PROF\n");
    return 1;
#else
    Graph G = load_graph(argv[2]);
    vector<pair<int, int>> Q = load_queries(argv[3]);
    int K = atoi(argv[4]);
    double tl = atof(argv[5]);
    unsigned long long ov = ~0ull;
    for (int i = 0; i < 100000; i++) {
        unsigned long long a = __rdtsc(), b = __rdtsc();
        ov = min(ov, b - a);
    }
    auto c0 = chrono::steady_clock::now();
    unsigned long long r0 = __rdtsc();
    while (chrono::duration<double>(chrono::steady_clock::now() - c0).count() < 0.2) {}
    double ghz = (__rdtsc() - r0) / 0.2e9;
    printf(
        "qid,n,m,K,rdtsc_ov,ghz,t_ideal,t_cert,boa_cyc,boa_pq,boa_pqops,boa_peak,boa_exp,boa_gen,"
        "cert_cyc,cert_pq,cert_pqops,cert_peak,cert_prune,cert_calls,cert_checks,cert_exp,cert_gen,"
        "front,settled_ideal,settled_cert\n");
    for (size_t qi = 0; qi < Q.size(); qi++) {
        int s = Q[qi].first, t = Q[qi].second;
        IdealPoint P;
        auto a0 = chrono::steady_clock::now();
        build_ideal_point(G, s, t, true, P);
        double t_ideal = chrono::duration<double>(chrono::steady_clock::now() - a0).count();
        if (!P.ok) continue;
        Bounds B0;
        B0.h1 = &P.T1;
        B0.h2 = &P.T2;
        counters = Counters();
        unsigned long long q0 = __rdtsc();
        SearchStats base = run_search(G, s, t, B0, false, {}, tl);
        unsigned long long boa_cyc = __rdtsc() - q0;
        Counters pb = counters;
        Certificates C;
        auto b0 = chrono::steady_clock::now();
        place_dichotomic(G, s, t, P, K, true, C);
        double t_cert = chrono::duration<double>(chrono::steady_clock::now() - b0).count();
        Bounds B = with_certificates(B0, C.trees);
        B.local = true;
        counters = Counters();
        q0 = __rdtsc();
        SearchStats R = run_search(G, s, t, B, true, C.seeds, tl);
        unsigned long long cert_cyc = __rdtsc() - q0;
        Counters pc = counters;
        if (R.front != base.front) {
            fprintf(stderr, "front mismatch q%zu\n", qi);
            return 2;
        }
        printf(
            "%zu,%d,%d,%d,%llu,%.4f,%.9f,%.9f,%llu,%llu,%llu,%zu,%lld,%lld,%llu,%llu,%llu,%zu,%llu,"
            "%llu,%lld,%lld,%lld,%zu,%lld,%lld\n",
            qi, G.n, G.m, K, ov, ghz, t_ideal, t_cert, boa_cyc, pb.pq, pb.pqops, pb.open_peak,
            base.expansions, base.generated, cert_cyc, pc.pq, pc.pqops, pc.open_peak, pc.prune,
            pc.calls, R.checks, R.expansions, R.generated, R.front.size(), P.settled, C.settled);
        fflush(stdout);
    }
    return 0;
#endif
}
