#pragma once

// certmos place and landmarks: other ways to get certificates.

#include "commands.hpp"

// place GRAPH QUERIES K TIME_LIMIT
//
// Dichotomic, uniform and random directions with the same number of certificates.
static int cmd_place(int argc, char **argv) {
    Graph G = load_graph(argv[2]);
    vector<pair<int, int>> Q = load_queries(argv[3]);
    int K = atoi(argv[4]);
    double tl = atof(argv[5]);
    printf(
        "qid,s,t,variant,K,front,expansions,checks,dijkstras,t_pre,t_buy,t_search,t_total,match,"
        "timeout\n");
    mt19937 rng(777);
    for (size_t qi = 0; qi < Q.size(); qi++) {
        int s = Q[qi].first, t = Q[qi].second;
        IdealPoint P;
        double t_pre = median_time([&] {
            P = IdealPoint();
            build_ideal_point(G, s, t, true, P);
        });
        if (!P.ok) continue;
        Bounds B0;
        B0.h1 = &P.T1;
        B0.h2 = &P.T2;
        SearchStats base;
        double tb = median_time([&] { base = run_search(G, s, t, B0, false, {}, tl); });
        auto emit = [&](const char *nm, const SearchStats &R, int dij, double tbuy, double ts) {
            int match = (!R.timeout && !base.timeout) ? (R.front == base.front) : -1;
            printf("%zu,%d,%d,%s,%d,%zu,%lld,%lld,%d,%.9f,%.9f,%.9f,%.9f,%d,%d\n", qi, s, t, nm, K,
                   R.front.size(), R.expansions, R.checks, dij, t_pre, tbuy, ts, t_pre + ts, match,
                   (int)R.timeout);
        };
        emit("BOA", base, 2, 0, tb);
        if (base.timeout) {
            fflush(stdout);
            continue;
        }
        {
            Certificates C;
            double tc = median_time([&] {
                C = Certificates();
                place_dichotomic(G, s, t, P, K, true, C);
            });
            Bounds B = with_certificates(B0, C.trees);
            SearchStats R;
            double ts = median_time([&] { R = run_search(G, s, t, B, true, C.seeds, tl); });
            emit("NISE", R, 2 + C.dijkstras, tc, tc + ts);
        }
        double sc1 = max<ll>(1, P.B1 - P.A1), sc2 = max<ll>(1, P.A2 - P.B2);
        for (int mode = 0; mode < 2; mode++) {
            vector<double> th(K);
            for (int k = 0; k < K; k++)
                th[k] = mode == 0 ? (k + 1) * (M_PI / 2) / (K + 1)
                                  : (0.02 + 0.96 * (rng() % 100000) / 100000.0) * (M_PI / 2);
            vector<Tree> U;
            vector<pair<ll, ll>> seeds;
            double tc = median_time([&] {
                U.assign(K, Tree());
                seeds = {{P.A1, P.A2}, {P.B1, P.B2}};
                for (int k = 0; k < K; k++) {
                    ll a = llround(1000.0 * cos(th[k]) * sc2 / max(sc1, sc2)),
                       b = llround(1000.0 * sin(th[k]) * sc1 / max(sc1, sc2));
                    if (a <= 0) a = 1;
                    if (b <= 0) b = 1;
                    ll g = gcd_ll(a, b);
                    U[k].a = a / g;
                    U[k].b = b / g;
                    full_backward_search(G, t, U[k]);
                    ll p1, p2;
                    if (tree_path_cost(G, U[k], s, t, p1, p2)) seeds.push_back({p1, p2});
                }
            });
            Bounds B = with_certificates(B0, U);
            SearchStats R;
            double ts = median_time([&] { R = run_search(G, s, t, B, true, seeds, tl); });
            emit(mode == 0 ? "UNIFORM" : "RANDOM", R, 2 + K, tc, tc + ts);
        }
        fflush(stdout);
    }
    return 0;
}

// landmarks GRAPH QUERIES LANDMARKS WEIGHTS TIME_LIMIT
//
// Certificates from precomputed landmark tables, without and with one A* seed per weight.
static int cmd_lm(int argc, char **argv) {
    Graph G = load_graph(argv[2]);
    vector<pair<int, int>> Q = load_queries(argv[3]);
    int nL = atoi(argv[4]), nW = atoi(argv[5]);
    double tl = atof(argv[6]);
    LandmarkTable D;
    auto t0 = chrono::steady_clock::now();
    build_landmarks(G, nL, nW, 12345, D);
    double tprep = secs(t0);
    double mem = 2.0 * nL * nW * G.n * 8 / 1e6;
    fprintf(stderr, "preprocessing %.3f s, %.1f MB, weights:", tprep, mem);
    for (int k = 0; k < nW; k++) fprintf(stderr, " (%lld,%lld)", D.wa[k], D.wb[k]);
    fprintf(stderr, "\n");
    printf(
        "qid,s,t,variant,K,front,expansions,checks,seed_settled,t_pre,t_buy,t_search,t_total,match,"
        "timeout,t_prep_graph\n");
    vector<LandmarkBound> C(nW);
    vector<Tree> T(nW);
    for (size_t qi = 0; qi < Q.size(); qi++) {
        int s = Q[qi].first, t = Q[qi].second;
        IdealPoint P;
        double t_pre = median_time([&] {
            P = IdealPoint();
            build_ideal_point(G, s, t, true, P);
        });
        if (!P.ok) continue;
        Bounds B0;
        B0.h1 = &P.T1;
        B0.h2 = &P.T2;
        SearchStats base;
        double tb = median_time([&] { base = run_search(G, s, t, B0, false, {}, tl); });
        auto emit = [&](const char *nm, int K, const SearchStats &R, long long ss, double tbuy,
                        double ts) {
            int match = (!R.timeout && !base.timeout) ? (R.front == base.front) : -1;
            printf("%zu,%d,%d,%s,%d,%zu,%lld,%lld,%lld,%.9f,%.9f,%.9f,%.9f,%d,%d,%.4f\n", qi, s, t,
                   nm, K, R.front.size(), R.expansions, R.checks, ss, t_pre, tbuy, ts, t_pre + ts,
                   match, (int)R.timeout, tprep);
        };
        emit("BOA", 0, base, 0, 0, tb);
        if (base.timeout) {
            fflush(stdout);
            continue;
        }
        {
            Certificates CB;
            double tc = median_time([&] {
                CB = Certificates();
                place_dichotomic(G, s, t, P, 8, true, CB);
            });
            Bounds B = with_certificates(B0, CB.trees);
            SearchStats R;
            double ts = median_time([&] { R = run_search(G, s, t, B, true, CB.seeds, tl); });
            emit("CERT", 8, R, 0, tc, tc + ts);
        }
        vector<pair<ll, ll>> ext = {{P.A1, P.A2}, {P.B1, P.B2}};
        for (int mode = 0; mode < 2; mode++) {
            SearchStats R;
            long long ss = 0;
            double tbuy = 0;
            double ts = median_time([&] {
                auto tb0 = chrono::steady_clock::now();
                ss = 0;
                Bounds B = B0;
                vector<pair<ll, ll>> seeds = ext;
                for (int k = 0; k < nW; k++) {
                    C[k].init(D, k, t, G.n);
                    T[k] = Tree();
                    T[k].a = D.wa[k];
                    T[k].b = D.wb[k];
                    T[k].landmark = &C[k];
                    B.certs.push_back(&T[k]);
                }
                B.sort_by_angle();
                if (mode == 1)
                    for (int k = 0; k < nW; k++) {
                        ll a = D.wa[k], b = D.wb[k];
                        const LandmarkBound &L = C[k];
                        auto pot = [&](int v) -> ll {
                            ll x = L.val(v);
                            ll h1 = P.T1.val(v), h2 = P.T2.val(v);
                            ll y = (h1 >= INF || h2 >= INF) ? INF : a * h1 + b * h2;
                            return max(x, y);
                        };
                        ll p1, p2;
                        if (astar_seed(G, s, t, a, b, pot, p1, p2, ss)) seeds.push_back({p1, p2});
                    }
                tbuy = secs(tb0);
                R = run_search(G, s, t, B, true, seeds, tl);
            });
            emit(mode ? "LM_SEED" : "LM_EXT", nW, R, ss, tbuy, ts);
        }
        fflush(stdout);
    }
    return 0;
}
