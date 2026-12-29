#pragma once

// certmos static: one search per query, no reuse between queries.

#include "commands.hpp"

// static GRAPH QUERIES K_LIST K_ABLATION TIME_LIMIT [bounded|full] [local|all] [twophase]
//
// BOA* and CERT for every K in the list. At K_ABLATION also "seeds only" and "certificates only".
// "twophase" adds the LSDPF-style search, CERT with all supported points, and the two-phase method.
// CERT_ABOA=1 adds the single-weight rule of A-BOA*_eps.
static int cmd_static(int argc, char **argv) {
    Graph G = load_graph(argv[2]);
    vector<pair<int, int>> Q = load_queries(argv[3]);
    vector<int> Ks = parse_ints(argv[4]);
    int kab = atoi(argv[5]);
    double tl = atof(argv[6]);
    bool bounded = argc > 7 ? string(argv[7]) == "bounded" : true;
    bool local = argc > 8 ? string(argv[8]) != "all" : true;
    bool twophase = argc > 9 ? string(argv[9]) == "twophase" : false;
    printf(
        "qid,s,t,variant,K,front,expansions,generated,pruned_cert,checks,dijkstras,settled,t_pre,t_"
        "search,t_total,match,timeout,"
        "A1,A2,B1,B2,hops1,hops2,h1s,h2s\n");
    for (size_t qi = 0; qi < Q.size(); qi++) {
        int s = Q[qi].first, t = Q[qi].second;
        IdealPoint P;
        double t_pre = median_time([&] {
            P = IdealPoint();
            build_ideal_point(G, s, t, bounded, P);
        });
        if (!P.ok) continue;
        int hops1 = 0, hops2 = 0;
        for (int v = s; v != t; v = G.head[P.T1.next_arc[v]]) hops1++;
        for (int v = s; v != t; v = G.head[P.T2.next_arc[v]]) hops2++;
        Bounds B0;
        B0.h1 = &P.T1;
        B0.h2 = &P.T2;
        SearchStats base;
        double tb = median_time([&] { base = run_search(G, s, t, B0, false, {}, tl); });
        base.t_search = tb;
        auto emit = [&](const char *name, int K, const SearchStats &R, int dij, long long settled,
                        double tpre) {
            int match = (!R.timeout && !base.timeout) ? (R.front == base.front) : -1;
            printf(
                "%zu,%d,%d,%s,%d,%zu,%lld,%lld,%lld,%lld,%d,%lld,%.9f,%.9f,%.9f,%d,%d,%lld,%lld,%"
                "lld,%lld,%d,%d,%lld,%lld\n",
                qi, s, t, name, K, R.front.size(), R.expansions, R.generated, R.pruned, R.checks,
                dij, settled, tpre, R.t_search, tpre + R.t_search, match, (int)R.timeout, P.A1,
                P.A2, P.B1, P.B2, hops1, hops2, P.T1.dist[s], P.T2.dist[s]);
        };
        emit("BOA", 0, base, 2, P.settled, t_pre);
        if (base.timeout) {
            fflush(stdout);
            continue;
        }
        for (int K : Ks) {
            Certificates C;
            double tc = median_time([&] {
                C = Certificates();
                place_dichotomic(G, s, t, P, K, bounded, C);
            });
            Bounds B = with_certificates(B0, C.trees);
            B.local = local;
            SearchStats R;
            double ts = median_time([&] { R = run_search(G, s, t, B, true, C.seeds, tl); });
            R.t_search = ts;
            emit("CERT", K, R, 2 + C.dijkstras, P.settled + C.settled, t_pre + tc);
            if (getenv("CERT_TAILS")) {
                vector<const Tree *> tails{&P.T1, &P.T2};
                SearchStats RT;
                double tt2 = median_time(
                    [&] { RT = run_search(G, s, t, B, true, C.seeds, tl, INF, INF, &tails); });
                RT.t_search = tt2;
                emit("CERT_T", K, RT, 2 + C.dijkstras, P.settled + C.settled, t_pre + tc);
            }
            if (K == kab) {
                SearchStats R2;
                double t2 = median_time([&] { R2 = run_search(G, s, t, B0, true, C.seeds, tl); });
                R2.t_search = t2;
                emit("SEEDS_ONLY", K, R2, 2 + C.dijkstras, P.settled + C.settled, t_pre + tc);
                SearchStats R3;
                double t3 = median_time([&] { R3 = run_search(G, s, t, B, true, {}, tl); });
                R3.t_search = t3;
                emit("HS_ONLY", K, R3, 2 + C.dijkstras, P.settled + C.settled, t_pre + tc);
            }
        }
        if (getenv("CERT_ABOA")) {
            // Weight (1, 1) with a truncated tree, the same with a full tree, and the weight normal
            // to the segment between the extreme solutions. The only seeds are the two extreme
            // solutions.
            vector<pair<ll, ll>> sd{{P.A1, P.A2}, {P.B1, P.B2}};
            KnownSet S2;
            for (auto &p : sd) S2.insert(p.first, p.second);
            bool open_seg = P.A1 < P.B1 && P.A2 > P.B2;
            for (int cfg = 0; cfg < 3; cfg++) {
                bool full = cfg == 1;
                ll wa = 1, wb = 1;
                if (cfg == 2 && open_seg) {
                    wa = P.A2 - P.B2;
                    wb = P.B1 - P.A1;
                    ll g = gcd_ll(wa, wb);
                    wa /= g;
                    wb /= g;
                }
                Tree T;
                double tw = 0;
                if (open_seg)
                    tw = median_time([&] {
                        T = Tree();
                        T.a = wa;
                        T.b = wb;
                        init_tree(G, t, T);
                        if (full)
                            extend_tree(G, T, INF);
                        else {
                            extend_tree(G, T, INF, s);
                            extend_tree(G, T, corner_cap(S2.S, wa, wb));
                        }
                    });
                Bounds B = B0;
                if (open_seg) B.certs.push_back(&T);
                B.sort_by_angle();
                B.local = false;
                SearchStats R;
                double ts = median_time([&] { R = run_search(G, s, t, B, true, sd, tl); });
                R.t_search = ts;
                emit(cfg == 0   ? "ABOA1"
                     : cfg == 1 ? "ABOA1F"
                                : "ABOAN",
                     1, R, 2 + (open_seg ? 1 : 0), P.settled + (open_seg ? T.settled : 0),
                     t_pre + tw);
            }
        }
        if (twophase) {
            if (!getenv("CERT_NO_LSDPF")) {
                // Fixed grid of weighted searches as seeds and tails, ideal point as the only
                // bound.
                double sc1 = 0, sc2 = 0;
                sc1 = max<ll>(1, P.B1 - P.A1);
                sc2 = max<ll>(1, P.A2 - P.B2);
                vector<Tree> U;
                double tu = median_time([&] {
                    U.assign(kab, Tree());
                    for (int k = 0; k < kab; k++) {
                        double th = (k + 1) * (M_PI / 2) / (kab + 1);
                        ll a = llround(1000.0 * cos(th) * sc2 / (sc1 + sc2)) + 1,
                           b = llround(1000.0 * sin(th) * sc1 / (sc1 + sc2)) + 1;
                        U[k].a = a;
                        U[k].b = b;
                        init_tree(G, t, U[k]);
                        extend_tree(G, U[k], INF);
                    }
                });
                vector<pair<ll, ll>> sd{{P.A1, P.A2}, {P.B1, P.B2}};
                ll p1, p2;
                for (auto &T : U)
                    if (tree_path_cost(G, T, s, t, p1, p2)) sd.push_back({p1, p2});
                vector<const Tree *> tails{&P.T1, &P.T2};
                for (auto &T : U) tails.push_back(&T);
                long long st = 0;
                for (auto &T : U) st += T.settled;
                SearchStats RL;
                double tl2 = median_time(
                    [&] { RL = run_search(G, s, t, B0, true, sd, tl, INF, INF, &tails); });
                RL.t_search = tl2;
                emit("LSDPF", kab, RL, 2 + kab, P.settled + st, t_pre + tu);
            }

            // Phase 1: all supported points.
            const int KMAX = 400;
            Certificates C;
            double tc = median_time([&] {
                C = Certificates();
                place_dichotomic(G, s, t, P, KMAX, bounded, C);
            });
            KnownSet Sup;
            for (auto &p : C.seeds) Sup.insert(p.first, p.second);

            Bounds B = with_certificates(B0, C.trees);
            B.local = local;
            SearchStats R;
            double ts = median_time([&] { R = run_search(G, s, t, B, true, C.seeds, tl); });
            R.t_search = ts;
            emit("CERT_ALL", (int)C.dijkstras, R, 2 + C.dijkstras, P.settled + C.settled,
                 t_pre + tc);

            // Phase 2: one BOA* search per triangle, inside its box.
            SearchStats TP;
            double ttp = median_time([&] {
                TP = SearchStats();
                KnownSet F;
                for (auto &p : Sup.S) F.insert(p.first, p.second);
                for (size_t j = 0; j + 1 < Sup.S.size(); j++) {
                    auto r =
                        run_search(G, s, t, B0, false, {}, tl, Sup.S[j + 1].first, Sup.S[j].second);
                    TP.expansions += r.expansions;
                    TP.generated += r.generated;
                    TP.timeout |= r.timeout;
                    for (auto &p : r.front) F.insert(p.first, p.second);
                }
                TP.front = F.S;
            });
            TP.t_search = ttp;
            emit("TWOPHASE", (int)C.dijkstras, TP, 2 + C.dijkstras, P.settled + C.settled,
                 t_pre + tc);

            // The same, pruned with the weighted-sum bound of the triangle as well.
            SearchStats TW;
            long long tri_used = 0;
            double ttw = median_time([&] {
                TW = SearchStats();
                tri_used = 0;
                KnownSet F;
                for (auto &p : Sup.S) F.insert(p.first, p.second);
                for (size_t j = 0; j + 1 < Sup.S.size(); j++) {
                    ll na = Sup.S[j].second - Sup.S[j + 1].second,
                       nb = Sup.S[j + 1].first - Sup.S[j].first, g = gcd_ll(na, nb);
                    na /= g;
                    nb /= g;
                    const Tree *tri = nullptr;
                    for (auto &T : C.trees)
                        if (T.a == na && T.b == nb) {
                            tri = &T;
                            break;
                        }
                    if (tri) tri_used++;
                    auto r = run_search(G, s, t, B0, false, {Sup.S[j], Sup.S[j + 1]}, tl,
                                        Sup.S[j + 1].first, Sup.S[j].second, nullptr, tri);
                    TW.expansions += r.expansions;
                    TW.generated += r.generated;
                    TW.pruned += r.pruned;
                    TW.timeout |= r.timeout;
                    for (auto &p : r.front) F.insert(p.first, p.second);
                }
                TW.front = F.S;
            });
            TW.t_search = ttw;
            TW.checks = tri_used;
            fprintf(stderr, "TPWS q=%zu triangles=%zu with_tree=%lld\n", qi,
                    Sup.S.size() ? Sup.S.size() - 1 : 0, tri_used);
            emit("TWOPHASE_WS", (int)C.dijkstras, TW, 2 + C.dijkstras, P.settled + C.settled,
                 t_pre + tc);
        }
        fflush(stdout);
    }
    return 0;
}
