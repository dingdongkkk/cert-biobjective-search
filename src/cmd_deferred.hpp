#pragma once

// certmos deferred, incremental and race.

#include <array>
#include <thread>

#include "commands.hpp"

// deferred GRAPH QUERIES K_LIST BETA_LIST TIME_LIMIT [Q]
//
// BOA*, CERT bought up front, and deferred CERT that buys after beta * K * S expansions, where S is
// the number of vertices one ideal-point search settles. Q > 0 adds the hard-budget variant.
// FRONT_DIR=dir writes the BOA* fronts to dir/q0.txt, dir/q1.txt, ...
static int cmd_deferred(int argc, char **argv) {
    Graph G = load_graph(argv[2]);
    vector<pair<int, int>> Q = load_queries(argv[3]);
    vector<int> Ks = parse_ints(argv[4]);
    vector<double> betas = parse_doubles(argv[5]);
    double tl = atof(argv[6]);
    int qsafe = argc > 7 ? atoi(argv[7]) : 0;
    const char *fdir = getenv("FRONT_DIR");
    printf(
        "qid,s,t,variant,K,beta,front,expansions,exp_before,switched,dijkstras,t_pre,t_buy,t_"
        "search,t_total,match,timeout,winner,work\n");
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
        auto emit = [&](const char *name, int K, double beta, const SearchStats &R, long long eb,
                        int sw, int dij, double tbuy, double ts, int winner = 0,
                        long long work = 0) {
            int match = (!R.timeout && !base.timeout) ? (R.front == base.front) : -1;
            printf("%zu,%d,%d,%s,%d,%.2f,%zu,%lld,%lld,%d,%d,%.9f,%.9f,%.9f,%.9f,%d,%d,%d,%lld\n",
                   qi, s, t, name, K, beta, R.front.size(), R.expansions, eb, sw, dij, t_pre, tbuy,
                   ts, t_pre + ts, match, (int)R.timeout, winner, work);
        };
        emit("BOA", 0, 0, base, 0, 0, 2, 0, tb);
        if (fdir && !base.timeout) {
            string fp = string(fdir) + "/q" + to_string(qi) + ".txt";
            FILE *ff = fopen(fp.c_str(), "w");
            for (auto &p : base.front) fprintf(ff, "%lld %lld\n", p.first, p.second);
            fclose(ff);
        }
        if (base.timeout) {
            fflush(stdout);
            continue;
        }
        long long per_tree = max<long long>(1, P.settled / 2);
        for (int K : Ks) {
            Certificates C;
            double tc = median_time([&] {
                C = Certificates();
                place_dichotomic(G, s, t, P, K, true, C);
            });
            Bounds B = with_certificates(B0, C.trees);
            SearchStats R;
            double ts = median_time([&] { R = run_search(G, s, t, B, true, C.seeds, tl); });
            emit("CERT", K, 0, R, 0, 1, 2 + C.dijkstras, tc, tc + ts);
            for (double beta : betas) {
                long long tau = (long long)llround(beta * K * per_tree);
                Certificates CD;
                DeferInfo DI;
                SearchStats RD;
                double td = median_time([&] {
                    CD = Certificates();
                    Bounds BD = B0;
                    auto buy = [&](Bounds &BB, vector<pair<ll, ll>> &seeds, DeferInfo &di) {
                        place_dichotomic(G, s, t, P, K, true, CD);
                        BB = with_certificates(BB, CD.trees);
                        seeds = CD.seeds;
                        di.dijkstras = CD.dijkstras;
                        di.settled = CD.settled;
                    };
                    RD = run_search_deferred(G, s, t, BD, tau, buy, tl, DI);
                });
                emit("DEFER", K, beta, RD, DI.exp_before, DI.switched, 2 + DI.dijkstras, DI.t_buy,
                     td);
                if (qsafe > 0) {
                    long long cap = max<long long>(1, (long long)llround(tau / beta));
                    Certificates CS;
                    HardBudgetInfo SI;
                    SearchStats RS;
                    double tsf = median_time([&] {
                        CS = Certificates();
                        Bounds BS = B0;
                        auto buy = [&](Bounds &BB, vector<pair<ll, ll>> &seeds,
                                       HardBudgetInfo &si) {
                            place_dichotomic(G, s, t, P, K, true, CS, cap);
                            BB = with_certificates(BB, CS.trees);
                            seeds = CS.seeds;
                            si.dijkstras = CS.dijkstras;
                            si.settled = CS.settled;
                        };
                        RS = run_search_hard_budget(G, s, t, BS, tau, qsafe, buy, tl, SI);
                    });
                    emit("SAFE", K, beta, RS, RS.generated, SI.switched, 2 + SI.dijkstras, 0, tsf,
                         SI.winner, SI.work);
                }
            }
        }
        fflush(stdout);
    }
    return 0;
}

// incremental GRAPH QUERIES K_LIST BETA_LIST TIME_LIMIT
//
// Compares one-off deferral (DEFER) with buying one certificate at a time: at the source (SINC), at
// the current label (LINC), or DEFER first and labels afterwards (TOPUP). CERT_WLOG=1 prints the
// weights.
static int cmd_inc(int argc, char **argv) {
    Graph G = load_graph(argv[2]);
    vector<pair<int, int>> Q = load_queries(argv[3]);
    vector<int> Ks = parse_ints(argv[4]);
    vector<double> betas = parse_doubles(argv[5]);
    double tl = atof(argv[6]);
    bool wl = getenv("CERT_WLOG") != nullptr;
    printf(
        "qid,s,t,variant,K,beta,front,expansions,ncert,settled,attempts,exp_first,t_pre,t_run,t_"
        "total,match,timeout\n");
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
        auto emit = [&](const char *name, int K, double beta, const SearchStats &R, int nc,
                        long long settled, long long att, long long ef, double trun) {
            int match = (!R.timeout && !base.timeout) ? (R.front == base.front) : -1;
            printf("%zu,%d,%d,%s,%d,%.2f,%zu,%lld,%d,%lld,%lld,%lld,%.9f,%.9f,%.9f,%d,%d\n", qi, s,
                   t, name, K, beta, R.front.size(), R.expansions, nc, settled, att, ef, t_pre,
                   trun, t_pre + trun, match, (int)R.timeout);
        };
        emit("BOA", 0, 0, base, 0, 0, 0, -1, tb);
        if (base.timeout) {
            fflush(stdout);
            continue;
        }
        long long per_tree = max<long long>(1, P.settled / 2);
        for (int K : Ks) {
            Certificates C;
            double tc = median_time([&] {
                C = Certificates();
                place_dichotomic(G, s, t, P, K, true, C);
            });
            Bounds B = with_certificates(B0, C.trees);
            SearchStats R;
            double ts = median_time([&] { R = run_search(G, s, t, B, true, C.seeds, tl); });
            emit("CERT", K, 0, R, C.dijkstras, C.settled, 0, 0, tc + ts);
            for (double beta : betas) {
                long long tau = (long long)llround(beta * K * per_tree),
                          tau1 = max<long long>(1, (long long)llround(beta * per_tree));
                Certificates CD;
                DeferInfo DI;
                SearchStats RD;
                double td = median_time([&] {
                    CD = Certificates();
                    Bounds BD = B0;
                    auto buy = [&](Bounds &BB, vector<pair<ll, ll>> &seeds, DeferInfo &di) {
                        place_dichotomic(G, s, t, P, K, true, CD);
                        BB = with_certificates(BB, CD.trees);
                        seeds = CD.seeds;
                        di.dijkstras = CD.dijkstras;
                        di.settled = CD.settled;
                    };
                    RD = run_search_deferred(G, s, t, BD, tau, buy, tl, DI);
                });
                emit("DEFER", K, beta, RD, DI.dijkstras, DI.settled, 0,
                     DI.switched ? DI.exp_before : -1, td);
                for (char mode : {'S', 'L', 'T'}) {
                    IncrementalInfo II;
                    SearchStats RI;
                    vector<Tree> trees;
                    vector<pair<ll, ll>> wlog;
                    const char *nm = mode == 'S' ? "SINC" : mode == 'L' ? "LINC" : "TOPUP";
                    double ti = median_time([&] {
                        wlog.clear();
                        RI = run_search_incremental(G, s, t, P, tau1, K, mode, tl, II, trees, &wlog,
                                                    tau);
                    });
                    emit(nm, K, beta, RI, II.ncert, II.settled, II.attempts, II.exp_first, ti);
                    if (wl) {
                        fprintf(stderr, "q=%zu %s K=%d beta=%.2f weights:", qi, nm, K, beta);
                        for (auto &w : wlog) fprintf(stderr, " (%lld,%lld)", w.first, w.second);
                        fprintf(stderr, "\n");
                    }
                }
            }
        }
        fflush(stdout);
    }
    return 0;
}

// race GRAPH FILE TIME_LIMIT, with lines "query s t K" in FILE
//
// BOA* and CERT(K) on two threads; whoever finishes first stops the other.
static int cmd_race(int argc, char **argv) {
    Graph G = load_graph(argv[2]);
    double tl = atof(argv[4]);
    vector<array<int, 4>> Q;
    {
        FILE *f = fopen(argv[3], "r");
        int a, b, c, d;
        while (fscanf(f, "%d %d %d %d", &a, &b, &c, &d) == 4) Q.push_back({a, b, c, d});
        fclose(f);
    }
    printf("qid,s,t,K,front,t_pre,t_boa,t_cert,t_race,winner,match\n");
    for (auto &qq : Q) {
        int qid = qq[0], s = qq[1], t = qq[2], K = qq[3];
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
        if (K == 0) {
            printf("%d,%d,%d,0,%zu,%.9f,%.9f,%.9f,%.9f,0,1\n", qid, s, t, base.front.size(), t_pre,
                   tb, tb, tb);
            fflush(stdout);
            continue;
        }
        SearchStats R;
        double tc = median_time([&] {
            Certificates C;
            place_dichotomic(G, s, t, P, K, true, C);
            Bounds B = with_certificates(B0, C.trees);
            R = run_search(G, s, t, B, true, C.seeds, tl);
        });
        int winner = 0;
        vector<pair<ll, ll>> rf;
        auto race_once = [&]() {
            atomic<bool> stop1(false), stop2(false);
            atomic<int> first(0);
            SearchStats r1, r2;
            double tans = 0;
            auto t0 = chrono::steady_clock::now();
            auto finish = [&](int who) {
                int z = 0;
                if (first.compare_exchange_strong(z, who)) {
                    tans = secs(t0);
                    if (who == 1)
                        stop2 = true;
                    else
                        stop1 = true;
                }
            };
            thread th1([&] {
                tl_stop = &stop1;
                r1 = run_search(G, s, t, B0, false, {}, tl);
                if (!r1.timeout) finish(1);
                tl_stop = nullptr;
            });
            thread th2([&] {
                tl_stop = &stop2;
                Certificates C;
                place_dichotomic(G, s, t, P, K, true, C);
                if (!stop2) {
                    Bounds B = with_certificates(B0, C.trees);
                    r2 = run_search(G, s, t, B, true, C.seeds, tl);
                    if (!r2.timeout && !stop2) finish(2);
                }
                tl_stop = nullptr;
            });
            th1.join();
            th2.join();
            winner = first.load();
            rf = winner == 1 ? r1.front : r2.front;
            return tans;
        };
        vector<double> ts;
        double tot = 0;
        do {
            double x = race_once();
            ts.push_back(x);
            tot += x;
        } while (tot < 0.05 && ts.size() < 7);
        sort(ts.begin(), ts.end());
        double tans = ts[ts.size() / 2];
        printf("%d,%d,%d,%d,%zu,%.9f,%.9f,%.9f,%.9f,%d,%d\n", qid, s, t, K, base.front.size(),
               t_pre, tb, tc, tans, winner, (int)(rf == base.front));
        fflush(stdout);
    }
    return 0;
}
