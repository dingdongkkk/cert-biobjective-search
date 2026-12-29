#pragma once

// certmos amortized, dynamic and one-to-all: work shared between queries.

#include "commands.hpp"

// amortized GRAPH QUERIES K TIME_LIMIT
//
// Many sources per target. The certificates are built once per target.
static int cmd_amortized(int argc, char **argv) {
    Graph G = load_graph(argv[2]);
    vector<pair<int, int>> Q = load_queries(argv[3]);
    int K = atoi(argv[4]);
    double tl = atof(argv[5]);
    auto [mean1, mean2] = mean_costs(G);
    double sc1 = mean1, sc2 = mean2;
    map<int, vector<int>> byT;
    for (auto &q : Q) byT[q.second].push_back(q.first);
    printf("t,s,variant,K,front,expansions,t_pre_target,t_search,match,timeout\n");
    for (auto &kv : byT) {
        int t = kv.first;
        auto t0 = chrono::steady_clock::now();
        Tree T1, T2;
        T1.a = 1;
        T1.b = 0;
        T2.a = 0;
        T2.b = 1;
        full_backward_search(G, t, T1);
        full_backward_search(G, t, T2);
        double th = secs(t0);
        t0 = chrono::steady_clock::now();
        vector<Tree> U;
        place_uniform(G, t, K, sc1, sc2, U);
        double tu = secs(t0);
        for (int s : kv.second) {
            if (T1.dist[s] >= INF) continue;
            Bounds B0;
            B0.h1 = &T1;
            B0.h2 = &T2;
            SearchStats base;
            double tbs = median_time([&] { base = run_search(G, s, t, B0, false, {}, tl); });
            base.t_search = tbs;
            printf("%d,%d,BOA,0,%zu,%lld,%.9f,%.9f,1,%d\n", t, s, base.front.size(),
                   base.expansions, th, base.t_search, (int)base.timeout);
            Bounds B = with_certificates(B0, U);
            vector<pair<ll, ll>> seeds;
            ll p1, p2;
            if (tree_path_cost(G, T1, s, t, p1, p2)) seeds.push_back({p1, p2});
            if (tree_path_cost(G, T2, s, t, p1, p2)) seeds.push_back({p1, p2});
            for (auto &T : U)
                if (tree_path_cost(G, T, s, t, p1, p2)) seeds.push_back({p1, p2});
            SearchStats R;
            double trs = median_time([&] { R = run_search(G, s, t, B, true, seeds, tl); });
            R.t_search = trs;
            int match = (!R.timeout && !base.timeout) ? (R.front == base.front) : -1;
            printf("%d,%d,CERT_UNI,%d,%zu,%lld,%.9f,%.9f,%d,%d\n", t, s, K, R.front.size(),
                   R.expansions, th + tu, R.t_search, match, (int)R.timeout);
        }
        fflush(stdout);
    }
    return 0;
}

// dynamic GRAPH TARGET SOURCES K BATCHES BATCH_SIZE SEED TIME_LIMIT
//
// Batches of random cost changes: recoveries, congestion and closures. After each batch the trees
// are rebuilt, repaired exactly, or repaired only where costs went down, and all sources are
// queried again.
static int cmd_dynamic(int argc, char **argv) {
    Graph G = load_graph(argv[2]);
    int t = atoi(argv[3]);
    auto srcs = load_queries(argv[4]);
    int K = atoi(argv[5]);
    int batches = atoi(argv[6]);
    int bsize = atoi(argv[7]);
    unsigned seed = atoi(argv[8]);
    double tl = atof(argv[9]);
    mt19937_64 rng(seed);
    auto U01 = [&] { return (rng() % 1000000) / 1e6; };
    auto [mean1, mean2] = mean_costs(G);
    double sc1 = mean1, sc2 = mean2;
    vector<ll> free1 = G.c1;
    for (int e = 0; e < G.m; e++) G.c1[e] = (ll)llround(free1[e] * (1.0 + 1.5 * U01()));
    pack_out_arcs(G);
    auto build = [&](vector<Tree> &W, int k) {
        W.clear();
        W.resize(2);
        W[0].a = 1;
        W[0].b = 0;
        W[1].a = 0;
        W[1].b = 1;
        full_backward_search(G, t, W[0]);
        full_backward_search(G, t, W[1]);
        if (k > 0) {
            vector<Tree> U;
            place_uniform(G, t, k, sc1, sc2, U);
            for (auto &x : U) W.push_back(x);
        }
    };

    vector<Tree> Binc, Blazy, Cinc, Clazy;
    build(Binc, 0);
    Blazy = Binc;
    build(Cinc, K);
    Clazy = Cinc;
    printf("batch,mode,t_update,t_queries,front_mismatch,expansions,ndec,ninc,nclose\n");
    for (int bt = 0; bt < batches; bt++) {
        vector<int> ch;
        vector<ll> o1, o2;
        int nd = 0, ni = 0, nc = 0;
        for (int i = 0; i < bsize; i++) {
            int e = rng() % G.m;
            ch.push_back(e);
            o1.push_back(G.c1[e]);
            o2.push_back(G.c2[e]);
            double u = U01();
            if (u < 0.5) {
                G.c1[e] = max(free1[e], (ll)llround(G.c1[e] * (0.3 + 0.5 * U01())));
                nd++;
            } else if (u < 0.9) {
                G.c1[e] = (ll)llround(G.c1[e] * (1.0 + 2.0 * U01()));
                ni++;
            } else {
                G.c1[e] = G.c1[e] * 50;
                nc++;
            }
        }
        pack_out_arcs(G);
        auto maintain = [&](vector<Tree> &W, bool lazy) {
            long long w = 0;
            for (auto &T : W) {
                vector<int> c2v;
                vector<ll> ow;
                for (size_t i = 0; i < ch.size(); i++) {
                    int e = ch[i];
                    ll nw = T.a * G.c1[e] + T.b * G.c2[e], w0 = T.a * o1[i] + T.b * o2[i];
                    if (!lazy || nw < w0) {
                        c2v.push_back(e);
                        ow.push_back(w0);
                    }
                }
                w += repair_tree(G, t, T, c2v, ow);
            }
            return w;
        };

        vector<Tree> Bref;
        build(Bref, 0);
        vector<vector<pair<ll, ll>>> ref(srcs.size());
        for (size_t q = 0; q < srcs.size(); q++) {
            Bounds Bf;
            Bf.h1 = &Bref[0];
            Bf.h2 = &Bref[1];
            if (Bref[0].dist[srcs[q].first] >= INF) continue;
            ref[q] = run_search(G, srcs[q].first, t, Bf, false, {}, tl).front;
        }
        auto run_queries = [&](vector<Tree> &W, bool cert, double &tq, int &mism, long long &exps) {
            tq = 0;
            mism = 0;
            exps = 0;
            for (size_t q = 0; q < srcs.size(); q++) {
                int s = srcs[q].first;
                if (Bref[0].dist[s] >= INF) continue;
                Bounds B;
                B.h1 = &W[0];
                B.h2 = &W[1];
                vector<pair<ll, ll>> seeds;
                if (cert) {
                    for (size_t k = 2; k < W.size(); k++) B.certs.push_back(&W[k]);
                    B.sort_by_angle();
                    ll p1, p2;
                    for (auto &T : W)
                        if (tree_path_cost(G, T, s, t, p1, p2)) seeds.push_back({p1, p2});
                }
                SearchStats R;
                double ts = median_time([&] { R = run_search(G, s, t, B, cert, seeds, tl); });
                tq += ts;
                exps += R.expansions;
                if (R.front != ref[q]) mism++;
            }
        };
        struct M {
            const char *name;
            vector<Tree> *W;
            bool cert;
            int mode;
        };
        vector<Tree> Brec, Crec;
        M ms[] = {{"BOA_RECOMPUTE", &Brec, false, 0}, {"BOA_EXACT", &Binc, false, 1},
                  {"BOA_LAZY", &Blazy, false, 2},     {"CERT_RECOMPUTE", &Crec, true, 0},
                  {"CERT_EXACT", &Cinc, true, 1},     {"CERT_LAZY", &Clazy, true, 2}};
        for (auto &m : ms) {
            auto t0 = chrono::steady_clock::now();
            if (m.mode == 0)
                build(*m.W, m.cert ? K : 0);
            else
                maintain(*m.W, m.mode == 2);
            double tu = secs(t0);
            double tq;
            int mism;
            long long ex;
            run_queries(*m.W, m.cert, tq, mism, ex);
            printf("%d,%s,%.9f,%.9f,%d,%lld,%d,%d,%d\n", bt, m.name, tu, tq, mism, ex, nd, ni, nc);
        }
        fflush(stdout);
    }
    return 0;
}

// one-to-all GRAPH QUERIES TIME_LIMIT [MAX_LABELS]
//
// One reverse bi-objective Dijkstra per target against one BOA* search per source.
static int cmd_bda(int argc, char **argv) {
    Graph G = load_graph(argv[2]);
    vector<pair<int, int>> Q = load_queries(argv[3]);
    double tl = atof(argv[4]);
    long long maxlab = argc > 5 ? atoll(argv[5]) : 150000000LL;
    map<int, vector<int>> byT;
    for (auto &q : Q) byT[q.second].push_back(q.first);
    printf("t,nsrc,t_bda,perm_labels,gen_labels,status,t_boa_total,t_trees,mismatch\n");
    for (auto &kv : byT) {
        int t = kv.first;
        auto &S = kv.second;
        vector<int> sidx(G.n, -1);
        for (size_t i = 0; i < S.size(); i++) sidx[S[i]] = (int)i;
        vector<vector<pair<ll, ll>>> F(S.size());
        auto t0 = chrono::steady_clock::now();
        vector<ll> g2min(G.n, INF);
        struct BL {
            ll g1, g2;
            int v;
        };
        struct BC {
            bool operator()(const BL &x, const BL &y) const {
                return x.g1 > y.g1 || (x.g1 == y.g1 && x.g2 > y.g2);
            }
        };
        priority_queue<BL, vector<BL>, BC> pq;
        pq.push({0, 0, t});
        long long perm = 0, gen = 1;
        int status = 0;
        long long it = 0;
        while (!pq.empty()) {
            if ((++it & 0xFFFF) == 0 && secs(t0) > tl) {
                status = 1;
                break;
            }
            if ((long long)pq.size() > maxlab) {
                status = 2;
                break;
            }
            BL x = pq.top();
            pq.pop();
            if (x.g2 >= g2min[x.v]) continue;
            g2min[x.v] = x.g2;
            perm++;
            if (sidx[x.v] >= 0) F[sidx[x.v]].push_back({x.g1, x.g2});
            for (int k = G.in_begin[x.v]; k < G.in_begin[x.v + 1]; k++) {
                int e = G.in_arc[k], u = G.tail[e];
                ll n2 = x.g2 + G.c2[e];
                if (n2 >= g2min[u]) continue;
                pq.push({x.g1 + G.c1[e], n2, u});
                gen++;
            }
        }
        double tbda = secs(t0);
        {
            decltype(pq) e;
            pq.swap(e);
        }

        auto t1 = chrono::steady_clock::now();
        Tree T1, T2;
        T1.a = 1;
        T1.b = 0;
        T2.a = 0;
        T2.b = 1;
        full_backward_search(G, t, T1);
        full_backward_search(G, t, T2);
        double ttrees = secs(t1), tboa = ttrees;
        int mism = 0;
        for (size_t i = 0; i < S.size(); i++) {
            int s = S[i];
            if (T1.dist[s] >= INF) continue;
            Bounds B0;
            B0.h1 = &T1;
            B0.h2 = &T2;
            SearchStats r;
            double ts = median_time([&] { r = run_search(G, s, t, B0, false, {}, tl); });
            tboa += ts;
            if (status == 0 && r.front != F[i]) mism++;
        }
        printf("%d,%zu,%.9f,%lld,%lld,%d,%.9f,%.9f,%d\n", t, S.size(), tbda, perm, gen, status,
               tboa, ttrees, mism);
        fflush(stdout);
    }
    return 0;
}
