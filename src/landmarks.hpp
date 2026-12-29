#pragma once

// Landmark lower bounds (ALT, Goldberg and Harrelson) for weighted sums of the two costs.
// The tables are built once per graph, so a query gets its certificates without any backward
// search.

#include <cmath>
#include <functional>
#include <numeric>
#include <queue>
#include <random>

#include "graph.hpp"

typedef pair<ll, int> PLI;

struct LandmarkTable {
    int nL = 0, nW = 0;
    vector<int> land;
    vector<ll> wa, wb;
    // to[k * nL + l][v] = distance v -> landmark l under weight k; from = landmark l -> v
    vector<vector<ll>> to, from;
};

// Bound on the weighted distance v -> t for one weight, evaluated on demand and cached.
struct LandmarkBound {
    const LandmarkTable *D = nullptr;
    int w = 0, t = 0;
    ll a = 1, b = 0;
    mutable vector<ll> cache;
    mutable vector<int> stamp;
    mutable int cur = 0;
    vector<ll> tTo, tFrom;
    void init(const LandmarkTable &Dd, int ww, int tt, int n) {
        D = &Dd;
        w = ww;
        t = tt;
        a = Dd.wa[ww];
        b = Dd.wb[ww];
        if ((int)cache.size() != n) {
            cache.assign(n, 0);
            stamp.assign(n, 0);
            cur = 0;
        }
        cur++;
        tTo.resize(Dd.nL);
        tFrom.resize(Dd.nL);
        for (int l = 0; l < Dd.nL; l++) {
            tTo[l] = Dd.to[ww * Dd.nL + l][tt];
            tFrom[l] = Dd.from[ww * Dd.nL + l][tt];
        }
    }
    inline ll val(int v) const {
        if (stamp[v] == cur) return cache[v];
        ll best = 0;
        for (int l = 0; l < D->nL; l++) {
            const ll dv = D->to[w * D->nL + l][v], fv = D->from[w * D->nL + l][v];
            if (dv < INF && tTo[l] < INF && dv - tTo[l] > best) best = dv - tTo[l];
            if (tFrom[l] < INF && fv < INF && tFrom[l] - fv > best) best = tFrom[l] - fv;
            // t reaches the landmark but v does not, so v cannot reach t
            if (dv >= INF && tTo[l] < INF) {
                best = INF;
                break;
            }
        }
        stamp[v] = cur;
        cache[v] = best;
        return best;
    }
};

static void dijkstra_scalar(const Graph &G, int src, ll a, ll b, bool reverse, vector<ll> &d) {
    d.assign(G.n, INF);
    priority_queue<PLI, vector<PLI>, greater<PLI>> pq;
    d[src] = 0;
    pq.push({0, src});
    while (!pq.empty()) {
        auto [du, u] = pq.top();
        pq.pop();
        if (du != d[u]) continue;
        if (!reverse) {
            for (int k = G.out_begin[u]; k < G.out_begin[u + 1]; k++) {
                int e = G.out_arc[k], v = G.head[e];
                ll nd = du + a * G.c1[e] + b * G.c2[e];
                if (nd < d[v]) {
                    d[v] = nd;
                    pq.push({nd, v});
                }
            }
        } else {
            for (int k = G.in_begin[u]; k < G.in_begin[u + 1]; k++) {
                int e = G.in_arc[k], v = G.tail[e];
                ll nd = du + a * G.c1[e] + b * G.c2[e];
                if (nd < d[v]) {
                    d[v] = nd;
                    pq.push({nd, v});
                }
            }
        }
    }
}

// Landmarks are picked by farthest-point selection under the middle weight.
static void build_landmarks(const Graph &G, int nL, int nW, unsigned seed, LandmarkTable &D) {
    double s1 = 0, s2 = 0;
    for (int e = 0; e < G.m; e++) {
        s1 += G.c1[e];
        s2 += G.c2[e];
    }
    s1 = max(1e-9, s1 / G.m);
    s2 = max(1e-9, s2 / G.m);
    double sc = 0.5 * (s1 + s2);
    D.nL = nL;
    D.nW = nW;
    D.wa.resize(nW);
    D.wb.resize(nW);
    for (int k = 0; k < nW; k++) {
        double th = (k + 1) * (M_PI / 2) / (nW + 1);
        D.wa[k] = max<ll>(1, llround(100.0 * cos(th) * sc / s1));
        D.wb[k] = max<ll>(1, llround(100.0 * sin(th) * sc / s2));
        ll g = std::gcd(D.wa[k], D.wb[k]);
        D.wa[k] /= g;
        D.wb[k] /= g;
    }

    ll am = D.wa[nW / 2], bm = D.wb[nW / 2];
    mt19937 rng(seed);
    vector<ll> mind(G.n, INF), df, db;
    int cur = rng() % G.n;
    dijkstra_scalar(G, cur, am, bm, false, df);
    {
        ll best = -1;
        for (int v = 0; v < G.n; v++)
            if (df[v] < INF && df[v] > best) {
                best = df[v];
                cur = v;
            }
    }
    for (int l = 0; l < nL; l++) {
        D.land.push_back(cur);
        dijkstra_scalar(G, cur, am, bm, false, df);
        dijkstra_scalar(G, cur, am, bm, true, db);
        for (int v = 0; v < G.n; v++) {
            ll x = min(df[v], db[v]);
            if (x < mind[v]) mind[v] = x;
        }
        ll best = -1;
        int nxt = cur;
        for (int v = 0; v < G.n; v++)
            if (mind[v] < INF && mind[v] > best) {
                best = mind[v];
                nxt = v;
            }
        cur = nxt;
    }
    D.to.assign(nW * nL, {});
    D.from.assign(nW * nL, {});
    for (int k = 0; k < nW; k++)
        for (int l = 0; l < nL; l++) {
            dijkstra_scalar(G, D.land[l], D.wa[k], D.wb[k], true, D.to[k * nL + l]);
            dijkstra_scalar(G, D.land[l], D.wa[k], D.wb[k], false, D.from[k * nL + l]);
        }
}

// A* under a*c1 + b*c2 with potential `pot`. Returns the cost vector of the path it finds.
static bool astar_seed(const Graph &G, int s, int t, ll a, ll b, const function<ll(int)> &pot,
                       ll &p1, ll &p2, long long &settled) {
    static thread_local vector<ll> d;
    static thread_local vector<int> pe, stampv;
    static thread_local int st = 0;
    if ((int)d.size() != G.n) {
        d.assign(G.n, INF);
        pe.assign(G.n, -1);
        stampv.assign(G.n, 0);
        st = 0;
    }
    st++;
    auto D = [&](int v) -> ll { return stampv[v] == st ? d[v] : INF; };
    auto setd = [&](int v, ll x, int e) {
        stampv[v] = st;
        d[v] = x;
        pe[v] = e;
    };
    priority_queue<PLI, vector<PLI>, greater<PLI>> pq;
    setd(s, 0, -1);
    ll ps = pot(s);
    if (ps >= INF) return false;
    pq.push({ps, s});
    while (!pq.empty()) {
        auto [k, u] = pq.top();
        pq.pop();
        ll du = D(u);
        if (k != du + pot(u)) continue;
        settled++;
        if (u == t) break;
        for (int kk = G.out_begin[u]; kk < G.out_begin[u + 1]; kk++) {
            int e = G.out_arc[kk], v = G.head[e];
            ll nd = du + a * G.c1[e] + b * G.c2[e];
            if (nd < D(v)) {
                ll pv = pot(v);
                if (pv >= INF) continue;
                setd(v, nd, e);
                pq.push({nd + pv, v});
            }
        }
    }
    if (D(t) >= INF) return false;
    p1 = p2 = 0;
    int v = t;
    while (v != s) {
        int e = pe[v];
        p1 += G.c1[e];
        p2 += G.c2[e];
        v = G.tail[e];
    }
    return true;
}
