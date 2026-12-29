#pragma once

// Ideal point, and the choice of weights for the certificates.

#include <cmath>

#include "search.hpp"

static ll gcd_ll(ll a, ll b) {
    while (b) {
        ll t = a % b;
        a = b;
        b = t;
    }
    return a < 0 ? -a : a;
}

struct Certificates {
    vector<Tree> trees;
    vector<pair<ll, ll>> seeds;
    double t_build = 0;
    int dijkstras = 0;
    long long settled = 0;
};

// Searches under c1 alone and c2 alone. A and B are the two extreme solutions they find.
struct IdealPoint {
    Tree T1, T2;
    ll A1 = 0, A2 = 0, B1 = 0, B2 = 0;
    bool ok = false;
    double t = 0;
    long long settled = 0;
};

// With `bounded`, both searches stop as soon as no useful label can lie behind their frontier.
static void build_ideal_point(const Graph &G, int s, int t, bool bounded, IdealPoint &P) {
    auto t0 = chrono::steady_clock::now();
    P.T1.a = 1;
    P.T1.b = 0;
    P.T2.a = 0;
    P.T2.b = 1;
    init_tree(G, t, P.T1);
    init_tree(G, t, P.T2);
    if (!bounded) {
        extend_tree(G, P.T1, INF);
        extend_tree(G, P.T2, INF);
    } else {
        extend_tree(G, P.T1, INF, s);
        extend_tree(G, P.T2, INF, s);
    }
    P.ok = tree_path_cost(G, P.T1, s, t, P.A1, P.A2) && tree_path_cost(G, P.T2, s, t, P.B1, P.B2);
    if (P.ok && bounded) {
        extend_tree(G, P.T1, max(P.B1, P.A1));
        extend_tree(G, P.T2, max(P.A2, P.B2));
    }
    P.settled = P.T1.settled + P.T2.settled;
    P.t = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
}

// Dichotomic placement. Start with the segment between the two extreme solutions, search along its
// normal, split it at the solution found, and go on with the widest open segment until K searches
// are used up or nothing is open.
static void place_dichotomic(const Graph &G, int s, int t, const IdealPoint &P, int K, bool bounded,
                             Certificates &C, long long settle_cap = LLONG_MAX) {
    auto t0 = chrono::steady_clock::now();
    C.trees.clear();
    C.seeds.clear();
    C.trees.reserve(K);
    if (!P.ok) return;
    KnownSet S0;
    S0.insert(P.A1, P.A2);
    S0.insert(P.B1, P.B2);
    C.seeds.push_back({P.A1, P.A2});
    C.seeds.push_back({P.B1, P.B2});
    vector<pair<pair<ll, ll>, pair<ll, ll>>> segs;
    if (P.A1 < P.B1 && P.A2 > P.B2) segs.push_back({{P.A1, P.A2}, {P.B1, P.B2}});
    long long settled = 0;
    while ((int)C.trees.size() < K && !segs.empty() && settled < settle_cap) {
        size_t best = 0;
        __int128 bw = -1;
        for (size_t i = 0; i < segs.size(); i++) {
            __int128 w = (__int128)(segs[i].second.first - segs[i].first.first) *
                         (__int128)(segs[i].first.second - segs[i].second.second);
            if (w > bw) {
                bw = w;
                best = i;
            }
        }
        auto sg = segs[best];
        segs.erase(segs.begin() + best);
        ll P1 = sg.first.first, P2 = sg.first.second, Q1 = sg.second.first, Q2 = sg.second.second;
        ll a = P2 - Q2, b = Q1 - P1, g = gcd_ll(a, b);
        a /= g;
        b /= g;
        C.trees.emplace_back();
        Tree &T = C.trees.back();
        T.a = a;
        T.b = b;
        init_tree(G, t, T);
        long long left = settle_cap == LLONG_MAX ? LLONG_MAX : settle_cap - settled;
        if (bounded) {
            extend_tree(G, T, INF, s, left);
            extend_tree(G, T, corner_cap(S0.S, a, b), -1, left);
        } else
            extend_tree(G, T, INF, -1, left);
        settled += T.settled;
        C.dijkstras++;
        ll R1, R2;
        if (!tree_path_cost(G, T, s, t, R1, R2)) continue;
        C.seeds.push_back({R1, R2});
        S0.insert(R1, R2);
        if (a * R1 + b * R2 < a * P1 + b * P2 && R1 > P1 && R1 < Q1) {
            segs.push_back({{P1, P2}, {R1, R2}});
            segs.push_back({{R1, R2}, {Q1, Q2}});
        }
    }
    C.settled = settled;
    C.t_build = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
}

// K directions at equal angles. They depend only on the target, so many sources can share them.
static void place_uniform(const Graph &G, int t, int K, double sc1, double sc2,
                          vector<Tree> &trees) {
    trees.assign(K, Tree());
    for (int k = 0; k < K; k++) {
        double th = (k + 1) * (M_PI / 2) / (K + 1);

        ll a = llround(1000.0 * cos(th) / sc1 * sc2), b = llround(1000.0 * sin(th));
        if (a <= 0) a = 1;
        if (b <= 0) b = 1;
        ll g = gcd_ll(a, b);
        a /= g;
        b /= g;
        trees[k].a = a;
        trees[k].b = b;
        full_backward_search(G, t, trees[k]);
    }
}
