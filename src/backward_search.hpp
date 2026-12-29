#pragma once

// Backward Dijkstra searches under a weighted sum a*c1 + b*c2.
// A search can be stopped early and continued later; the bounds it gives stay valid either way.

#include <atomic>
#include <functional>
#include <queue>
#include <string>
#include <tuple>

#include "graph.hpp"
#include "landmarks.hpp"

// Equal weighted distances are broken by the other cost, so that the two extreme trees end in
// Pareto-optimal paths. CERT_TIES=plain turns this off; most of the recorded runs used plain ties.
static inline bool break_ties() {
    static const bool on = [] {
        const char *s = getenv("CERT_TIES");
        return !(s && string(s) == "plain");
    }();
    return on;
}

struct Tree {
    ll a = 1, b = 0;       // weight of the search
    vector<ll> dist;       // weighted distance v -> t
    vector<int> next_arc;  // first arc on the path v -> t
    vector<char> done;     // settled
    using Entry = tuple<ll, ll, int>;
    priority_queue<Entry, vector<Entry>, greater<Entry>> pq;
    vector<ll> tie_cost;
    ll frontier = 0;  // lower bound for every vertex that is not settled
    long long settled = 0;
    vector<ll> path1, path2;                  // both costs of the tree path v -> t
    const LandmarkBound *landmark = nullptr;  // if set, bounds come from landmark tables instead

    inline ll val(int v) const {
        if (landmark) return landmark->val(v);
        return done[v] ? dist[v] : frontier;
    }
};

// Set in the threads of the two-core race so that the loser stops.
static thread_local const atomic<bool> *tl_stop = nullptr;

static inline bool stop_requested() {
    return tl_stop && tl_stop->load(memory_order_relaxed);
}

static void init_tree(const Graph &G, int t, Tree &T) {
    T.dist.assign(G.n, INF);
    T.next_arc.assign(G.n, -1);
    T.done.assign(G.n, 0);
    T.path1.assign(G.n, 0);
    T.path2.assign(G.n, 0);
    T.pq = {};
    T.tie_cost.assign(G.n, INF);
    T.tie_cost[t] = 0;
    T.dist[t] = 0;
    T.pq.push({0, 0, t});
    T.frontier = 0;
    T.settled = 0;
}

// Continue the search until vertex `until` is settled (if given), or until the next key is larger
// than key_limit, or until max_settle vertices are settled. Whatever is left unsettled has a true
// distance of at least T.frontier.
static void extend_tree(const Graph &G, Tree &T, ll key_limit, int until = -1,
                        long long max_settle = LLONG_MAX) {
    long long it = 0;
    while (true) {
        if ((++it & 0xFFF) == 0 && stop_requested()) {
            T.frontier = 0;
            return;
        }
        if (T.settled >= max_settle) {
            while (!T.pq.empty() &&
                   (T.done[get<2>(T.pq.top())] || get<0>(T.pq.top()) != T.dist[get<2>(T.pq.top())]))
                T.pq.pop();
            T.frontier = T.pq.empty() ? INF : get<0>(T.pq.top());
            return;
        }
        while (!T.pq.empty() &&
               (T.done[get<2>(T.pq.top())] || get<0>(T.pq.top()) != T.dist[get<2>(T.pq.top())]))
            T.pq.pop();
        if (T.pq.empty()) {
            T.frontier = INF;
            return;
        }
        if (until >= 0 ? (bool)T.done[until] : get<0>(T.pq.top()) > key_limit) {
            T.frontier = get<0>(T.pq.top());
            return;
        }
        auto [dv, sec, v] = T.pq.top();
        T.pq.pop();
        T.done[v] = 1;
        T.settled++;
        if (T.next_arc[v] >= 0) {
            int e = T.next_arc[v];
            T.path1[v] = G.c1[e] + T.path1[G.head[e]];
            T.path2[v] = G.c2[e] + T.path2[G.head[e]];
        }
        for (int k = G.in_begin[v]; k < G.in_begin[v + 1]; k++) {
            int e = G.in_arc[k], u = G.tail[e];
            if (T.done[u]) continue;
            ll w = T.a * G.c1[e] + T.b * G.c2[e];
            ll second = break_ties() ? sec + (T.b == 0 ? G.c2[e] : G.c1[e]) : 0;
            if (make_pair(dv + w, second) < make_pair(T.dist[u], T.tie_cost[u])) {
                T.dist[u] = dv + w;
                T.tie_cost[u] = second;
                T.next_arc[u] = e;
                T.pq.emplace(T.dist[u], second, u);
            }
        }
    }
}

static void full_backward_search(const Graph &G, int t, Tree &T) {
    init_tree(G, t, T);
    extend_tree(G, T, INF);
}

// Cost vector of the tree path s -> t. False if s cannot reach t.
static bool tree_path_cost(const Graph &G, const Tree &T, int s, int t, ll &p1, ll &p2) {
    p1 = p2 = 0;
    if (!T.done[s] || T.dist[s] >= INF) return false;
    int v = s, guard = 0;
    while (v != t) {
        int e = T.next_arc[v];
        if (e < 0 || ++guard > G.n + 5) return false;
        p1 += G.c1[e];
        p2 += G.c2[e];
        v = G.head[e];
    }
    return true;
}

// Repair a tree after the costs of some arcs have changed. If a tree arc got more expensive, the
// subtree behind it is thrown away and rebuilt; cheaper arcs are relaxed as usual.
static long long repair_tree(const Graph &G, int t, Tree &T, const vector<int> &changed,
                             const vector<ll> &oldw) {
    long long work = 0;

    vector<char> aff(G.n, 0);
    vector<int> affList;
    for (size_t i = 0; i < changed.size(); i++) {
        int e = changed[i];
        int u = G.tail[e];
        ll nw = T.a * G.c1[e] + T.b * G.c2[e];
        if (nw > oldw[i] && T.next_arc[u] == e && !aff[u]) {
            vector<int> st{u};
            aff[u] = 1;
            while (!st.empty()) {
                int x = st.back();
                st.pop_back();
                affList.push_back(x);
                work++;
                for (int k = G.in_begin[x]; k < G.in_begin[x + 1]; k++) {
                    int e2 = G.in_arc[k], y = G.tail[e2];
                    if (!aff[y] && T.next_arc[y] == e2) {
                        aff[y] = 1;
                        st.push_back(y);
                    }
                }
            }
        }
    }
    priority_queue<PLI, vector<PLI>, greater<PLI>> pq;
    for (int x : affList) {
        T.dist[x] = INF;
        T.next_arc[x] = -1;
        T.done[x] = 1;
    }
    for (int x : affList) {
        for (int k = G.out_begin[x]; k < G.out_begin[x + 1]; k++) {
            int e = G.out_arc[k], y = G.head[e];
            work++;
            if (aff[y] || T.dist[y] >= INF) continue;
            ll w = T.a * G.c1[e] + T.b * G.c2[e];
            if (T.dist[y] + w < T.dist[x]) {
                T.dist[x] = T.dist[y] + w;
                T.next_arc[x] = e;
            }
        }
        if (T.dist[x] < INF) pq.push({T.dist[x], x});
    }

    for (size_t i = 0; i < changed.size(); i++) {
        int e = changed[i];
        int u = G.tail[e], v = G.head[e];
        if (T.dist[v] >= INF) continue;
        ll w = T.a * G.c1[e] + T.b * G.c2[e];
        if (T.dist[v] + w < T.dist[u]) {
            T.dist[u] = T.dist[v] + w;
            T.next_arc[u] = e;
            T.done[u] = 1;
            pq.push({T.dist[u], u});
        }
    }
    while (!pq.empty()) {
        auto [dv, v] = pq.top();
        pq.pop();
        if (dv != T.dist[v]) continue;
        work++;
        for (int k = G.in_begin[v]; k < G.in_begin[v + 1]; k++) {
            int e = G.in_arc[k], u = G.tail[e];
            ll w = T.a * G.c1[e] + T.b * G.c2[e];
            if (dv + w < T.dist[u]) {
                T.dist[u] = dv + w;
                T.next_arc[u] = e;
                T.done[u] = 1;
                pq.push({T.dist[u], u});
            }
        }
    }
    return work;
}
