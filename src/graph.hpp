#pragma once

// Directed graph with two costs per arc, stored as forward and reverse adjacency arrays.

#include <climits>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <utility>
#include <vector>

using namespace std;
typedef long long ll;

static const ll INF = LLONG_MAX / 4;

struct Graph {
    int n = 0, m = 0;
    vector<int> tail, head;  // arc e goes from tail[e] to head[e]
    vector<ll> c1, c2;
    vector<int> out_begin, out_arc;  // arcs leaving v: out_arc[out_begin[v] .. out_begin[v+1])
    vector<int> in_begin, in_arc;    // same for arcs entering v

    struct OutArc {
        int v, e;
        ll c1, c2;
    };
    vector<OutArc> out;  // copy of the outgoing arcs in out_arc order, faster to scan
};

// Must be called again whenever arc costs change.
static void pack_out_arcs(Graph &G) {
    G.out.resize(G.m);
    for (int k = 0; k < G.m; k++) {
        int e = G.out_arc[k];
        G.out[k] = {G.head[e], e, G.c1[e], G.c2[e]};
    }
}

static void build_adjacency(Graph &G) {
    G.out_begin.assign(G.n + 1, 0);
    G.in_begin.assign(G.n + 1, 0);
    for (int e = 0; e < G.m; e++) {
        G.out_begin[G.tail[e] + 1]++;
        G.in_begin[G.head[e] + 1]++;
    }
    for (int i = 0; i < G.n; i++) {
        G.out_begin[i + 1] += G.out_begin[i];
        G.in_begin[i + 1] += G.in_begin[i];
    }
    G.out_arc.assign(G.m, 0);
    G.in_arc.assign(G.m, 0);
    vector<int> pf(G.out_begin.begin(), G.out_begin.end() - 1),
        pr(G.in_begin.begin(), G.in_begin.end() - 1);
    for (int e = 0; e < G.m; e++) {
        G.out_arc[pf[G.tail[e]]++] = e;
        G.in_arc[pr[G.head[e]]++] = e;
    }
    pack_out_arcs(G);
}

// File format: "n m", then one line "u v c1 c2" per arc. Vertices are numbered from 0.
static Graph load_graph(const string &path) {
    Graph G;
    FILE *f = fopen(path.c_str(), "r");
    if (!f) {
        fprintf(stderr, "cannot open %s\n", path.c_str());
        exit(1);
    }
    if (fscanf(f, "%d %d", &G.n, &G.m) != 2) exit(1);
    G.tail.resize(G.m);
    G.head.resize(G.m);
    G.c1.resize(G.m);
    G.c2.resize(G.m);
    for (int e = 0; e < G.m; e++)
        if (fscanf(f, "%d %d %lld %lld", &G.tail[e], &G.head[e], &G.c1[e], &G.c2[e]) != 4) exit(1);
    fclose(f);
    build_adjacency(G);
    return G;
}

// One "s t" pair per line.
static vector<pair<int, int>> load_queries(const string &p) {
    vector<pair<int, int>> q;
    FILE *f = fopen(p.c_str(), "r");
    int a, b;
    while (fscanf(f, "%d %d", &a, &b) == 2) q.push_back({a, b});
    fclose(f);
    return q;
}
