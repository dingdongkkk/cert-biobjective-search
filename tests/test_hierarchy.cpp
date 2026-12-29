// Placement on ties and collinear points, and the hierarchy of direction sets: with all k directions
// the search expands one label, with any one of them missing it expands 2^(n+1).

#undef NDEBUG
#include <cassert>

#include "../src/placement.hpp"

typedef pair<ll, ll> Point;

static void add_arc(Graph &G, int u, int v, ll a, ll b) {
    G.tail.push_back(u);
    G.head.push_back(v);
    G.c1.push_back(a);
    G.c2.push_back(b);
    G.m++;
}

// Parallel arcs with the given costs, in every order. The seeds must be the supported points.
static void check_placement(vector<Point> arcs, const vector<Point> &expected) {
    do {
        Graph G;
        G.n = 2;
        for (auto &p : arcs) add_arc(G, 0, 1, p.first, p.second);
        build_adjacency(G);
        for (bool bounded : {false, true}) {
            IdealPoint P;
            build_ideal_point(G, 0, 1, bounded, P);
            Certificates C;
            place_dichotomic(G, 0, 1, P, 16, bounded, C);
            KnownSet K;
            for (auto &p : C.seeds) K.insert(p.first, p.second);
            assert(K.S == expected);
        }
    } while (next_permutation(arcs.begin(), arcs.end()));
}

static void check_hierarchy(int n, int k) {
    ll M = 1LL << n, H = (k + 1) * M;
    Graph G;
    G.n = 2;
    add_arc(G, 0, 1, 0, H);
    add_arc(G, 0, 1, H, 0);
    for (int j = 1; j <= k; j++) {
        int v = G.n++;
        add_arc(G, 0, v, H - j * M, H - M);
        for (int i = 0; i <= n; i++) {
            ll step = i == n ? M + 1 : 1LL << i;
            int u = G.n++;
            add_arc(G, v, u, j * step, 0);
            add_arc(G, v, u, 0, step);
            v = u;
        }
        add_arc(G, v, 1, 0, 0);
    }
    build_adjacency(G);

    IdealPoint P;
    build_ideal_point(G, 0, 1, false, P);
    vector<Tree> trees(k);
    for (int j = 1; j <= k; j++) {
        trees[j - 1].a = 1;
        trees[j - 1].b = j;
        full_backward_search(G, 1, trees[j - 1]);
    }
    const vector<Point> front = {{0, H}, {H, 0}};
    for (int missing = 0; missing <= k; missing++) {  // 0 = none missing
        Bounds B;
        B.h1 = &P.T1;
        B.h2 = &P.T2;
        B.local = false;
        for (int j = 1; j <= k; j++)
            if (j != missing) B.certs.push_back(&trees[j - 1]);
        SearchStats R = run_search(G, 0, 1, B, true, front, 120);
        assert(!R.timeout && R.front == front);
        assert(R.expansions == (missing ? 2 * M : 1));
        printf("%d,%d,%d,%lld,%zu\n", n, k, missing, R.expansions, R.front.size());
    }
}

int main() {
    check_placement({{1, 4}, {1, 10}, {3, 3}, {10, 1}}, {{1, 4}, {3, 3}, {10, 1}});
    check_placement({{0, 2}, {1, 1}, {2, 0}}, {{0, 2}, {2, 0}});
    check_placement({{0, 0}, {0, 1}, {1, 0}}, {{0, 0}});
    printf("n,k,missing,expansions,front_size\n");
    for (int n = 2; n <= 16; n++)
        for (int k = 1; k <= 5; k++) check_hierarchy(n, k);
}
