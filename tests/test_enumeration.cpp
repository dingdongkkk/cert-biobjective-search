// On 100,000 small random graphs: the seeds of a complete placement are exactly the extreme supported
// points, and CERT returns the front found by listing all simple paths.

#undef NDEBUG
#include <cassert>
#include <set>

#include "../src/placement.hpp"

typedef pair<ll, ll> Point;

static void add_arc(Graph &G, int u, int v, ll a, ll b) {
    G.tail.push_back(u);
    G.head.push_back(v);
    G.c1.push_back(a);
    G.c2.push_back(b);
    G.m++;
}

// Costs of all simple paths from u to vertex 1.
static void list_paths(const Graph &G, int u, int visited, ll a, ll b, set<Point> &costs) {
    if (u == 1) {
        costs.emplace(a, b);
        return;
    }
    for (int k = G.out_begin[u]; k < G.out_begin[u + 1]; k++) {
        const Graph::OutArc &arc = G.out[k];
        if (visited >> arc.v & 1) continue;
        list_paths(G, arc.v, visited | 1 << arc.v, a + arc.c1, b + arc.c2, costs);
    }
}

static ll turn(Point a, Point b, Point c) {
    return (b.first - a.first) * (c.second - a.second) - (b.second - a.second) * (c.first - a.first);
}

int main() {
    mt19937 rng(20261226);
    long long runs = 0, reachable = 0, points = 0;
    printf("graphs,reachable,front_points,completed_searches\n");
    for (int round = 1; round <= 100000; round++) {
        Graph G;
        G.n = 3 + rng() % 6;
        unsigned density = 15 + rng() % 41;
        for (int u = 0; u < G.n; u++)
            for (int v = 0; v < G.n; v++) {
                if (u == v || rng() % 100 >= density) continue;
                int copies = 1 + (rng() % 10 == 0);
                for (int i = 0; i < copies; i++) {
                    ll a = rng() % 10;
                    ll b = round % 2 ? 9 - a : rng() % 10;
                    add_arc(G, u, v, a, b);
                }
            }
        build_adjacency(G);

        set<Point> costs;
        list_paths(G, 0, 1, 0, 0, costs);
        vector<Point> front, hull;
        for (Point p : costs) {
            if (!front.empty() && p.second >= front.back().second) continue;
            front.push_back(p);
            while (hull.size() >= 2 && turn(hull[hull.size() - 2], hull.back(), p) <= 0) hull.pop_back();
            hull.push_back(p);
        }
        reachable += !front.empty();
        points += front.size();

        for (bool bounded : {false, true}) {
            IdealPoint P;
            build_ideal_point(G, 0, 1, bounded, P);
            assert(P.ok == !front.empty());
            if (!P.ok) continue;
            Certificates C;
            place_dichotomic(G, 0, 1, P, 2 * (int)front.size() + 1, bounded, C);
            KnownSet seeds;
            for (auto &p : C.seeds) seeds.insert(p.first, p.second);
            assert(seeds.S == hull);

            Bounds B;
            B.h1 = &P.T1;
            B.h2 = &P.T2;
            for (const Tree &T : C.trees) B.certs.push_back(&T);
            B.sort_by_angle();
            for (bool local : {false, true}) {
                B.local = local;
                SearchStats R = run_search(G, 0, 1, B, true, C.seeds, 30);
                assert(!R.timeout && R.front == front);
                runs++;
            }
        }
        if (round % 10000 == 0) printf("%d,%lld,%lld,%lld\n", round, reachable, points, runs);
    }
}
