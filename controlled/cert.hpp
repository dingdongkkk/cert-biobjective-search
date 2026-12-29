// New experimental extension for BOA*enh+, 26 December 2026.
// Cost-front queries only. See COPYING (AGPL-3.0).
#include <queue>
#include <tuple>
#include <numeric>
#include <string>
struct Portfolio {
    using I = long long;
    using Point = std::pair<I, I>;
    using Edge = std::pair<Point, Point>;
    struct Bound {
        I a, b;
        std::vector<I> d;
    };
    std::vector<Bound> bounds;
    std::vector<Point> seeds;
    int mode = 0;
    void init(int n, int s, int t, Point P, Point Q) {
        mode = getenv("MODE") ? atoi(getenv("MODE")) : 0;
        if (!mode) return;
        seeds = {P, Q};
        std::vector<Edge> open;
        if (P != Q) open.push_back({P, Q});
        for (int k = 0; k < 16 && !open.empty(); k++) {
            auto area = [](Edge e) {
                return (e.second.first - e.first.first) * (e.first.second - e.second.second);
            };
            auto it = std::max_element(open.begin(), open.end(),
                                       [&](Edge x, Edge y) { return area(x) < area(y); });
            auto [p, q] = *it;
            open.erase(it);
            I a = p.second - q.second, b = q.first - p.first, g = std::gcd(a, b);
            a /= g;
            b /= g;
            const I inf = 1LL << 60;
            std::vector<I> d(n, inf), x(n, inf);
            using Entry = std::tuple<I, I, int>;
            std::priority_queue<Entry, std::vector<Entry>, std::greater<Entry>> pq;
            d[t] = x[t] = 0;
            pq.emplace(0, 0, t);
            while (!pq.empty()) {
                auto [dv, xv, v] = pq.top();
                pq.pop();
                if (dv != d[v] || xv != x[v]) continue;
                for (auto j = BP_IBEG[v]; j < BP_IBEG[v + 1]; ++j) {
                    auto e = BP_IN[j];
                    int u = e.v;
                    I z = dv + a * e.c1 + b * e.c2, y = xv + e.c1;
                    if (std::tie(z, y) < std::tie(d[u], x[u])) {
                        d[u] = z;
                        x[u] = y;
                        pq.emplace(z, y, u);
                    }
                }
            }
            Point r = {x[s], (d[s] - a * x[s]) / b};
            seeds.push_back(r);
            if (d[s] < a * p.first + b * p.second) {
                open.emplace_back(p, r);
                open.emplace_back(r, q);
            }
            bounds.push_back({a, b, std::move(d)});
        }
        std::sort(seeds.begin(), seeds.end());
        seeds.erase(std::unique(seeds.begin(), seeds.end()), seeds.end());
    }
    // All previous host solutions have first cost <= f1 and are
    // covered by the host's sub test; sub clips the remaining boxes.
    bool prune(int v, I g1, I g2, I f1, I f2, I sub) const {
        if (!mode) return false;
        for (size_t i = 1; i < seeds.size(); i++) {
            I u = seeds[i].first, y = std::min(sub, seeds[i - 1].second);
            if (u <= f1) continue;
            if (y <= f2) break;
            bool excluded = false;
            for (size_t j = 0; j < bounds.size() && (mode == 3 || (mode == 2 && j == 0)); j++) {
                auto &b = bounds[j];
                if (b.a * (u - g1) + b.b * (y - g2) <= b.d[v]) {
                    excluded = true;
                    break;
                }
            }
            if (!excluded) return false;
        }
        return true;
    }
    template <class V>
    void merge(V &front) const {
        if (!mode) return;
        for (auto p : seeds) front.emplace_back(p.first, p.second);
        std::sort(front.begin(), front.end());
        size_t i = 0;
        for (auto p : front)
            if (!i || p.second < front[i - 1].second) front[i++] = p;
        front.resize(i);
    }
};
