#pragma once

// The pruning test of CERT.
//
// Let S be the solutions known so far. The points not covered by S form boxes, one between each
// pair of neighbouring solutions, and the upper right end of a box is its corner. A label can be
// discarded when every corner violates at least one lower bound on the ways to complete the label.

#include <algorithm>
#include <cmath>
#include <numeric>

#include "backward_search.hpp"

// Known solutions, sorted by first cost. No point dominates another.
struct KnownSet {
    vector<pair<ll, ll>> S;

    // Add (a, b) unless it is covered already, and remove what it covers.
    void insert(ll a, ll b) {
        auto it = upper_bound(S.begin(), S.end(), make_pair(a, INF));
        if (it != S.begin() && prev(it)->second <= b) return;

        auto lo = lower_bound(S.begin(), S.end(), make_pair(a, -INF));
        auto hi = lo;
        while (hi != S.end() && hi->second >= b) ++hi;
        lo = S.erase(lo, hi);
        S.insert(lo, make_pair(a, b));
        ver++;
    }
    unsigned ver = 0;  // changes whenever S changes
};

// Lower bounds available to a search.
struct Bounds {
    const Tree *h1, *h2;         // ideal point: distances under c1 alone and c2 alone
    vector<const Tree *> certs;  // weighted-sum certificates, sorted by direction
    vector<const Tree *> extra;  // more certificates, tested at every finite corner
    bool local = true;  // test only the two certificates whose directions enclose the corner

    void sort_by_angle() {
        sort(certs.begin(), certs.end(), [](const Tree *x, const Tree *y) {
            return (__int128)x->b * y->a < (__int128)y->b * x->a;
        });
    }
};

// Extend the ideal-point bounds by one certificate per tree.
static Bounds with_certificates(const Bounds &ideal, const vector<Tree> &trees) {
    Bounds B = ideal;
    for (const Tree &T : trees) B.certs.push_back(&T);
    B.sort_by_angle();
    return B;
}

// Can the corner (u1, u2) still be reached from a label (g1, g2) whose remaining weighted cost is
// at least val?
static inline bool corner_ok(const Tree *T, ll val, ll u1, ll u2, ll g1, ll g2) {
    if ((u1 >= INF && T->a > 0) || (u2 >= INF && T->b > 0)) return true;
    ll lhs = (T->a ? T->a * u1 : 0) + (T->b ? T->b * u2 : 0);
    return lhs > T->a * g1 + T->b * g2 + val;
}

// Speeds up the test without changing its result:
//  - the certificate values of a vertex are read from the trees once per search;
//  - the certificates next to a corner are looked up again only when the known set has changed.
// It is valid as long as the certificate trees stay the same.
class CornerCache {
public:
    const Bounds *B = nullptr;
    int count = 0;  // number of certificates

    void init(const Graph &G, const Bounds &bounds) {
        static thread_local vector<ll> value_buffer;
        static thread_local vector<int> stamp_buffer;
        static thread_local int round = 0;

        B = &bounds;
        count = (int)bounds.certs.size();
        size_t need = (size_t)G.n * max(count, 1);
        if (value_buffer.size() < need) value_buffer.resize(need);
        if (stamp_buffer.size() < (size_t)G.n) stamp_buffer.assign(G.n, 0);
        if (++round == INT_MAX) {
            fill(stamp_buffer.begin(), stamp_buffer.end(), 0);
            round = 1;
        }
        values_ = &value_buffer;
        stamp_ = &stamp_buffer;
        round_ = round;
        seen_version_ = ~0u;
        seen_size_ = 0;
    }

    // Certificate values of vertex v, one per certificate.
    const ll *values(int v) {
        ll *row = values_->data() + (size_t)v * count;
        if ((*stamp_)[v] != round_) {
            (*stamp_)[v] = round_;
            for (int k = 0; k < count; k++) row[k] = B->certs[k]->val(v);
        }
        return row;
    }

    // First certificate whose direction is not before the normal of the segment S[j] -> S[j+1].
    // This one and the one before it are the two that enclose the corner.
    int nearest(const KnownSet &K, int j) {
        if (K.ver != seen_version_ || K.S.size() != seen_size_) update(K);
        return nearest_[j];
    }

private:
    void update(const KnownSet &K) {
        const auto &S = K.S;
        seen_version_ = K.ver;
        seen_size_ = S.size();
        nearest_.assign(S.empty() ? 0 : S.size() - 1, 0);
        for (size_t j = 0; j + 1 < S.size(); j++) {
            ll na = S[j].second - S[j + 1].second, nb = S[j + 1].first - S[j].first;
            auto before = [&](const Tree *T, int) {
                return (__int128)T->b * na < (__int128)T->a * nb;
            };
            nearest_[j] =
                int(lower_bound(B->certs.begin(), B->certs.end(), 0, before) - B->certs.begin());
        }
    }

    vector<ll> *values_ = nullptr;
    vector<int> *stamp_ = nullptr;
    int round_ = 0;
    unsigned seen_version_ = ~0u;
    size_t seen_size_ = 0;
    vector<int> nearest_;
};

// Can a completion of the label (v, g) still reach the open box below the finite corner (u1, u2)?
static inline bool corner_open(const KnownSet &K, CornerCache &cache, int j, int v, ll u1, ll u2,
                               ll g1, ll g2, long long &checks) {
    const Bounds &B = *cache.B;
    auto violated = [&](int k) {
        checks++;
        return !corner_ok(B.certs[k], cache.values(v)[k], u1, u2, g1, g2);
    };
    if (cache.count > 0 && B.local) {
        int p = cache.nearest(K, j);
        if (p < cache.count && violated(p)) return false;
        if (p > 0 && violated(p - 1)) return false;
    } else {
        for (int k = 0; k < cache.count; k++)
            if (violated(k)) return false;
    }
    for (const Tree *T : B.extra) {
        checks++;
        if (!corner_ok(T, T->val(v), u1, u2, g1, g2)) return false;
    }
    return true;
}

// True if every completion of the label (v, g) is covered by a known solution. (f1, f2) is g plus
// the ideal point of v.
static inline bool certified_prune(const KnownSet &K, CornerCache &cache, int v, ll g1, ll g2,
                                   ll f1, ll f2, long long &checks) {
    const auto &S = K.S;
    int n = (int)S.size();
    int start = int(upper_bound(S.begin(), S.end(), make_pair(f1, INF)) - S.begin()) - 1;
    for (int j = start; j < n; j++) {
        // Corner between S[j] and S[j+1]. The first and the last corner have an infinite side.
        ll u1 = j + 1 < n ? S[j + 1].first : INF;
        ll u2 = j >= 0 ? S[j].second : INF;
        if (u2 <= f2) break;  // the remaining corners are even lower
        if (u1 <= f1) continue;
        bool finite = u1 < INF && u2 < INF;
        if (!finite || corner_open(K, cache, j, v, u1, u2, g1, g2, checks)) return false;
    }
    return true;
}

// Largest weighted value over the finite corners. A backward search can stop at this key: vertices
// behind it are pruned with the frontier value just as well as with their exact distance.
static ll corner_cap(const vector<pair<ll, ll>> &S, ll a, ll b) {
    ll cap = 0;
    for (size_t j = 0; j + 1 < S.size(); j++) cap = max(cap, a * S[j + 1].first + b * S[j].second);
    return cap;
}
