#pragma once

// Open list of the label searches. Labels leave in lexicographic order of (f1, f2).

#include <algorithm>
#include <cstdlib>
#include <string>

#include "graph.hpp"

struct Label {
    ll f1, f2, g1, g2;
    int v;
};

static int g_queue_heap = -1;

// CERT_QUEUE=heap selects one binary heap instead of the bucket queue.
static inline bool queue_is_heap() {
    if (g_queue_heap < 0) {
        const char *q = getenv("CERT_QUEUE");
        g_queue_heap = (q && string(q) == "heap");
    }
    return g_queue_heap;
}

// Bucket queue on f1; every bucket is a small heap. If the keys spread over too many buckets, the
// bucket width is doubled and everything is sorted in again.
struct OpenList {
    static constexpr size_t CAP = 1u << 20;
    bool heap = queue_is_heap();
    vector<Label> H;
    vector<vector<Label>> B;
    ll base = 0, w = 1;
    size_t cur = 0, n = 0, hi = 0;
    bool init = false;
    struct Gt {
        bool operator()(const Label &x, const Label &y) const {
            return x.f1 > y.f1 || (x.f1 == y.f1 && x.f2 > y.f2);
        }
    };

    // Pick the first bucket width from the expected range of f1. Larger keys still work.
    void hint(ll lo, ll hi_est, ll NB = 1 << 16) {
        if (heap || init || hi_est <= lo || hi_est >= INF) return;
        w = max<ll>(1, (hi_est - lo) / NB);
    }
    bool empty() const {
        return heap ? H.empty() : n == 0;
    }
    size_t size() const {
        return heap ? H.size() : n;
    }
    void push(const Label &x) {
        if (heap) {
            H.push_back(x);
            push_heap(H.begin(), H.end(), Gt());
            return;
        }
        if (!init) {
            init = true;
            base = x.f1;
            B.assign(1024, {});
        }
        if (x.f1 < base) rebucket(x.f1, x.f1);  // only with an inconsistent heuristic
        size_t i = (size_t)((x.f1 - base) / w);
        if (i >= CAP) {
            rebucket(x.f1, x.f1);
            i = (size_t)((x.f1 - base) / w);
        }
        if (i >= B.size()) B.resize(max(i + 1, min(CAP, 2 * B.size())));
        auto &b = B[i];
        b.push_back(x);
        push_heap(b.begin(), b.end(), Gt());
        if (i < cur) cur = i;
        if (i > hi) hi = i;
        n++;
    }
    Label pop_min() {
        if (heap) {
            pop_heap(H.begin(), H.end(), Gt());
            Label x = H.back();
            H.pop_back();
            return x;
        }
        while (B[cur].empty()) {
            if (B[cur].capacity()) vector<Label>().swap(B[cur]);
            cur++;
        }
        auto &b = B[cur];
        pop_heap(b.begin(), b.end(), Gt());
        Label x = b.back();
        b.pop_back();
        n--;
        return x;
    }

    void rebucket(ll lo_new, ll hi_new) {
        vector<Label> all;
        all.reserve(n + 1);
        ll lo = lo_new, hik = hi_new;
        for (size_t i = cur; i <= hi && i < B.size(); i++)
            for (auto &x : B[i]) {
                all.push_back(x);
                lo = min(lo, x.f1);
                hik = max(hik, x.f1);
            }
        while ((size_t)((hik - lo) / w) >= CAP / 2) w *= 2;
        base = lo;
        B.assign(min(CAP, (size_t)((hik - lo) / w) + 1024), {});
        cur = 0;
        hi = 0;
        n = 0;
        for (auto &x : all) {
            size_t i = (size_t)((x.f1 - base) / w);
            B[i].push_back(x);
            if (i > hi) hi = i;
            n++;
        }
        for (size_t i = 0; i <= hi; i++)
            if (B[i].size() > 1) make_heap(B[i].begin(), B[i].end(), Gt());
    }
};
