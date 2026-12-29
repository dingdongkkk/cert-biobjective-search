#pragma once

// Searches that buy their certificates only after the query has proved hard.

#include "placement.hpp"

struct DeferInfo {
    bool switched = false;
    double t_buy = 0;
    long long exp_before = 0;
    int dijkstras = 0;
    long long settled = 0;
};

// Run BOA* for tau expansions. If it is not finished by then, call `buy` once and carry on with the
// same open list in certified mode.
template <class BuyF>
static SearchStats run_search_deferred(const Graph &G, int s, int t, Bounds &B, long long tau,
                                       BuyF buy, double time_limit, DeferInfo &DI) {
    SearchStats R;
    auto t0 = chrono::steady_clock::now();
    DI = DeferInfo();
    const Tree &H1 = *B.h1, &H2 = *B.h2;
    vertex_buffer.assign(G.n, VertexRecord{-1, 0, INF});
    VertexRecord *V = vertex_buffer.data();
    auto hv = [&](int v) -> VertexRecord & {
        VertexRecord &r = V[v];
        if (r.h1 < 0) {
            r.h1 = H1.val(v);
            r.h2 = H2.val(v);
        }
        return r;
    };
    CornerCache CC;
    ll g2goal = INF;
    bool cert = false;
    KnownSet K;
    vector<pair<ll, ll>> found;
    OpenList open;
    if (H1.val(s) >= INF) {
        R.t_search = 0;
        return R;
    }
    if (!H2.landmark && (size_t)s < H2.done.size() && H2.done[s]) open.hint(H1.val(s), H2.path1[s]);
    open.push({H1.val(s), H2.val(s), 0, 0, s});
    long long iter = 0;
    while (!open.empty()) {
        if ((++iter & 0xFFFF) == 0) {
            double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (el > time_limit) {
                R.timeout = true;
                break;
            }
        }
        if (!cert && R.expansions >= tau) {
            auto tb = chrono::steady_clock::now();
            vector<pair<ll, ll>> seeds;
            buy(B, seeds, DI);
            for (auto &p : seeds) K.insert(p.first, p.second);
            for (auto &p : found) K.insert(p.first, p.second);
            DI.t_buy = chrono::duration<double>(chrono::steady_clock::now() - tb).count();
            DI.switched = true;
            DI.exp_before = R.expansions;
            cert = true;
            for (int v = 0; v < G.n; v++) V[v].h1 = -1;
            CC.init(G, B);
        }
        Label x = open.pop_min();
        if (x.g2 >= V[x.v].g2min) continue;
        if (cert) {
            if (certified_prune(K, CC, x.v, x.g1, x.g2, x.g1 + hv(x.v).h1, x.g2 + V[x.v].h2,
                                R.checks)) {
                R.pruned++;
                continue;
            }
        } else if (x.f2 >= g2goal)
            continue;
        V[x.v].g2min = x.g2;
        R.expansions++;
        if (x.v == t) {
            found.push_back({x.g1, x.g2});
            g2goal = min(g2goal, x.g2);
            if (cert) K.insert(x.g1, x.g2);
            continue;
        }
        for (int k = G.out_begin[x.v]; k < G.out_begin[x.v + 1]; k++) {
            const Graph::OutArc &a = G.out[k];
            int y = a.v;
            VertexRecord &Y = hv(y);
            ll hy1 = Y.h1;
            if (hy1 >= INF) continue;
            ll ng1 = x.g1 + a.c1, ng2 = x.g2 + a.c2;
            if (ng2 >= Y.g2min) continue;
            ll nf2 = ng2 + Y.h2;
            if (cert) {
                if (certified_prune(K, CC, y, ng1, ng2, ng1 + hy1, nf2, R.checks)) {
                    R.pruned++;
                    continue;
                }
            } else if (nf2 >= g2goal)
                continue;
            R.generated++;
            open.push({ng1 + hy1, nf2, ng1, ng2, y});
        }
    }
    if (cert)
        R.front = K.S;
    else {
        KnownSet F;
        for (auto &p : found) F.insert(p.first, p.second);
        R.front = F.S;
    }
    R.t_search = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    return R;
}

// State of a search that can be copied and advanced one label at a time.
struct SearchState {
    OpenList open;
    vector<VertexRecord> V;
    ll g2goal = INF;
    vector<pair<ll, ll>> found;
    KnownSet K;
    bool cert = false;
    long long exp = 0, pops = 0, checks = 0;
    CornerCache CC;
};

// Process one label. False when the open list is empty.
static bool step(const Graph &G, int t, const Bounds &B, SearchState &X) {
    if (X.open.empty()) return false;
    const Tree &H1 = *B.h1, &H2 = *B.h2;
    VertexRecord *V = X.V.data();
    auto hv = [&](int v) -> VertexRecord & {
        VertexRecord &r = V[v];
        if (r.h1 < 0) {
            r.h1 = H1.val(v);
            r.h2 = H2.val(v);
        }
        return r;
    };
    Label x = X.open.pop_min();
    X.pops++;
    if (x.g2 >= V[x.v].g2min) return true;
    if (X.cert) {
        VertexRecord &Xv = hv(x.v);
        if (certified_prune(X.K, X.CC, x.v, x.g1, x.g2, x.g1 + Xv.h1, x.g2 + Xv.h2, X.checks))
            return true;
    } else if (x.f2 >= X.g2goal)
        return true;
    V[x.v].g2min = x.g2;
    X.exp++;
    if (x.v == t) {
        X.found.push_back({x.g1, x.g2});
        X.g2goal = min(X.g2goal, x.g2);
        if (X.cert) X.K.insert(x.g1, x.g2);
        return true;
    }
    for (int k = G.out_begin[x.v]; k < G.out_begin[x.v + 1]; k++) {
        const Graph::OutArc &a = G.out[k];
        int y = a.v;
        VertexRecord &Y = hv(y);
        ll hy1 = Y.h1;
        if (hy1 >= INF) continue;
        ll ng1 = x.g1 + a.c1, ng2 = x.g2 + a.c2;
        if (ng2 >= Y.g2min) continue;
        ll nf2 = ng2 + Y.h2;
        if (X.cert) {
            if (certified_prune(X.K, X.CC, y, ng1, ng2, ng1 + hy1, nf2, X.checks)) continue;
        } else if (nf2 >= X.g2goal)
            continue;
        X.open.push({ng1 + hy1, nf2, ng1, ng2, y});
    }
    return true;
}

static vector<pair<ll, ll>> front_of(const SearchState &X) {
    if (X.cert) return X.K.S;
    KnownSet F;
    for (auto &p : X.found) F.insert(p.first, p.second);
    return F.S;
}

struct HardBudgetInfo {
    bool switched = false;
    int winner = 0;
    int dijkstras = 0;
    long long settled = 0, work = 0;
};

// Deferral with a hard budget. At the switch the BOA* state is copied; from then on q certified
// steps alternate with one BOA* step until either copy finishes, so a bad purchase cannot cost
// much.
template <class BuyF>
static SearchStats run_search_hard_budget(const Graph &G, int s, int t, Bounds &B, long long tau,
                                          int q, BuyF buy, double time_limit, HardBudgetInfo &SI) {
    SearchStats R;
    auto t0 = chrono::steady_clock::now();
    SI = HardBudgetInfo();
    SearchState A;
    A.V.assign(G.n, VertexRecord{-1, 0, INF});
    if (B.h1->val(s) >= INF) return R;
    {
        const Tree &H2 = *B.h2;
        if (!H2.landmark && (size_t)s < H2.done.size() && H2.done[s])
            A.open.hint(B.h1->val(s), H2.path1[s]);
    }
    A.open.push({B.h1->val(s), B.h2->val(s), 0, 0, s});
    auto timed_out = [&]() {
        return chrono::duration<double>(chrono::steady_clock::now() - t0).count() > time_limit;
    };
    long long it = 0;
    while (A.exp < tau) {
        if (!step(G, t, B, A)) {
            R.front = front_of(A);
            R.expansions = A.exp;
            SI.work = A.pops;
            R.t_search = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            return R;
        }
        if ((++it & 0xFFFF) == 0 && timed_out()) {
            R.timeout = true;
            return R;
        }
    }
    SI.switched = true;
    SearchState C = A;
    Bounds BC = B;
    vector<pair<ll, ll>> seeds;
    buy(BC, seeds, SI);
    A.cert = true;
    for (auto &p : seeds) A.K.insert(p.first, p.second);
    for (auto &p : A.found) A.K.insert(p.first, p.second);
    for (auto &r : A.V) r.h1 = -1;
    A.CC.init(G, BC);
    long long pre_pops = A.pops;
    while (true) {
        for (int k = 0; k < q; k++)
            if (!step(G, t, BC, A)) {
                SI.winner = 1;
                R.front = front_of(A);
                goto done;
            }
        if (!step(G, t, B, C)) {
            SI.winner = 2;
            R.front = front_of(C);
            goto done;
        }
        if ((++it & 0xFFF) == 0 && timed_out()) {
            R.timeout = true;
            goto done;
        }
    }
done:
    R.expansions = A.exp;
    R.generated = C.exp;
    R.checks = A.checks;
    SI.work = A.pops + (C.pops - pre_pops) + SI.settled;
    R.t_search = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    return R;
}

struct IncrementalInfo {
    int ncert = 0;
    long long settled = 0, attempts = 0, exp_first = -1;
    double t_buy = 0;
};

// Buy certificates one at a time, every tau1 expansions, at most Kmax.
//   mode 'S'  next dichotomic direction at the source
//   mode 'L'  direction taken from the label about to be expanded: the normal of the segment
//   between
//             the two extreme completions of its vertex, refined if that certificate already exists
//   mode 'T'  ordinary deferral after tau0 expansions, then 'L' with whatever budget is left
static SearchStats run_search_incremental(const Graph &G, int s, int t, const IdealPoint &P,
                                          long long tau1, int Kmax, char mode, double time_limit,
                                          IncrementalInfo &II, vector<Tree> &trees,
                                          vector<pair<ll, ll>> *wlog = nullptr,
                                          long long tau0 = -1) {
    SearchStats R;
    auto t0 = chrono::steady_clock::now();
    II = IncrementalInfo();
    Bounds B;
    B.h1 = &P.T1;
    B.h2 = &P.T2;
    B.local = (mode == 'T');
    const Tree &H1 = *B.h1, &H2 = *B.h2;
    trees.clear();
    trees.reserve(max(Kmax, 1));
    vertex_buffer.assign(G.n, VertexRecord{-1, 0, INF});
    VertexRecord *V = vertex_buffer.data();
    auto hv = [&](int v) -> VertexRecord & {
        VertexRecord &r = V[v];
        if (r.h1 < 0) {
            r.h1 = H1.val(v);
            r.h2 = H2.val(v);
        }
        return r;
    };
    CornerCache CC;
    ll g2goal = INF;
    bool cert = false;
    KnownSet K;
    vector<pair<ll, ll>> found;
    OpenList open;
    if (H1.val(s) >= INF) {
        R.t_search = 0;
        return R;
    }
    if (!H2.landmark && (size_t)s < H2.done.size() && H2.done[s]) open.hint(H1.val(s), H2.path1[s]);
    open.push({H1.val(s), H2.val(s), 0, 0, s});
    const bool two = P.A1 < P.B1 && P.A2 > P.B2;
    vector<pair<pair<ll, ll>, pair<ll, ll>>> segs;
    if (two) segs.push_back({{P.A1, P.A2}, {P.B1, P.B2}});
    auto have = [&](ll a, ll b) -> const Tree * {
        for (auto &T : trees)
            if (T.a == a && T.b == b) return &T;
        return nullptr;
    };
    auto build = [&](ll a, ll b, bool extra) -> Tree & {
        if (!cert) {
            K.insert(P.A1, P.A2);
            K.insert(P.B1, P.B2);
            for (auto &p : found) K.insert(p.first, p.second);
            cert = true;
            II.exp_first = R.expansions;
        }
        trees.emplace_back();
        Tree &T = trees.back();
        T.a = a;
        T.b = b;
        init_tree(G, t, T);
        extend_tree(G, T, INF, s);
        extend_tree(G, T, corner_cap(K.S, a, b));
        II.settled += T.settled;
        II.ncert++;
        ll R1, R2;
        if (tree_path_cost(G, T, s, t, R1, R2)) K.insert(R1, R2);
        if (extra)
            B.extra.push_back(&T);
        else {
            B.certs.push_back(&T);
            if (B.local) B.sort_by_angle();
        }
        CC.init(G, B);
        if (wlog) wlog->push_back({a, b});
        return T;
    };
    auto try_buy = [&](int v, char how) -> bool {
        II.attempts++;
        if (!two) return false;
        if (how == 'S') {
            while (!segs.empty()) {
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
                ll P1 = sg.first.first, P2 = sg.first.second, Q1 = sg.second.first,
                   Q2 = sg.second.second;
                ll a = P2 - Q2, b = Q1 - P1, g = gcd_ll(a, b);
                a /= g;
                b /= g;
                if (have(a, b)) continue;
                Tree &T = build(a, b, false);
                ll R1, R2;
                if (tree_path_cost(G, T, s, t, R1, R2) && a * R1 + b * R2 < a * P1 + b * P2 &&
                    R1 > P1 && R1 < Q1) {
                    segs.push_back({{P1, P2}, {R1, R2}});
                    segs.push_back({{R1, R2}, {Q1, Q2}});
                }
                return true;
            }
            return false;
        }
        if (!H1.done[v] || !H2.done[v]) return false;
        ll A1 = H1.path1[v], A2 = H1.path2[v], B1 = H2.path1[v], B2 = H2.path2[v];
        for (int depth = 0; depth < 64; depth++) {
            if (!(A1 < B1 && A2 > B2)) return false;
            ll a = A2 - B2, b = B1 - A1, g = gcd_ll(a, b);
            a /= g;
            b /= g;
            const Tree *T = have(a, b);
            if (!T) {
                build(a, b, mode == 'T');
                return true;
            }
            if (!T->done[v]) return false;
            ll R1 = T->path1[v], R2 = T->path2[v];
            if (!(a * R1 + b * R2 < a * A1 + b * A2 && R1 > A1 && R1 < B1)) return false;
            __int128 wl = (__int128)(R1 - A1) * (A2 - R2), wr = (__int128)(B1 - R1) * (R2 - B2);
            if (wl >= wr) {
                B1 = R1;
                B2 = R2;
            } else {
                A1 = R1;
                A2 = R2;
            }
        }
        return false;
    };
    long long iter = 0, last_buy = 0;
    while (!open.empty()) {
        if ((++iter & 0xFFFF) == 0) {
            double el = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
            if (el > time_limit) {
                R.timeout = true;
                break;
            }
        }
        Label x = open.pop_min();
        if (x.g2 >= V[x.v].g2min) continue;
        ll xf1 = x.g1 + hv(x.v).h1, xf2 = x.g2 + V[x.v].h2;
        if (cert) {
            if (certified_prune(K, CC, x.v, x.g1, x.g2, xf1, xf2, R.checks)) {
                R.pruned++;
                continue;
            }
        } else if (x.f2 >= g2goal)
            continue;
        if (II.ncert < Kmax && x.v != t &&
            R.expansions - last_buy >= ((mode == 'T' && !cert) ? tau0 : tau1)) {
            auto tb = chrono::steady_clock::now();
            bool bought;
            if (mode != 'T')
                bought = try_buy(x.v, mode);
            else if (!cert) {
                bought = false;
                while (II.ncert < Kmax && try_buy(x.v, 'S')) bought = true;
            } else
                bought = try_buy(x.v, 'L');
            II.t_buy += chrono::duration<double>(chrono::steady_clock::now() - tb).count();
            if (bought) {
                last_buy = R.expansions;
                if (certified_prune(K, CC, x.v, x.g1, x.g2, xf1, xf2, R.checks)) {
                    R.pruned++;
                    continue;
                }
            }
        }
        V[x.v].g2min = x.g2;
        R.expansions++;
        if (x.v == t) {
            found.push_back({x.g1, x.g2});
            g2goal = min(g2goal, x.g2);
            if (cert) K.insert(x.g1, x.g2);
            continue;
        }
        for (int k = G.out_begin[x.v]; k < G.out_begin[x.v + 1]; k++) {
            const Graph::OutArc &a = G.out[k];
            int y = a.v;
            VertexRecord &Y = hv(y);
            ll hy1 = Y.h1;
            if (hy1 >= INF) continue;
            ll ng1 = x.g1 + a.c1, ng2 = x.g2 + a.c2;
            if (ng2 >= Y.g2min) continue;
            ll nf2 = ng2 + Y.h2;
            if (cert) {
                if (certified_prune(K, CC, y, ng1, ng2, ng1 + hy1, nf2, R.checks)) {
                    R.pruned++;
                    continue;
                }
            } else if (nf2 >= g2goal)
                continue;
            R.generated++;
            open.push({ng1 + hy1, nf2, ng1, ng2, y});
        }
    }
    if (cert)
        R.front = K.S;
    else {
        KnownSet F;
        for (auto &p : found) F.insert(p.first, p.second);
        R.front = F.S;
    }
    R.t_search = chrono::duration<double>(chrono::steady_clock::now() - t0).count();
    return R;
}
