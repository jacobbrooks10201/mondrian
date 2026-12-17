// E006: "balance" search for perfect Mondrian squares (our implementation of the method described in
// platers/mondrian-problem, perfect/Construction.md and perfect/catalogue/README.md; MIT, credit to them).
//
// Model: vertical cut positions are nodes, tiles are edges with width |x-y|, height 1/(k|x-y|).
// Interior cuts must balance: sum over neighbours y of 1/(x-y) = 0. A fragment keeps 3 exposed positions,
// normalised to 0 < t < 1, and its state is (t, v) with v = t * balance(t) (scale-invariant);
// the outer balances follow from the identity sum_x x*balance(x) = #edges.
// Growth step (i, mask): optionally join exposed i to the other two, then add a new edge from x_i to
// x_i + 1/balance(x_i), which balances x_i; the new end becomes exposed.
// Two fragments with the same t and opposite middle balances (plus optional edges 0-t, t-1) form a square.
// Output lines: "k pathA pathB mask" (pathB = nil for a single fragment closing on its own).
// Candidates are only balanced networks: planarity, geometry and perfection are checked separately
// (tools/balance_realize.py) with exact arithmetic.
#include <bits/stdc++.h>
using namespace std;
typedef long long ll; typedef __int128 i128;
static ll BOUND = 100000000000000000LL;

struct Q {
    ll a, b;
    Q(ll x = 0) : a(x), b(1) {}
    Q(i128 n, i128 d) {
        if (d == 0) throw 1;
        if (d < 0) { n = -n; d = -d; }
        i128 u = n < 0 ? -n : n, v = d;
        while (v) { i128 z = u % v; u = v; v = z; }
        if (u == 0) u = 1;
        n /= u; d /= u;
        if (d > BOUND || n > BOUND || n < -BOUND) throw 1;
        a = (ll)n; b = (ll)d;
    }
    bool operator<(const Q& y) const { return (i128)a * y.b < (i128)y.a * b; }
    bool operator==(const Q& y) const { return a == y.a && b == y.b; }
    Q operator+(const Q& y) const { return Q((i128)a * y.b + (i128)b * y.a, (i128)b * y.b); }
    Q operator-(const Q& y) const { return Q((i128)a * y.b - (i128)b * y.a, (i128)b * y.b); }
    Q operator*(const Q& y) const { return Q((i128)a * y.a, (i128)b * y.b); }
    Q operator/(const Q& y) const { return Q((i128)a * y.b, (i128)b * y.a); }
    double val() const { return double(a) / b; }
};
typedef pair<Q, Q> Key;
struct Frag { Q t, v; vector<double> w; string path; };

ll CAP; int LIMIT;
map<Key, vector<int>> idx;
vector<Frag> F;
long long nout = 0;

static bool bad_widths(vector<double>& w) {
    sort(w.begin(), w.end());
    if (w[0] < 1.0 / LIMIT - 1e-10) return true;          // height would exceed the side
    for (size_t i = 1; i < w.size(); i++) if (w[i] - w[i - 1] < 1e-13) return true;  // repeated width
    return false;
}

static void emit(size_t k, const string& a, const string& b, int mask) {
    printf("%zu %s %s %d\n", k, a.c_str(), b.c_str(), mask); nout++;
}

static void insert(Q t, Q v, vector<double> w, string path) {
    Q u = v * (Q(1) - t) / t;
    if (max({v.b, t.b, u.b}) > CAP || (int)w.size() + 3 > LIMIT || bad_widths(w)) return;
    Key key = {t, v}, rev = {Q(1) - t, Q() - u};
    if (rev < key) { swap(key, rev); t = key.first; v = key.second; u = Q() - rev.second; path += 'r'; }
    auto& bucket = idx[key];
    for (int j : bucket)
        if (w.size() == F[j].w.size() &&
            equal(w.begin(), w.end(), F[j].w.begin(), [](double x, double y) { return fabs(x - y) < 1e-13; }))
            return;  // duplicate fragment
    for (int mask = 0; mask < 4; mask++) {
        vector<double> a = w;
        Q need = Q() - v;
        if (mask & 1) { a.push_back(t.val()); need = need - Q(1); }
        if (mask & 2) { a.push_back(1 - t.val()); need = need + t / (Q(1) - t); }
        if (bad_widths(a)) continue;
        if (need.a == 0) emit(a.size(), path, "nil", mask);
        auto test = [&](Key x, bool flip) {
            auto p = idx.find(x); if (p == idx.end()) return;
            for (int j : p->second) {
                auto& z = F[j]; if ((int)(a.size() + z.w.size()) > LIMIT) continue;
                vector<double> q = a; q.insert(q.end(), z.w.begin(), z.w.end());
                if (bad_widths(q)) continue;
                emit(q.size(), path, z.path + (flip ? "r" : ""), mask);
            }
        };
        test({t, need}, false);
        test({Q(1) - t, Q() - need * (Q(1) - t) / t}, true);
    }
    bucket.push_back(F.size()); F.push_back({t, v, move(w), path});
}

static void expand(Frag c, int i, int mask) {
    Q t = c.t, v = c.v, u = v * (Q(1) - t) / t, m((ll)c.w.size());
    Q x[3] = {Q(0), t, Q(1)}, f[3] = {Q() - m - u, v + u, m - v};
    int r = 0;
    for (int j = 0; j < 3; j++) if (i != j && ((mask >> (r++)) & 1)) {
        Q d = x[i] - x[j], z = Q(1) / d;
        c.w.push_back(fabs(d.val())); f[i] = f[i] + z; f[j] = f[j] - z;
    }
    if (!f[i].a) return;
    Q delta = Q(1) / f[i];
    c.w.push_back(fabs(delta.val())); x[i] = x[i] + delta;
    int a = 0, b = 1, d = 2;
    if (x[b] < x[a]) swap(a, b);
    if (x[d] < x[b]) swap(d, b);
    if (x[b] < x[a]) swap(a, b);
    if (x[a] == x[b] || x[b] == x[d]) return;
    Q scale = x[d] - x[a];
    for (double& z : c.w) z /= scale.val();
    insert((x[b] - x[a]) / scale, (x[b] - x[a]) * f[b], move(c.w), c.path + char('A' + 4 * i + mask));
}

int main(int argc, char** argv) {
    if (argc < 5) { fprintf(stderr, "usage: cap limit seeds depth\n"); return 1; }
    CAP = atoll(argv[1]); LIMIT = atoi(argv[2]); int seeds = atoi(argv[3]); int depth = atoi(argv[4]);
    for (int q = 2; q <= seeds; q++) for (int p = 1; p < q; p++) if (__gcd(p, q) == 1) {
        // start: node 0 joined to -1/(p+q), 1/q, 1/p (balanced at 0)
        Q a = Q(1, q) + Q(1, p + q), b = Q(1, p) + Q(1, p + q);
        insert(a / b, a * Q(q), {(Q(1, p + q) / b).val(), (Q(1, q) / b).val(), (Q(1, p) / b).val()},
               to_string(p) + ":" + to_string(q) + ":");
    }
    size_t lo = 0;
    for (int l = 0; l < depth && lo < F.size(); l++) {
        size_t hi = F.size();
        fprintf(stderr, "depth %d fragments %zu outputs %lld\n", l, hi, nout);
        for (size_t j = lo; j < hi; j++) for (int i = 0; i < 3; i++) for (int z = 0; z < 4; z++)
            try { expand(F[j], i, z); } catch (int) {}
        lo = hi;
        fflush(stdout);
    }
    fprintf(stderr, "done fragments %zu outputs %lld\n", F.size(), nout);
}
