// E007: independent exclusion search for small perfect Mondrian squares via reciprocal networks.
//
// Class (platers/mondrian-problem, perfect/layouts/Layouts.md; reduction re-checked in results/MINIMUM.md):
// a plane graph with terminals s,t joined by a distinguished edge and k ordinary edges; potentials x(s)=0,
// x(t)=1; at each nonterminal i:  sum_{j~i} 1/(x_i - x_j) = 0  (ordinary edges only); ordinary |differences|
// pairwise distinct. A smallest member is simple and 3-connected, as is its dual; so it suffices to try every
// edge of every simple 3-connected planar graph with k+1 edges and V <= floor((k+3)/2) vertices.
// Grid: by the Lean-checked Rows.denominator (Perfect.lean), X = F x is integral with F = k!, and every
// ordinary difference of X divides F^2/k. Hence for a prime P > k every difference is a unit mod P.
//
// Method (our implementation): enumerate all residue assignments mod P (forced propagation + branching),
// then lift each complete residue solution P-adically (linear Hensel, Jacobian of the V-2 interior equations)
// with GMP until the modulus exceeds F, read off X in [0,F], and check everything with exact integers.
// A singular Jacobian at any residue solution restarts the whole edge choice at the next prime.
// Also uses the identities sum_{j~s} 1/(x_s-x_j) = -k and sum_{j~t} 1/(x_t-x_j) = k.
//
// Input: plantri -a output on stdin. Args: k [firstprime]. Output (stdout):
//   SOL <graph#> <s> <t> <distinct 0/1> X_0 .. X_{V-1}    for every exact rational solution
//   UNRESOLVED <graph#> <s> <t>                            if all primes were singular
// Stats on stderr.
#include <bits/stdc++.h>
#include <gmp.h>
#include <gmpxx.h>
using namespace std;
typedef long long ll;

static int K; static int P;
static vector<int> PRIMES;
static mpz_t F, F2k;
static long long n_graphs = 0, n_choices = 0, n_resid = 0, n_singular_retry = 0, n_lifted = 0,
                 n_offgrid = 0, n_sol = 0, n_distinct = 0, n_unresolved = 0, n_nodes = 0;

struct G { int V; vector<vector<int>> adj; vector<pair<int,int>> E; };

static int inv_tab[1024];
static inline int md(ll a) { a %= P; return a < 0 ? a + P : a; }

// ---- plan ----
enum { OP_FORCE, OP_CHECK, OP_BRANCH };
struct Op { int type, i, u; };

static int target_of(int i, int s, int t) { return i == s ? -K : (i == t ? K : 0); }

static vector<Op> make_plan(const G& g, int s, int t, const vector<vector<int>>& nb) {
    int V = g.V;
    vector<char> known(V, 0), used(V, 0);
    known[s] = known[t] = 1;
    vector<Op> ops;
    auto closure = [&](vector<char>& kn, vector<char>& us, vector<Op>* out) {
        bool ch = true; int added = 0;
        while (ch) {
            ch = false;
            for (int i = 0; i < V; i++) {
                if (!kn[i] || us[i]) continue;
                int unk = -1, cnt = 0;
                for (int j : nb[i]) if (!kn[j]) { cnt++; unk = j; }
                if (cnt == 1) { kn[unk] = 1; us[i] = 1; added++; if (out) out->push_back({OP_FORCE, i, unk}); ch = true; }
                else if (cnt == 0) { us[i] = 1; if (out) out->push_back({OP_CHECK, i, -1}); ch = true; }
            }
        }
        return added;
    };
    closure(known, used, &ops);
    while (true) {
        int best = -1, bestv = -1;
        for (int v = 0; v < V; v++) if (!known[v]) {
            vector<char> kn = known, us = used; kn[v] = 1;
            int a = closure(kn, us, nullptr);
            if (a > best) { best = a; bestv = v; }
        }
        if (bestv < 0) break;
        known[bestv] = 1; ops.push_back({OP_BRANCH, bestv, -1});
        closure(known, used, &ops);
    }
    return ops;
}

// ---- DFS mod P ----
static int Vg, S_, T_;
static vector<vector<int>>* NB;
static vector<Op>* PLAN;
static int xv[64];
static vector<vector<int>> RES;   // complete residue solutions

static bool assign_ok(int u) {     // x_u must differ from every assigned ordinary neighbour
    for (int j : (*NB)[u]) if (xv[j] >= 0 && xv[j] == xv[u]) return false;
    return true;
}

static void dfs(size_t pos) {
    n_nodes++;
    for (; pos < PLAN->size(); pos++) {
        const Op& op = (*PLAN)[pos];
        if (op.type == OP_FORCE) {
            int i = op.i, u = op.u; ll S = 0;
            for (int j : (*NB)[i]) if (j != u) S += inv_tab[md((ll)xv[i] - xv[j])];
            int need = md((ll)target_of(i, S_, T_) - S);
            if (need == 0) { return; }
            xv[u] = md((ll)xv[i] - inv_tab[need]);   // 1/(x_i - x_u) = need
            if (!assign_ok(u)) { xv[u] = -1; return; }
            // continue; undo handled by caller frames resetting
        } else if (op.type == OP_CHECK) {
            int i = op.i; ll S = 0;
            for (int j : (*NB)[i]) S += inv_tab[md((ll)xv[i] - xv[j])];
            if (md(S - target_of(i, S_, T_)) != 0) return;
        } else {
            int v = op.i;
            vector<int> save(xv, xv + Vg);
            for (int c = 0; c < P; c++) {
                xv[v] = c;
                if (!assign_ok(v)) continue;
                dfs(pos + 1);
                memcpy(xv, save.data(), sizeof(int) * Vg); xv[v] = -1;
            }
            xv[v] = -1;
            return;
        }
    }
    RES.push_back(vector<int>(xv, xv + Vg));
}

// ---- Hensel lifting and exact check ----
// returns 0 = not a rational grid solution, 1 = exact solution found (X filled), -1 = singular
static int lift(const vector<int>& x0, vector<mpz_class>& Xout);

static int lift_impl(const vector<int>& x0, vector<mpz_class>& Xout) {
    int V = Vg, s = S_, t = T_;
    vector<int> var; vector<int> vid(V, -1);
    for (int i = 0; i < V; i++) if (i != s && i != t) { vid[i] = var.size(); var.push_back(i); }
    int n = var.size();
    // Jacobian mod P at x0: rows = interior vertices (same list), cols = interior unknowns
    vector<vector<ll>> J(n, vector<ll>(n, 0));
    for (int r = 0; r < n; r++) {
        int i = var[r];
        for (int j : (*NB)[i]) {
            ll d = md((ll)x0[i] - x0[j]); ll id = inv_tab[d]; ll id2 = id * id % P;
            J[r][r] = md(J[r][r] - id2);
            if (vid[j] >= 0) J[r][vid[j]] = md(J[r][vid[j]] + id2);
        }
    }
    // invert J mod P
    vector<vector<ll>> A(n, vector<ll>(2 * n, 0));
    for (int r = 0; r < n; r++) { for (int c = 0; c < n; c++) A[r][c] = J[r][c]; A[r][n + r] = 1; }
    for (int c = 0; c < n; c++) {
        int p = -1; for (int r = c; r < n; r++) if (A[r][c]) { p = r; break; }
        if (p < 0) return -1;
        swap(A[p], A[c]);
        ll iv = inv_tab[A[c][c]];
        for (int cc = 0; cc < 2 * n; cc++) A[c][cc] = A[c][cc] * iv % P;
        for (int r = 0; r < n; r++) if (r != c && A[r][c]) {
            ll f = A[r][c];
            for (int cc = 0; cc < 2 * n; cc++) A[r][cc] = md(A[r][cc] - f * A[c][cc]);
        }
    }
    // linear Hensel: x mod q, q = P^j
    vector<mpz_class> x(V);
    for (int i = 0; i < V; i++) x[i] = x0[i];
    x[s] = 0; x[t] = 1;
    mpz_class q = P, Pq, tmp, d, inv;
    mpz_class Fz(F);
    while (q <= Fz) {
        Pq = q * P;
        vector<ll> rres(n);
        for (int r = 0; r < n; r++) {
            int i = var[r]; mpz_class S = 0;
            for (int j : (*NB)[i]) {
                d = x[i] - x[j]; d %= Pq; if (d < 0) d += Pq;
                if (mpz_invert(inv.get_mpz_t(), d.get_mpz_t(), Pq.get_mpz_t()) == 0) return 0;
                S += inv;
            }
            S %= Pq; if (S < 0) S += Pq;
            mpz_class rq = S % q;
            if (rq != 0) return 0;   // should not happen
            mpz_class dig = S / q;   // in [0,P)
            rres[r] = dig.get_si() % P;
        }
        for (int r = 0; r < n; r++) {
            ll acc = 0;
            for (int c = 0; c < n; c++) acc = (acc + A[r][n + c] * rres[c]) % P;
            ll delta = md(-acc);
            x[var[r]] += q * (long)delta;
        }
        q = Pq;
    }
    // X = F x mod q, must lie in [0, F]
    vector<mpz_class> X(V);
    for (int i = 0; i < V; i++) {
        X[i] = (Fz * x[i]) % q; if (X[i] < 0) X[i] += q;
        if (X[i] > Fz) return 0;
    }
    if (X[s] != 0 || X[t] != Fz) return 0;
    // exact checks: differences nonzero, divide F^2/k, integer widths balance
    mpz_class F2(F2k);
    vector<mpz_class> bal(V, 0);
    for (int i = 0; i < V; i++) for (int j : (*NB)[i]) if (i < j) {
        mpz_class D = X[j] - X[i];
        if (D == 0) return 0;
        mpz_class aD = abs(D);
        if (F2 % aD != 0) return 0;
        mpz_class W = F2 / aD;        // grid width (scaled by F)
        // current from i to j (towards higher) contributes -W at lower end ... sign: 1/(x_i-x_j)
        if (D > 0) { bal[i] -= W; bal[j] += W; } else { bal[i] += W; bal[j] -= W; }
    }
    for (int i = 0; i < V; i++) {
        mpz_class want = (i == s) ? mpz_class(-(long)K) * Fz : (i == t ? mpz_class((long)K) * Fz : mpz_class(0));
        // bal is sum over neighbours of F^2/(k (X_i - X_j)) = (F/k) * sum F/(X_i-X_j) = F/k * (1/x sum)
        // sum 1/(x_i-x_j) = target  <=>  bal = target * F / k * ... ; compare scaled: bal * K == target*F*... see note
        mpz_class lhs = bal[i] * (long)K;       // = F^2 * sum 1/(X_i-X_j) = F * sum 1/(x_i-x_j)
        if (lhs != want) return 0;
    }
    Xout = X;
    return 1;
}
static int lift(const vector<int>& x0, vector<mpz_class>& Xout) { return lift_impl(x0, Xout); }

static string CURLINE;
static void solve_graph(const G& g) {
    n_graphs++;
    for (auto [a, b] : g.E) {
        n_choices++;
        int s = a, t = b;
        // ordinary adjacency: drop the distinguished edge
        vector<vector<int>> nb(g.V);
        for (auto [u, v] : g.E) if (!((u == s && v == t) || (u == t && v == s))) { nb[u].push_back(v); nb[v].push_back(u); }
        vector<Op> plan = make_plan(g, s, t, nb);
        if (getenv("PLANSTATS")) { int r=0; for (auto&o:plan) if(o.type==OP_BRANCH) r++; printf("R %d\n", r); continue; }
        bool done = false;
        for (int pr : PRIMES) {
            P = pr;
            for (int a2 = 1; a2 < P; a2++) { ll x = 1, b2 = a2, e = P - 2; while (e) { if (e & 1) x = x * b2 % P; b2 = b2 * b2 % P; e >>= 1; } inv_tab[a2] = x; }
            inv_tab[0] = 0;
            Vg = g.V; S_ = s; T_ = t; NB = &nb; PLAN = &plan;
            for (int i = 0; i < Vg; i++) xv[i] = -1;
            xv[s] = 0; xv[t] = 1;
            RES.clear();
            dfs(0);
            n_resid += RES.size();
            bool singular = false;
            vector<vector<mpz_class>> sols;
            for (auto& r : RES) {
                vector<mpz_class> X;
                int st = lift(r, X);
                if (st == -1) { singular = true; break; }
                n_lifted++;
                if (st == 1) sols.push_back(X); else n_offgrid++;
            }
            if (singular) { n_singular_retry++; continue; }
            for (auto& X : sols) {
                n_sol++;
                set<mpz_class> ds; bool distinct = true;
                for (int i = 0; i < g.V; i++) for (int j : nb[i]) if (i < j) {
                    mpz_class D = abs(X[i] - X[j]);
                    if (!ds.insert(D).second) distinct = false;
                }
                if (distinct) n_distinct++;
                printf("SOL %s %d %d %d", CURLINE.c_str(), s, t, distinct ? 1 : 0);
                for (int i = 0; i < g.V; i++) gmp_printf(" %Zd", X[i].get_mpz_t());
                printf("\n");
            }
            done = true; break;
        }
        if (!done) { n_unresolved++; printf("UNRESOLVED %lld %d %d\n", n_graphs, s, t); }
    }
}

int main(int argc, char** argv) {
    K = atoi(argv[1]);
    int first = argc > 2 ? atoi(argv[2]) : K + 1;
    for (int p = max(first, K + 1); (int)PRIMES.size() < 12; p++) {
        bool pr = p > 1; for (int d = 2; d * d <= p; d++) if (p % d == 0) { pr = false; break; }
        if (pr) PRIMES.push_back(p);
    }
    mpz_init(F); mpz_fac_ui(F, K);
    mpz_init(F2k); mpz_mul(F2k, F, F); mpz_divexact_ui(F2k, F2k, K);
    char line[4096];
    while (fgets(line, sizeof line, stdin)) {
        int V; char* p = line;
        if (sscanf(p, "%d", &V) != 1) continue;
        while (*p && *p != ' ') p++;
        while (*p == ' ') p++;
        G g; g.V = V; g.adj.assign(V, {});
        int v = 0;
        for (; *p && *p != '\n'; p++) {
            if (*p == ',') { v++; continue; }
            g.adj[v].push_back(*p - 'a');
        }
        for (int a = 0; a < V; a++) for (int b : g.adj[a]) if (a < b) g.E.push_back({a, b});
        if ((int)g.E.size() != K + 1) { fprintf(stderr, "edge count mismatch %zu\n", g.E.size()); return 2; }
        CURLINE = string(line); while (!CURLINE.empty() && (CURLINE.back()=='\n'||CURLINE.back()=='\r')) CURLINE.pop_back();
        solve_graph(g);
    }
    fprintf(stderr, "k=%d graphs=%lld choices=%lld residue_solutions=%lld lifted=%lld offgrid=%lld "
                    "exact_solutions=%lld distinct=%lld singular_retries=%lld unresolved=%lld dfs_nodes=%lld\n",
            K, n_graphs, n_choices, n_resid, n_lifted, n_offgrid, n_sol, n_distinct, n_singular_retry,
            n_unresolved, n_nodes);
    fflush(stdout);
}
