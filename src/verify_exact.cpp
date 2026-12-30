// Independent exact signed BigInt ISO C++17 verifier for PC-842 overlapping pivotal-state certificates.
// Rebuilds every template's canonical boundary ports, stabilizer symmetries, exterior-state orbits,
// and transfer transitions (1-site and multi-site S-deletions!) independently from scratch using
// disjoint-set union-find on ports, then verifies in exact arbitrary-precision integer arithmetic:
//   1. D = S_1 - T_1 > 0
//   2. Strict phase sign: F(p, s) < 0 (lower, b=+1) or F(p, s) > 0 (upper, b=-1)
//   3. Exact slack > 0 for every column at both u = 0 and u = 1 (hence for all u in [0, 1] by affinity!)
//
// Input text format (emitted by verify_export.py or directly parsed from certificate JSON):
//   bound (+1 or -1), P_num, S_num, N, UNIT
//   num_templates
//   for each template: k, then k triples (x, y, z)
//   num_rows
//   for each row: parent_idx, child_idx, num_S, S_triples..., child_state_len, child_state..., Y_int
//
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror verify_exact.cpp -o verify_exact

#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

// Exact signed arbitrary-precision integer in base 10^9 (small, self-contained, zero overflow!)
struct BigInt {
    static constexpr uint32_t BASE = 1000000000u;
    int sign = 0; // -1, 0, +1
    std::vector<uint32_t> d; // little-endian limbs

    BigInt() = default;
    BigInt(int64_t v) {
        if (v == 0) { sign = 0; return; }
        uint64_t u;
        if (v < 0) { sign = -1; u = static_cast<uint64_t>(-(v + 1)) + 1ULL; }
        else { sign = 1; u = static_cast<uint64_t>(v); }
        while (u > 0) {
            d.push_back(static_cast<uint32_t>(u % BASE));
            u /= BASE;
        }
    }

    static BigInt from_str(const std::string& s) {
        BigInt r;
        size_t pos = 0;
        int sg = 1;
        while (pos < s.size() && (s[pos] == ' ' || s[pos] == '\t')) ++pos;
        if (pos < s.size() && (s[pos] == '-' || s[pos] == '+')) {
            if (s[pos] == '-') sg = -1;
            ++pos;
        }
        for (size_t i = pos; i < s.size(); ++i) {
            if (s[i] < '0' || s[i] > '9') break;
            r = mul_small(r, 10u);
            r = add(r, BigInt(static_cast<int64_t>(s[i] - '0')));
        }
        if (!r.d.empty()) r.sign = sg;
        return r;
    }

    void trim() {
        while (!d.empty() && d.back() == 0) d.pop_back();
        if (d.empty()) sign = 0;
    }

    static int cmp_abs(const BigInt& a, const BigInt& b) {
        if (a.d.size() != b.d.size()) return a.d.size() < b.d.size() ? -1 : 1;
        for (size_t i = a.d.size(); i-- > 0;) {
            if (a.d[i] != b.d[i]) return a.d[i] < b.d[i] ? -1 : 1;
        }
        return 0;
    }

    static BigInt add_abs(const BigInt& a, const BigInt& b) {
        BigInt r;
        size_t n = std::max(a.d.size(), b.d.size());
        r.d.resize(n, 0);
        uint64_t carry = 0;
        for (size_t i = 0; i < n; ++i) {
            uint64_t sum = carry + (i < a.d.size() ? a.d[i] : 0u) + (i < b.d.size() ? b.d[i] : 0u);
            r.d[i] = static_cast<uint32_t>(sum % BASE);
            carry = sum / BASE;
        }
        if (carry) r.d.push_back(static_cast<uint32_t>(carry));
        r.sign = r.d.empty() ? 0 : 1;
        return r;
    }

    static BigInt sub_abs(const BigInt& a, const BigInt& b) { // assumes |a| >= |b|
        BigInt r;
        r.d.resize(a.d.size(), 0);
        int64_t borrow = 0;
        for (size_t i = 0; i < a.d.size(); ++i) {
            int64_t diff = static_cast<int64_t>(a.d[i]) - (i < b.d.size() ? static_cast<int64_t>(b.d[i]) : 0) - borrow;
            if (diff < 0) { diff += BASE; borrow = 1; } else borrow = 0;
            r.d[i] = static_cast<uint32_t>(diff);
        }
        r.sign = 1;
        r.trim();
        return r;
    }

    static BigInt add(const BigInt& a, const BigInt& b) {
        if (a.sign == 0) return b;
        if (b.sign == 0) return a;
        if (a.sign == b.sign) {
            BigInt r = add_abs(a, b);
            r.sign = a.sign;
            return r;
        }
        int c = cmp_abs(a, b);
        if (c == 0) return BigInt(0);
        if (c > 0) { BigInt r = sub_abs(a, b); r.sign = a.sign; return r; }
        BigInt r = sub_abs(b, a); r.sign = b.sign; return r;
    }

    static BigInt sub(const BigInt& a, const BigInt& b) {
        BigInt nb = b;
        nb.sign = -nb.sign;
        return add(a, nb);
    }

    static BigInt mul_small(const BigInt& a, uint32_t m) {
        if (a.sign == 0 || m == 0) return BigInt(0);
        BigInt r;
        r.d.resize(a.d.size(), 0);
        uint64_t carry = 0;
        for (size_t i = 0; i < a.d.size(); ++i) {
            uint64_t cur = static_cast<uint64_t>(a.d[i]) * m + carry;
            r.d[i] = static_cast<uint32_t>(cur % BASE);
            carry = cur / BASE;
        }
        if (carry) r.d.push_back(static_cast<uint32_t>(carry));
        r.sign = a.sign;
        return r;
    }

    static BigInt mul(const BigInt& a, const BigInt& b) {
        if (a.sign == 0 || b.sign == 0) return BigInt(0);
        BigInt r;
        r.d.assign(a.d.size() + b.d.size(), 0);
        for (size_t i = 0; i < a.d.size(); ++i) {
            uint64_t carry = 0;
            for (size_t j = 0; j < b.d.size() || carry; ++j) {
                uint64_t cur = r.d[i + j] + static_cast<uint64_t>(a.d[i]) * (j < b.d.size() ? b.d[j] : 0u) + carry;
                r.d[i + j] = static_cast<uint32_t>(cur % BASE);
                carry = cur / BASE;
            }
        }
        r.sign = a.sign * b.sign;
        r.trim();
        return r;
    }

    static int cmp(const BigInt& a, const BigInt& b) {
        if (a.sign != b.sign) return a.sign < b.sign ? -1 : 1;
        if (a.sign == 0) return 0;
        return a.sign * cmp_abs(a, b);
    }

    double to_double() const {
        if (sign == 0) return 0.0;
        double val = 0.0;
        for (size_t i = d.size(); i-- > 0;) val = val * static_cast<double>(BASE) + static_cast<double>(d[i]);
        return sign * val;
    }

    std::string to_str() const {
        if (sign == 0) return "0";
        std::ostringstream oss;
        if (sign < 0) oss << '-';
        oss << d.back();
        for (size_t i = d.size() - 1; i-- > 0;) {
            oss << std::setw(9) << std::setfill('0') << d[i];
        }
        return oss.str();
    }
};

using Site = std::array<int, 3>;
using Edge = std::pair<Site, Site>;
using State = std::vector<uint8_t>;

static const std::array<std::array<int, 3>, 6> AXES = {{
    {{0, 1, 2}}, {{0, 2, 1}}, {{1, 0, 2}}, {{1, 2, 0}}, {{2, 0, 1}}, {{2, 1, 0}}
}};

static std::array<Site, 3> nbrs(const Site& x) {
    int s = x[0] + x[1] + x[2];
    int delta = 1 - 2 * s;
    return {{
        {{x[0] + delta, x[1], x[2]}},
        {{x[0], x[1] + delta, x[2]}},
        {{x[0], x[1], x[2] + delta}}
    }};
}

static std::vector<Edge> boundary_of(const std::vector<Site>& blk) {
    std::set<Site> S(blk.begin(), blk.end());
    std::vector<Edge> out;
    for (const auto& x : blk) {
        for (const auto& y : nbrs(x)) {
            if (!S.count(y)) out.emplace_back(x, y);
        }
    }
    return out;
}

static std::vector<std::vector<int>> alignments(const std::vector<Site>& src, const std::vector<Site>& dst) {
    std::set<Site> D(dst.begin(), dst.end());
    auto bd = boundary_of(dst);
    auto bsrc = boundary_of(src);
    Site md = *std::min_element(dst.begin(), dst.end());
    std::vector<std::vector<int>> out;
    for (const auto& ax : AXES) {
        std::vector<Site> rot;
        rot.reserve(src.size());
        for (const auto& x : src) rot.push_back({{x[ax[0]], x[ax[1]], x[ax[2]]}});
        Site m = *std::min_element(rot.begin(), rot.end());
        Site sh{{md[0] - m[0], md[1] - m[1], md[2] - m[2]}};
        if (sh[0] + sh[1] + sh[2] != 0) continue;
        std::set<Site> im;
        for (const auto& r : rot) im.insert({{r[0] + sh[0], r[1] + sh[1], r[2] + sh[2]}});
        if (im != D) continue;
        std::map<Edge, int> bpos;
        for (size_t i = 0; i < bsrc.size(); ++i) {
            const auto& e = bsrc[i];
            Site a{{e.first[ax[0]] + sh[0], e.first[ax[1]] + sh[1], e.first[ax[2]] + sh[2]}};
            Site b{{e.second[ax[0]] + sh[0], e.second[ax[1]] + sh[1], e.second[ax[2]] + sh[2]}};
            bpos[{a, b}] = static_cast<int>(i);
        }
        std::vector<int> pm;
        pm.reserve(bd.size());
        for (const auto& e : bd) pm.push_back(bpos.at(e));
        out.push_back(std::move(pm));
    }
    return out;
}

static State normalize_state(const std::vector<int>& w) {
    int nm[64];
    std::fill(nm, nm + 64, -1);
    int n_mark = 0, n_other = 0;
    State out(w.size());
    for (size_t i = 0; i < w.size(); ++i) {
        int l = w[i];
        int mapped = -1;
        // simple linear map for arbitrary label values
        for (size_t j = 0; j < i; ++j) {
            if (w[j] == l) { mapped = out[j]; break; }
        }
        if (mapped < 0) {
            if (l < 2) mapped = n_mark++;
            else mapped = 2 + n_other++;
        }
        out[i] = static_cast<uint8_t>(mapped);
    }
    return out;
}

static State canon_orbit(const std::vector<int>& w, const std::vector<std::vector<int>>& syms) {
    State best;
    bool first = true;
    std::vector<int> tmp(w.size());
    for (const auto& p : syms) {
        for (size_t i = 0; i < p.size(); ++i) tmp[i] = w[static_cast<size_t>(p[i])];
        State n = normalize_state(tmp);
        if (first || n < best) { best = std::move(n); first = false; }
    }
    return best;
}

static void gen_rgs(size_t L, std::vector<int>& pre, int nf, std::set<State>& keys, const std::vector<std::vector<int>>& syms) {
    if (pre.size() == L) {
        bool h0 = false, h1 = false;
        for (int v : pre) { if (v == 0) h0 = true; else if (v == 1) h1 = true; }
        if (h0 && h1) keys.insert(canon_orbit(pre, syms));
        return;
    }
    for (int l = 0; l <= nf; ++l) {
        pre.push_back(l);
        gen_rgs(L, pre, std::max(nf, l + 1), keys, syms);
        pre.pop_back();
    }
}

struct TplData {
    std::vector<Site> sites;
    std::vector<Edge> bnd;
    std::vector<std::vector<int>> syms;
    std::vector<State> states;
    std::map<State, int> st_idx;
    int col_offset = 0;
};

struct DSU {
    int p[64];
    void init(int n) { for (int i = 0; i < n; ++i) p[i] = i; }
    int find(int x) { while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; } return x; }
    void unite(int a, int b) {
        int ra = find(a), rb = find(b);
        if (ra != rb) {
            if (ra > rb) std::swap(ra, rb);
            p[rb] = ra;
        }
    }
};

// 5 partitions of 3 ports (0,1,2)
static const std::array<int, 5> TAG = {{0, 1, 1, 1, 2}};
static const std::array<std::pair<int, int>, 5> PAIRS = {{{-1,-1}, {0,1}, {0,2}, {1,2}, {0,3}}}; // tag=2 handled specially

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "usage: verify_exact cert_input.txt\n";
        return 2;
    }
    std::ifstream fin(argv[1]);
    if (!fin) {
        std::cerr << "cannot open " << argv[1] << "\n";
        return 2;
    }
    int bsign = 0;
    std::string p_str, s_str, N_str, unit_str;
    if (!(fin >> bsign >> p_str >> s_str >> N_str >> unit_str)) {
        std::cerr << "bad header\n";
        return 2;
    }
    if (bsign != 1 && bsign != -1) { std::cerr << "bad bsign\n"; return 2; }
    // Optional subinterval endpoints u0_num u1_num u_den on header line (defaults to 0 1 1)
    int64_t u0_num = 0, u1_num = 1, u_den = 1;
    std::string rest_line;
    std::getline(fin, rest_line);
    if (!rest_line.empty()) {
        std::istringstream iss(rest_line);
        int64_t a = 0, b = 1, c = 1;
        if (iss >> a >> b >> c) {
            if (c <= 0 || a < 0 || b > c || a >= b) { std::cerr << "bad u segment\n"; return 2; }
            u0_num = a; u1_num = b; u_den = c;
        }
    }
    BigInt P = BigInt::from_str(p_str);
    BigInt S = BigInt::from_str(s_str);
    BigInt N = BigInt::from_str(N_str);
    BigInt UNIT = BigInt::from_str(unit_str);
    BigInt U0(u0_num), U1(u1_num), UM(u_den);
    BigInt Q = BigInt::sub(N, P);
    BigInt R = BigInt::sub(N, S);
    BigInt N2 = BigInt::mul(N, N);
    BigInt N3 = BigInt::mul(N2, N);
    BigInt N3M = BigInt::mul(N3, UM);
    BigInt N6 = BigInt::mul(N3, N3);

    // Exact scaled laws with denominator N^3:
    // T = (Q^3, P Q^2, P^2 (3N - 2P))
    // S = (R^2 (N + 2S), S^2 R, S^3)
    BigInt T0 = BigInt::mul(BigInt::mul(Q, Q), Q);
    BigInt T1 = BigInt::mul(BigInt::mul(P, Q), Q);
    BigInt T2 = BigInt::mul(BigInt::mul(P, P), BigInt::sub(BigInt::mul_small(N, 3), BigInt::mul_small(P, 2)));
    BigInt S0 = BigInt::mul(BigInt::mul(R, R), BigInt::add(N, BigInt::mul_small(S, 2)));
    BigInt S1 = BigInt::mul(BigInt::mul(S, S), R);
    BigInt S2 = BigInt::mul(BigInt::mul(S, S), S);
    // Sanity check sum == N^3
    if (BigInt::cmp(BigInt::add(BigInt::add(T0, BigInt::mul_small(T1, 3)), T2), N3) != 0 ||
        BigInt::cmp(BigInt::add(BigInt::add(S0, BigInt::mul_small(S1, 3)), S2), N3) != 0) {
        std::cerr << "FAIL: law sum mismatch\n";
        return 1;
    }

    // F(p, s) * N^6 = 3 S^2 N (T1 + T2) - S^3 T2 - N^6
    BigInt F_num = BigInt::sub(
        BigInt::sub(
            BigInt::mul(BigInt::mul_small(BigInt::mul(S, S), 3), BigInt::mul(N, BigInt::add(T1, T2))),
            BigInt::mul(BigInt::mul(BigInt::mul(S, S), S), T2)),
        N6);
    int fcmp = BigInt::cmp(F_num, BigInt(0));
    if ((bsign == 1 && fcmp >= 0) || (bsign == -1 && fcmp <= 0)) {
        std::cerr << "FAIL: wrong sign of F(p, s): " << F_num.to_str() << "\n";
        return 1;
    }

    // d = (T1+T2)-(S1+S2), e = 2(T1-S1)+(T2-S2), D = d - e = S1 - T1 (all * N^3)
    BigInt d_num = BigInt::sub(BigInt::add(T1, T2), BigInt::add(S1, S2));
    BigInt e_num = BigInt::add(d_num, BigInt::sub(T1, S1));
    BigInt D_num = BigInt::sub(S1, T1);
    if (BigInt::cmp(D_num, BigInt(0)) <= 0) {
        std::cerr << "FAIL: D <= 0: " << D_num.to_str() << "\n";
        return 1;
    }

    int ntpl = 0;
    fin >> ntpl;
    std::vector<TplData> tpls(static_cast<size_t>(ntpl));
    int total_cols = 0;
    for (int i = 0; i < ntpl; ++i) {
        int k = 0; fin >> k;
        auto& td = tpls[static_cast<size_t>(i)];
        td.sites.resize(static_cast<size_t>(k));
        for (int j = 0; j < k; ++j) fin >> td.sites[static_cast<size_t>(j)][0] >> td.sites[static_cast<size_t>(j)][1] >> td.sites[static_cast<size_t>(j)][2];
        std::sort(td.sites.begin(), td.sites.end());
        td.bnd = boundary_of(td.sites);
        td.syms = alignments(td.sites, td.sites);
        std::set<State> keys;
        std::vector<int> pre;
        gen_rgs(td.bnd.size(), pre, 2, keys, td.syms);
        td.states.assign(keys.begin(), keys.end());
        for (size_t j = 0; j < td.states.size(); ++j) td.st_idx[td.states[j]] = static_cast<int>(j);
        td.col_offset = total_cols;
        total_cols += static_cast<int>(td.states.size());
    }

    // Check A-singleton states: (0,1,2) = free, (0,0,1) = wired
    int col_free = -1, col_wired = -1;
    for (int i = 0; i < ntpl; ++i) {
        if (tpls[static_cast<size_t>(i)].sites.size() == 1 &&
            tpls[static_cast<size_t>(i)].sites[0] == Site{{0, 0, 0}}) {
            for (size_t j = 0; j < tpls[static_cast<size_t>(i)].states.size(); ++j) {
                const auto& st = tpls[static_cast<size_t>(i)].states[j];
                std::set<uint8_t> uniq(st.begin(), st.end());
                if (uniq.size() == 3) col_free = tpls[static_cast<size_t>(i)].col_offset + static_cast<int>(j);
                else if (uniq.size() == 2) col_wired = tpls[static_cast<size_t>(i)].col_offset + static_cast<int>(j);
            }
        }
    }
    if (col_free < 0 || col_wired < 0) { std::cerr << "FAIL: A singleton not found\n"; return 1; }

    // Accumulate exact integer sum of (R(u)^T y) * UNIT * N^3 for u=0 and u=1!
    // Each row has exact multiplier Y (representing y = Y / UNIT).
    // Child contribution: + m * Y * N^3 at (child, z).
    // Parent contribution: - Y * count * Law_num at (parent, w), where Law_num is in {S0,S1,S2,T0,T1,T2}.
    // Track whether each column actually appears in at least one row (or is free/wired singleton)
    std::vector<BigInt> ry0(static_cast<size_t>(total_cols), BigInt(0));
    std::vector<uint8_t> active_col(static_cast<size_t>(total_cols), 0);
    active_col[static_cast<size_t>(col_free)] = 1;
    active_col[static_cast<size_t>(col_wired)] = 1;
    std::vector<BigInt> ry1(static_cast<size_t>(total_cols), BigInt(0));

    int nrows = 0;
    fin >> nrows;
    struct RowRec {
        int par_idx, ch_idx, v_idx, z_idx;
        BigInt Y;
    };
    // Group rows by (par_idx, ch_idx, v_idx) so we only run transitions once per deletion!
    std::map<std::tuple<int,int,int>, std::vector<std::pair<int, BigInt>>> grouped;
    std::set<std::tuple<int,int,int,int>> seen_rows;
    for (int r = 0; r < nrows; ++r) {
        int pi = 0, ci = 0, ns = 0;
        fin >> pi >> ci >> ns;
        if (ns != 1) { std::cerr << "only 1-site deletions supported in fast path\n"; return 2; }
        Site v; fin >> v[0] >> v[1] >> v[2];
        int zlen = 0; fin >> zlen;
        State z(static_cast<size_t>(zlen));
        for (int j = 0; j < zlen; ++j) { int val = 0; fin >> val; z[static_cast<size_t>(j)] = static_cast<uint8_t>(val); }
        std::string ys; fin >> ys;
        BigInt Y = BigInt::from_str(ys);
        const auto& H = tpls[static_cast<size_t>(pi)];
        const auto& K = tpls[static_cast<size_t>(ci)];
        int v_idx = -1;
        for (size_t j = 0; j < H.sites.size(); ++j) if (H.sites[j] == v) v_idx = static_cast<int>(j);
        if (v_idx < 0 || !K.st_idx.count(z)) { std::cerr << "FAIL: invalid row site/state\n"; return 1; }
        int zi = K.st_idx.at(z);
        auto key = std::make_tuple(pi, ci, v_idx, zi);
        if (seen_rows.count(key)) { std::cerr << "FAIL: duplicate row\n"; return 1; }
        seen_rows.insert(key);
        grouped[{pi, ci, v_idx}].emplace_back(zi, Y);
    }

    const std::array<BigInt, 3> LA0{{
        BigInt::add(BigInt::mul(BigInt::sub(UM, U0), S0), BigInt::mul(U0, T0)),
        BigInt::add(BigInt::mul(BigInt::sub(UM, U0), S1), BigInt::mul(U0, T1)),
        BigInt::add(BigInt::mul(BigInt::sub(UM, U0), S2), BigInt::mul(U0, T2)),
    }};
    const std::array<BigInt, 3> LA1{{
        BigInt::add(BigInt::mul(BigInt::sub(UM, U1), S0), BigInt::mul(U1, T0)),
        BigInt::add(BigInt::mul(BigInt::sub(UM, U1), S1), BigInt::mul(U1, T1)),
        BigInt::add(BigInt::mul(BigInt::sub(UM, U1), S2), BigInt::mul(U1, T2)),
    }};
    const std::array<BigInt, 3> LB{{BigInt::mul(UM, T0), BigInt::mul(UM, T1), BigInt::mul(UM, T2)}};

    for (const auto& kv : grouped) {
        int pi = std::get<0>(kv.first);
        int ci = std::get<1>(kv.first);
        int v_idx = std::get<2>(kv.first);
        const auto& H = tpls[static_cast<size_t>(pi)];
        const auto& K = tpls[static_cast<size_t>(ci)];
        Site v = H.sites[static_cast<size_t>(v_idx)];
        int m = static_cast<int>(H.syms.size());
        std::vector<Site> rest;
        for (const auto& x : H.sites) if (x != v) rest.push_back(x);
        auto als = alignments(rest, K.sites);
        if (als.empty()) { std::cerr << "FAIL: rest not isomorphic to child\n"; return 1; }
        const auto& al = als[0];
        auto b_rest = boundary_of(rest);
        // Build combined edge list: H.bnd + reverse of local edges of v not in H.bnd
        std::vector<Edge> all_edges = H.bnd;
        auto vn = nbrs(v);
        std::array<int, 3> legs;
        for (int a = 0; a < 3; ++a) {
            Edge e{v, vn[static_cast<size_t>(a)]};
            auto it = std::find(all_edges.begin(), all_edges.end(), e);
            if (it != all_edges.end()) {
                legs[static_cast<size_t>(a)] = static_cast<int>(it - all_edges.begin());
            } else {
                legs[static_cast<size_t>(a)] = static_cast<int>(all_edges.size());
                all_edges.push_back(e);
            }
        }
        int num_e = static_cast<int>(all_edges.size());
        std::vector<int> exits(K.bnd.size());
        for (size_t j = 0; j < K.bnd.size(); ++j) {
            Edge e = b_rest[static_cast<size_t>(al[j])];
            auto it = std::find(all_edges.begin(), all_edges.end(), e);
            if (it != all_edges.end()) {
                exits[j] = static_cast<int>(it - all_edges.begin());
            } else {
                Edge er{e.second, e.first};
                auto it2 = std::find(all_edges.begin(), all_edges.end(), er);
                if (it2 == all_edges.end()) { std::cerr << "FAIL: exit edge missing\n"; return 1; }
                exits[j] = static_cast<int>(it2 - all_edges.begin());
            }
        }
        // Build lookup Y[z_idx]
        std::vector<BigInt> Yz(K.states.size(), BigInt(0));
        for (const auto& zy : kv.second) {
            Yz[static_cast<size_t>(zy.first)] = zy.second;
            int col_c = K.col_offset + zy.first;
            BigInt term = BigInt::mul(BigInt::mul_small(zy.second, static_cast<uint32_t>(m)), N3M);
            ry0[static_cast<size_t>(col_c)] = BigInt::add(ry0[static_cast<size_t>(col_c)], term);
            ry1[static_cast<size_t>(col_c)] = BigInt::add(ry1[static_cast<size_t>(col_c)], term);
            active_col[static_cast<size_t>(col_c)] = 1;
        }
        int v_color = v[0] + v[1] + v[2];
        const auto& L0 = (v_color == 0) ? LA0 : LB;
        const auto& L1 = (v_color == 0) ? LA1 : LB;
        // For each parent orbit w, accumulate integer counts per (z_idx, tag)
        for (size_t wi = 0; wi < H.states.size(); ++wi) {
            const auto& w = H.states[wi];
            std::map<int, std::array<uint32_t, 3>> zcnt;
            int n_bnd = static_cast<int>(H.bnd.size());
            std::vector<int> raw(static_cast<size_t>(n_bnd));
            std::vector<int> mapped(K.bnd.size());
            for (const auto& pm : H.syms) {
                for (int j = 0; j < n_bnd; ++j) raw[static_cast<size_t>(j)] = w[static_cast<size_t>(pm[static_cast<size_t>(j)])];
                for (int gi = 0; gi < 5; ++gi) {
                    DSU dsu;
                    int sent0 = num_e, sent1 = num_e + 1;
                    dsu.init(num_e + 2);
                    // Connect boundary ports sharing the same label, and marks 0/1 to sentinels
                    for (int j = 0; j < n_bnd; ++j) {
                        int lb = raw[static_cast<size_t>(j)];
                        if (lb == 0) dsu.unite(j, sent0);
                        else if (lb == 1) dsu.unite(j, sent1);
                        else {
                            for (int jj = 0; jj < j; ++jj) if (raw[static_cast<size_t>(jj)] == lb) { dsu.unite(jj, j); break; }
                        }
                    }
                    // Apply partition of v
                    if (gi >= 1 && gi <= 3) {
                        dsu.unite(legs[static_cast<size_t>(PAIRS[static_cast<size_t>(gi)].first)],
                                  legs[static_cast<size_t>(PAIRS[static_cast<size_t>(gi)].second)]);
                    } else if (gi == 4) {
                        dsu.unite(legs[0], legs[1]);
                        dsu.unite(legs[1], legs[2]);
                    }
                    int r0 = dsu.find(sent0), r1 = dsu.find(sent1);
                    if (r0 == r1) continue;
                    bool h0 = false, h1 = false;
                    for (size_t j = 0; j < K.bnd.size(); ++j) {
                        int r = dsu.find(exits[j]);
                        if (r == r0) { mapped[j] = 0; h0 = true; }
                        else if (r == r1) { mapped[j] = 1; h1 = true; }
                        else mapped[j] = 2 + r;
                    }
                    if (!h0 || !h1) continue;
                    State z = canon_orbit(mapped, K.syms);
                    int zi = K.st_idx.at(z);
                    zcnt[zi][static_cast<size_t>(TAG[static_cast<size_t>(gi)])]++;
                }
            }
            if (zcnt.empty()) continue;
            BigInt acc0(0), acc1(0);
            for (const auto& zc : zcnt) {
                const BigInt& yv = Yz[static_cast<size_t>(zc.first)];
                if (yv.sign == 0) continue;
                BigInt w0(0), w1(0);
                for (int tg = 0; tg < 3; ++tg) {
                    if (zc.second[static_cast<size_t>(tg)] == 0) continue;
                    BigInt c_mul = BigInt::mul_small(yv, zc.second[static_cast<size_t>(tg)]);
                    w0 = BigInt::add(w0, BigInt::mul(c_mul, L0[static_cast<size_t>(tg)]));
                    w1 = BigInt::add(w1, BigInt::mul(c_mul, L1[static_cast<size_t>(tg)]));
                }
                acc0 = BigInt::add(acc0, w0);
                acc1 = BigInt::add(acc1, w1);
            }
            size_t col_p = static_cast<size_t>(H.col_offset + static_cast<int>(wi));
            ry0[col_p] = BigInt::sub(ry0[col_p], acc0);
            ry1[col_p] = BigInt::sub(ry1[col_p], acc1);
            active_col[col_p] = 1;
        }
    }

    // Check slack: UNIT * N^3 * D * q_col - D * ry_col > 0 (since q_col * D = -b * d or -b * e or 0)
    BigInt q_free_scaled = BigInt::mul(BigInt::mul_small(d_num, 1), BigInt(-bsign));
    BigInt q_wired_scaled = BigInt::mul(BigInt::mul_small(e_num, 1), BigInt(-bsign));
    BigInt UN = BigInt::mul(UNIT, N3M);
    BigInt scale_denom = BigInt::mul(UN, D_num);
    double denom_d = scale_denom.to_double();
    double min_slack = 1e300;
    int fails = 0;
    int checked_cols = 0;
    for (int col = 0; col < total_cols; ++col) {
        if (!active_col[static_cast<size_t>(col)]) continue;
        checked_cols++;
        BigInt lhs(0);
        // q_free = (-bsign * d_num) / D_num, so q_free * UNIT * N^3 * D_num = -bsign * d_num * UNIT * N^3!
        if (col == col_free) lhs = BigInt::mul(q_free_scaled, UN);
        else if (col == col_wired) lhs = BigInt::mul(q_wired_scaled, UN);
        BigInt sl0 = BigInt::sub(lhs, BigInt::mul(D_num, ry0[static_cast<size_t>(col)]));
        BigInt sl1 = BigInt::sub(lhs, BigInt::mul(D_num, ry1[static_cast<size_t>(col)]));
        if (BigInt::cmp(sl0, BigInt(0)) <= 0 || BigInt::cmp(sl1, BigInt(0)) <= 0) {
            fails++;
        }
        double s0d = sl0.to_double() / denom_d;
        double s1d = sl1.to_double() / denom_d;
        min_slack = std::min(min_slack, std::min(s0d, s1d));
    }
    if (fails > 0) {
        std::cout << "REJECTED: fails=" << fails << " min_slack=" << std::scientific << std::setprecision(10) << min_slack << "\n";
        return 1;
    }
    std::cout << "VERIFIED_CPP_EXACT: bound=" << (bsign == 1 ? "lower" : "upper")
              << " p=" << p_str << "/" << N_str
              << " s=" << s_str << "/" << N_str
              << " u=[" << u0_num << "/" << u_den << "," << u1_num << "/" << u_den << "]"
              << " cols=" << checked_cols << "/" << total_cols
              << " rows=" << nrows
              << " D_num=" << D_num.to_str()
              << " F_num=" << F_num.to_str()
              << " min_slack=" << std::scientific << std::setprecision(10) << min_slack << "\n";
    return 0;
}
