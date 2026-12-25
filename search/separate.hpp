#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdlib>
#include <cstdint>
#include <vector>
#include <cstdio>
#include <cstring>

// PROOF STREAM (added by the BIOSxDELIRIUM lab, 24 December 2026): the solver is unchanged, but every use of a row is written to a journal;
// when a branch is excluded, the part of the journal behind the contradiction is printed. It is checked by check/verify_stream.cpp, which shares no code with this file.
namespace svid {
struct Out {
    std::vector<unsigned char> b;
    bool on = false;
    void flush() { if (!b.empty() && fwrite(b.data(), 1, b.size(), stdout) != b.size()) abort(); b.clear(); }
    void u8(unsigned v) { b.push_back((unsigned char)v); }
    void u16(unsigned v) { u8(v & 255); u8(v >> 8 & 255); }
    void u32(unsigned v) { u16(v & 65535); u16(v >> 16); }
    void bytes(const unsigned char *p, size_t n) { b.insert(b.end(), p, p + n); if (b.size() > (1u << 20)) flush(); }
};
inline Out out;
struct Journal {
    std::vector<unsigned char> b;
    void u8(unsigned v) { b.push_back((unsigned char)v); }
    void u16(unsigned v) { u8(v & 255); u8(v >> 8 & 255); }
    void u32(unsigned v) { u16(v & 65535); u16(v >> 16); }
};
} // namespace svid

// Integer separation for a collection of positive area identities.
// Unknowns are real, scaled logarithms of triangle areas.
// No discretization is imposed on the unknowns.
namespace sep {
using i64 = std::int64_t;
using i128 = __int128_t;
using id = std::uint16_t;
constexpr int MAX_N = 16;
constexpr int MAX_D = 1 + MAX_N * (MAX_N - 1) * (MAX_N - 2) / 6;
constexpr int bits = 24;
constexpr int L = 1 << bits;
constexpr int W = 256;
constexpr int unit = L / 128;
constexpr int limit = 12 * 128;

// Return a lower bound for L log2(a/b).
inline i64 lg(int a, int b) {
    assert(a > 0 && b > 0);
    i64 p = a, q = b, res = 0;
    while (p < q) {
        p *= 2;
        res -= L;
    }
    while (p >= 2 * q) {
        q *= 2;
        res += L;
    }
    const i64 one = i64(1) << 60;
    i64 f = i128(p) * one / q;
    for (int v = L / 2; v; v /= 2) {
        f = i128(f) * f / one;
        if (f >= 2 * one) {
            f /= 2;
            res += v;
        }
    }
    return res;
}
struct Tables {
    int slope[limit + 1], expo[limit + 1];
    i64 entropy[W + 1], loglo[W + MAX_N + 1], loghi[W + MAX_N + 1];
    Tables() {
        for (int i = 1; i <= W + MAX_N; i++) {
            loglo[i] = lg(i, 1);
            loghi[i] = -lg(1, i);
        }
        for (int i = 0; i <= W; i++) {
            int j = W - i;
            entropy[i] = (i ? i * lg(W, i) : 0) + (j ? j * lg(W, j) : 0);
        }
        int z = 256;
        for (int d = 0; d <= limit; d++) {
            int k = 0;
            for (int j = 1; j <= W / 2; j++)
                if (entropy[j] - entropy[k] > i64(j - k) * d * unit) k = j;
            slope[d] = k;
            // weights for sums. Accuracy of this heuristic is immaterial.
            int top = 1 << 20;
            while (z < top) {
                int m = (z + top + 1) / 2;
                if (lg(m, 256) <= d * unit)
                    z = m;
                else
                    top = m - 1;
            }
            expo[d] = z;
        }
    }
};
inline Tables tb;
struct Product {
    id a, b, c, d, e, f;
    std::uint32_t src = 0; // index of the five-point relation * 4 + position of the single term
}; // ab = cd + ef
struct Sum {
    id a, len, rhs[MAX_N]; // a = sum(rhs), a=0 denotes hull
};
struct System {
    std::vector<Product> prod;
    std::vector<Sum> sums;
    int dim;
    i64 lo[MAX_D], hi[MAX_D];
    void clear(int count, int hull_num, int hull_den) {
        dim = count;
        prod.clear();
        sums.clear();
        assert(dim < MAX_D);
        hi[0] = -lg(hull_den, hull_num);
        lo[0] = 0;
        for (int i = 1; i <= dim; i++) {
            lo[i] = 0;
            hi[i] = hi[0];
        }
    }
    void add_bound(int j, int bot, int top, int scale) {
        lo[j] = std::max(lo[j], lg(bot, scale));
        hi[j] = std::min(hi[j], -lg(scale, top));
    }
};
struct Vector {
    i64 x[MAX_D];
    i128 sum;
    void copy(const Vector &r, int n) {
        std::copy(r.x, r.x + n + 1, x);
        sum = r.sum;
    }
};
// Each update subtracts a positive multiple of a valid row g and adds
// that multiple of its constant c to sum, where g.y+c <= 0 is necessary.
// Thus a difference of two states encodes an inequality, independent
// of the initial state, the order of the rows, or the choice of weights.
struct Search {
    const System &s;
    Vector v;
    svid::Journal j_;
    size_t from = 0; // start of the journal segment that proves the contradiction
    Search(const System &z) : s(z) {
        v.x[0] = s.hi[0];
        v.sum = 0;
        for (int i = 1; i <= s.dim; i++) v.x[i] = (s.lo[i] + s.hi[i]) / 2;
    }
    void emit(int code) const { // op code, segment length, segment
        svid::out.u8(code);
        svid::out.u32(unsigned(j_.b.size() - from));
        svid::out.bytes(j_.b.data() + from, j_.b.size() - from);
    }
    bool impossible_since(const Vector &old) const {
        i128 bot = v.sum - old.sum;
        for (int i = 1; i <= s.dim; i++) {
            i64 g = old.x[i] - v.x[i];
            bot += i128(g) * (g >= 0 ? s.lo[i] : s.hi[i]);
        }
        return bot > 0;
    }
    inline void product(Product r) {
        auto [a, b, c, d, e, f, src] = r;
        i64 *x = v.x, h = x[a] + x[b], u = x[c] + x[d], w = x[e] + x[f];
        if (std::max(u, w) + L <= h) return;
        int k = tb.slope[std::min<i64>(limit, std::abs(u - w) / unit)];
        i64 con = tb.entropy[k];
        if (u > w) k = W - k;
        int j = W - k;
        i64 gap = con + u * k + w * j - h * W;
        if (gap <= 0) return;
        int norm = 2 * (W * W + k * k + j * j);
        i64 step = std::min<i64>(1 << 20, (gap + norm / 2) / norm);
        v.sum += i128(con) * step;
        if (svid::out.on) j_.u8(1), j_.u32(src), j_.u16(k), j_.u32(unsigned(step));
        x[a] += step * W;
        x[b] += step * W;
        x[c] -= step * k;
        x[d] -= step * k;
        x[e] -= step * j;
        x[f] -= step * j;
    }
    inline void addition(const Sum &r) {
        i64 *x = v.x;
        int ww[MAX_N], total = 0;
        for (int j = 0; j < r.len; j++) {
            i64 d = x[r.rhs[j]] / unit;
            int k = tb.expo[std::clamp<i64>(d, 0, limit)];
            ww[j] = k;
            total += k;
        }
        int q = 0, norm = 0;
        i64 val = 0, con = 0;
        for (int j = 0; j < r.len; j++) {
            i64 w = ww[j] = (i64(ww[j]) * W + total / 2) / total;
            q += w;
            if (w) {
                val += w * x[r.rhs[j]];
                con -= w * tb.loghi[w];
                norm += w * w;
            }
        }
        con += q * tb.loglo[q];
        if (!r.a)
            con -= q * x[0];
        else {
            norm += q * q;
            val -= q * x[r.a];
        }
        if (con + val <= 0) return;
        i64 step = std::min<i64>(1 << 20, (con + val + norm / 2) / norm);
        v.sum += i128(con) * step;
        if (svid::out.on) {
            j_.u8(2), j_.u16(r.a), j_.u8(r.len);
            for (int j = 0; j < r.len; j++) j_.u16(r.rhs[j]), j_.u16(ww[j]);
            j_.u32(unsigned(step));
        }
        if (r.a) x[r.a] += q * step;
        for (int j = 0; j < r.len; j++) x[r.rhs[j]] -= ww[j] * step;
    }
    void clip() {
        for (int i = 1; i <= s.dim; i++) {
            i64 y = std::clamp(v.x[i], s.lo[i], s.hi[i]);
            v.sum += i128(y) * (y - v.x[i]);
            v.x[i] = y;
        }
    }
    int solve(int passes) {
        Vector begin, last, mid;
        begin.copy(v, s.dim);
        size_t jb = j_.b.size(), jl = jb, jm = jb;
        for (int i = 1; i <= passes; i++) {
            last.copy(v, s.dim);
            jl = j_.b.size();
            if ((i & (i - 1)) == 0) mid.copy(v, s.dim), jm = jl;
            for (auto r : s.prod) product(r);
            for (auto &r : s.sums) addition(r);
            clip();
            if (impossible_since(last)) { from = jl; return i; }
            if (impossible_since(mid)) { from = jm; return i; }
            if (impossible_since(begin)) { from = jb; return i; }
        }
        return 0;
    }
};
} // namespace sep
