#pragma once
// PROOF STREAM (added by the BIOSxDELIRIUM lab, 24 December 2026): the search of Rhys Chappell (MIT) is unchanged, every inequality that moved a bound
// is written to the stream; check/verify_placements.cpp checks it and shares no code. The kinds of records are described there.
#include <cstdio>
#include <cstdlib>
#include <vector>
namespace zhurnal {
struct Out {
    std::vector<unsigned char> b;
    void flush() { if (!b.empty() && fwrite(b.data(), 1, b.size(), stdout) != b.size()) abort(); b.clear(); }
    void c(int x) { b.push_back((unsigned char)x); if (b.size() > (1u << 20)) flush(); }
    void u16(int x) { c(x & 255); c(x >> 8 & 255); }
    void i32(int x) { for (int i = 0; i < 4; i++) c(unsigned(x) >> (8 * i) & 255); }
    void u64(unsigned long long x) { for (int i = 0; i < 8; i++) c(int(x >> (8 * i) & 255)); }
};
inline Out out;
}
#include <algorithm>
#include <cstdint>
#include <cstdlib>

namespace tangent {
using namespace std;
using i64 = int64_t;
using wide = __int128_t;

struct Row {
    int src;
    int id[6], g[6], n;
    i64 b, norm;
};

// Necessary inequalities g.v >= b on the box l <= v <= u. Return true
// only on a strict contradiction. Otherwise optionally tighten lo and hi.
// The pivoting attempts to maximize a common additive margin, starting at
// the lower corner with a shift that makes the initial basis feasible.
// Neither feasibility of any pivot nor convergence of the method is needed.
template <int N, int S>
bool refine(const Row *rows, int nr, const int *l, const int *u, const int *r, int *lo_out,
            int *hi_out, const int *center) {
    static_assert(S == (1 << 20) && N >= 13 && N <= 14);
    constexpr int triples = N * (N - 1) * (N - 2) / 6;
    if (!nr) return false;
    // Fixed-point simplex. Only a source of nonnegative coefficients.
    // No pivot or rounding decision is trusted for a proof step.
    constexpr int cap = 2 * N, M = triples + cap + 2;
    constexpr int frac = 32;
    constexpr i64 one = i64(1) << frac, guard = i64(1) << 50;
    i64 mat[M][cap + 2];
    int basic[M], col[cap + 2], idx[cap];
    int d = 0;
    for (int i = 0; i < cap; i++)
        if (r[i]) idx[i] = d++;
    const int z = d++, m = nr + z;
    for (int i = 0; i < m; i++) basic[i] = i;
    for (int j = 0; j < d; j++) col[j] = -j - 1;
    i64 pr = 0;
    for (int i = 0; i < nr; i++) {
        auto &t = rows[i];
        fill_n(mat[i], d, 0);
        mat[i][z] = one;
        i64 b = -t.b;
        for (int j = 0; j < t.n; j++) {
            int k = t.id[j];
            mat[i][idx[k]] = -i64(t.g[j]) * (one / S);
            b += i64(t.g[j]) * l[k];
        }
        mat[i][d] = b / 256; // scaled by one/S^2
        pr = max(pr, -mat[i][d]);
    }
    for (int i = 0; i < nr; i++) mat[i][d] += pr;
    if (pr <= 0) return false;
    for (int i = 0; i < cap; i++)
        if (r[i]) {
            int k = nr + idx[i];
            fill_n(mat[k], d, 0);
            mat[k][idx[i]] = one;
            mat[k][d] = (u[i] - l[i]) * (one / S);
        }
    fill_n(mat[m], d + 1, 0);
    mat[m][z] = -one;
    for (int it = 0; it < 160; it++) {
        int b = -1;
        for (int j = 0; j < d; j++)
            if (mat[m][j] < -128 && (b < 0 || mat[m][j] < mat[m][b])) b = j;
        if (b < 0) break;
        int a = -1;
        for (int i = 0; i < m; i++)
            if (mat[i][b] > 128) {
                if (a < 0 || wide(mat[i][d]) * mat[a][b] < wide(mat[a][d]) * mat[i][b]) a = i;
            }
        if (a < 0) return false;
        swap(basic[a], col[b]);
        i64 s = mat[a][b];
        mat[a][b] = one;
        for (int j = 0; j <= d; j++) {
            wide x = wide(mat[a][j]) * one / s;
            if (x > guard || x < -guard) return false;
            mat[a][j] = i64(x);
        }
        for (int i = 0; i <= m; i++)
            if (i != a && mat[i][b] != 0) {
                i64 k = mat[i][b];
                mat[i][b] = 0;
                for (int j = 0; j <= d; j++) {
                    wide x = mat[i][j] - ((wide(k) * mat[a][j] + one / 2) >> frac);
                    if (x > guard || x < -guard) return false;
                    mat[i][j] = i64(x);
                }
            }
        if (mat[m][d] >= pr + one / 64) return false;
    }
    // Every returned bound uses the original exact rows. For an objective
    // h, bound h.v by adding nonnegative multiples of g.v-b (>=0)
    // and maximizing the residual expression over the original box.
    auto bound = [&](i64 *coeff, int var, int sign) {
        wide G[cap]{}, C = 0;
        if (sign) G[var] = sign * one * S;
        for (int j = 0; j < d; j++)
            if (0 <= col[j] && col[j] < nr && coeff[j] > 0) {
                auto &row = rows[col[j]];
                wide k = coeff[j];
                C -= k * row.b;
                for (int a = 0; a < row.n; a++) G[row.id[a]] += k * row.g[a];
            }
        for (int i = 0; i < cap; i++) C += G[i] * (G[i] > 0 ? u[i] : l[i]);
        return C;
    };
    auto journal = [&](i64 *coeff) {
        int n = 0;
        for (int j = 0; j < d; j++) n += 0 <= col[j] && col[j] < nr && coeff[j] > 0;
        zhurnal::out.u16(n);
        for (int j = 0; j < d; j++)
            if (0 <= col[j] && col[j] < nr && coeff[j] > 0) zhurnal::out.u16(rows[col[j]].src), zhurnal::out.u64(coeff[j]);
    };
    if (bound(mat[m], 0, 0) < 0) {
        zhurnal::out.c('K');
        journal(mat[m]);
        return true;
    }
    // Try adding a multiple of the objective row to each signed
    // variable row, targeting nonnegative reduced coefficients.
    int loc[cap + 1]{};
    for (int j = 0; j < d; j++)
        if (col[j] < 0) loc[-col[j] - 1] = -j - 1;
    for (int i = 0; i < m; i++)
        if (basic[i] < 0) loc[-basic[i] - 1] = i + 1;
    for (int var = 0; var < cap; var++)
        if (r[var]) {
            int pos = loc[idx[var]];
            if (!pos) abort();
            for (int sign : {1, -1}) {
                if (pos < 0 && sign < 0) continue;
                wide ratio = 0;
                i64 coeff[cap + 1];
                for (int j = 0; j < d; j++) {
                    coeff[j] = sign * (pos < 0 ? -one * (-pos - 1 == j) : mat[pos - 1][j]);
                    if (coeff[j] < -128 && mat[m][j] > 128)
                        ratio = max(ratio, wide(-coeff[j]) * one / mat[m][j]);
                }
                if (ratio > 10000 * one) continue;
                for (int j = 0; j < d; j++) {
                    wide k = coeff[j] + ((ratio * mat[m][j]) >> frac);
                    coeff[j] = i64(clamp<wide>(k, 0, guard));
                }
                auto C = bound(coeff, var, sign);
                i64 up = sign > 0 ? u[var] : -l[var], lo = sign > 0 ? l[var] : -u[var];
                if (C < wide(lo) * one * S) {
                    zhurnal::out.c('K');
                    journal(coeff);
                    return true;
                }
                if (C < wide(up) * one * S) {
                    int w = int(C > 0 ? (C + one * S - 1) / (one * S) : C / (one * S));
                    if (sign > 0)
                        hi_out[var] = w;
                    else
                        lo_out[var] = -w;
                    zhurnal::out.c('V');
                    zhurnal::out.c(var);
                    zhurnal::out.c(sign > 0);
                    zhurnal::out.i32(center[var] + (sign > 0 ? w : -w));
                    journal(coeff);
                    if (lo_out[var] > hi_out[var]) {
                        zhurnal::out.c('v');
                        zhurnal::out.c('E');
                        return true;
                    }
                }
            }
        }
    return false;
}
} // namespace tangent
