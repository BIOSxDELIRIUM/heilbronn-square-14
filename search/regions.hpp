#pragma once
#include "tangent.hpp"
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <vector>

// Real coordinates scaled by S. Only the OUTER bounds are rounded to the grid.
// Each point is constrained by intervals on x, y and a constant minus x+y.
// The intersection is a polygon with at most six vertices, possibly degenerate.
namespace regions {
using namespace std;
using i64 = int64_t;
using wide = __int128_t;
constexpr int S = 1 << 20;
using Point = array<int, 3>;
inline i64 det(const Point &a, const Point &b, const Point &c) {
    return i64(b[0] - a[0]) * (c[1] - a[1]) - i64(b[1] - a[1]) * (c[0] - a[0]);
}

template <int Total> struct Region {
    static_assert(Total == S || Total == 2 * S);
    Point lo{}, hi{S, S, Total};
    int count = 0, changed = 0;
    Point vertex[6]{};

    // Enumerate all points with at least two active coordinate bounds.
    bool refresh(int step = 0) {
        changed = step;
        count = 0;
        if (lo[0] + lo[1] + lo[2] > Total || hi[0] + hi[1] + hi[2] < Total) return false;
        for (int j = 0; j < 3; j++) {
            int a = (j + 1) % 3, b = (j + 2) % 3;
            lo[j] = max(lo[j], Total - hi[a] - hi[b]);
            hi[j] = min(hi[j], Total - lo[a] - lo[b]);
            if (hi[j] < lo[j]) return false;
        }
        for (int j = 0; j < 3; j++) {
            int a = (j + 1) % 3, b = (j + 2) % 3;
            for (int k = 0; k < 4; k++) {
                Point t;
                t[a] = (k & 1) ? lo[a] : hi[a];
                t[b] = (k & 2) ? lo[b] : hi[b];
                t[j] = Total - t[a] - t[b];
                if (t[j] < lo[j] || t[j] > hi[j]) continue;
                int i = 0;
                while (i < count && vertex[i] != t) i++;
                if (i == count) {
                    if (count >= 6) abort();
                    vertex[count++] = t;
                }
            }
        }
        return count > 0;
    }

    // G_i is an upper bound on the determinant when this point is vertex i.
    // In a convex combination with weights t_i we need sum(t_i G_i) >= w.
    // The clipped simplex in t has just the good vertices and the intersections
    // of the cutting plane with good-to-bad edges as possible extreme points.
    bool restrict_to(const i64 *G, i64 w, int step, int src, int who) {
        int bad[6], good[6], nbad = 0, ngood = 0;
        for (int i = 0; i < count; i++) {
            if (G[i] < w)
                bad[nbad++] = i;
            else
                good[ngood++] = i;
        }
        if (!ngood) {
            zhurnal::out.c('X');
            zhurnal::out.u16(src);
            return false;
        }
        if (!nbad) return true;
        bool update = false;
        for (int k = 0; k < 3; k++) {
            int low = Total, high = 0;
            for (int p = 0; p < ngood; p++) {
                int x = vertex[good[p]][k];
                low = min(low, x);
                high = max(high, x);
            }
            if (low == lo[k] && high == hi[k]) continue;
            for (int q = 0; q < nbad; q++) {
                int b = bad[q], t = vertex[b][k];
                if (t >= low && t <= high) continue;
                for (int p = 0; p < ngood; p++) {
                    int g = good[p], s = vertex[g][k];
                    // Rounding toward the bad endpoint gives an outer bound.
                    int offset = int(abs(s - t) * (w - G[b]) / (G[g] - G[b]));
                    if (t < s)
                        low = min(low, t + offset);
                    else
                        high = max(high, t - offset);
                }
            }
            if (low > lo[k] || high < hi[k]) {
                zhurnal::out.c('T');
                zhurnal::out.u16(src);
                zhurnal::out.c(who);
                zhurnal::out.c(k | (low > lo[k]) << 2 | (high < hi[k]) << 3);
                if (low > lo[k]) zhurnal::out.i32(low);
                if (high < hi[k]) zhurnal::out.i32(high);
                lo[k] = low;
                hi[k] = high;
                update = true;
            }
        }
        if (!update) return true;
        zhurnal::out.c('r');
        zhurnal::out.c(who);
        if (refresh(step)) return true;
        zhurnal::out.c('E');
        return false;
    }
};

struct Triangle {
    int a, b, c;
    i64 threshold;
};
struct Difference {
    int a, b, axis, gap; // point[a][axis] - point[b][axis] >= gap
};
struct Statistics {
    i64 placements = 0, nodes = 0, clipped = 0, linear = 0, local = 0;
    int depth = 0;
    void check() const {
        if (nodes + placements != 2 * (clipped + linear + local)) abort();
    }
};

template <int N, int Total> struct Search {
    static_assert(N >= 3 && N <= 14);
    static constexpr int triples = N * (N - 1) * (N - 2) / 6;
    using Box = array<Region<Total>, N>;
    using Neighborhood = array<array<int, 4>, N>;
    int h;
    vector<Triangle> triangles;
    vector<Difference> differences;
    const Neighborhood *target = nullptr;
    // A canonical orientation can have several equivalent placements.
    vector<Neighborhood> variants;
    Statistics &stats;
    Search(int hull, Statistics &s) : h(hull), stats(s) {}

    // If a,b lie on a common side and the two determinants of the
    // triple u,v with a resp. b have opposite signs, subtract them.
    // The difference is the product of two nonnegative coordinate gaps.
    struct Product {
        int a, b, i, c, d, j;
        i64 threshold;
    };
    vector<Product> projections;
    bool support(Box &p, int step) const {
        int A, B, C, D, J;
        auto journal = [&](int who, bool low, int k, int value) {
            zhurnal::out.c('P'); zhurnal::out.c(J); zhurnal::out.c(C); zhurnal::out.c(D);
            zhurnal::out.c(who); zhurnal::out.c(k | int(low) << 2); zhurnal::out.i32(value);
            zhurnal::out.c('r'); zhurnal::out.c(who);
        };
        auto gap = [&](int a, int b, int i, int t) {
            int low = p[b].lo[i] + t;
            int high = p[a].hi[i] - t;
            if (low > p[a].lo[i]) {
                p[a].lo[i] = low;
                journal(a, true, i, low);
                if (!p[a].refresh(step)) { zhurnal::out.c('E'); return false; }
            }
            if (high < p[b].hi[i]) {
                p[b].hi[i] = high;
                journal(b, false, i, high);
                if (!p[b].refresh(step)) { zhurnal::out.c('E'); return false; }
            }
            return true;
        };
        for (auto [a, b, i, c, d, j, w] : projections) {
            A = a, B = b, C = c, D = d, J = j;
            int x = p[a].hi[i] - p[b].lo[i], y = p[c].hi[j] - p[d].lo[j];
            if (x <= 0 || y <= 0 || i64(x) * y < w) {
                zhurnal::out.c('Y'); zhurnal::out.c(J); zhurnal::out.c(C); zhurnal::out.c(D);
                return false;
            }
            if (!gap(a, b, i, int(w / y)) || !gap(c, d, j, int(w / x))) return false;
        }
        return true;
    }
    template <class Word> void add_projections(const Word &word, int a, int b, int i) {
        for (int u = 0; u < N; u++)
            for (int v = 0; v < N; v++) {
                if (word.sign[a][u][v] > 0 && word.sign[b][u][v] < 0)
                    projections.push_back(
                        {a, b, (i + 1) % 3, v, u, i, word.area[a][u][v] + word.area[b][u][v]});
            }
        for (int v = 0; v < N; v++)
            if (v != a && v != b)
                projections.push_back({a, b, (i + 1) % 3, v, a, i, word.area[a][b][v]});
    }

    bool clip(Box &p, int passes = 18) const {
        for (auto &x : p) x.changed = 0;
        for (int step = 1; step <= passes; step++) {
            if constexpr (N >= 13)
                if (!support(p, step)) return false;
            for (auto [a, b, k, t] : differences) {
                if (p[a].changed < step - 1 && p[b].changed < step - 1) continue;
                int low = p[b].lo[k] + t, high = p[a].hi[k] - t;
                if (t) abort();
                if (low > p[a].lo[k]) {
                    p[a].lo[k] = low;
                    zhurnal::out.c('D'); zhurnal::out.c(k); zhurnal::out.c(a); zhurnal::out.c(b); zhurnal::out.c(1); zhurnal::out.c('r'); zhurnal::out.c(a);
                    if (!p[a].refresh(step)) { zhurnal::out.c('E'); return false; }
                }
                if (high < p[b].hi[k]) {
                    p[b].hi[k] = high;
                    zhurnal::out.c('D'); zhurnal::out.c(k); zhurnal::out.c(a); zhurnal::out.c(b); zhurnal::out.c(0); zhurnal::out.c('r'); zhurnal::out.c(b);
                    if (!p[b].refresh(step)) { zhurnal::out.c('E'); return false; }
                }
            }
            for (auto [a, b, c, w] : triangles) {
                const auto &x = p[a], &y = p[b], &z = p[c];
                if (x.changed < step - 1 && y.changed < step - 1 && z.changed < step - 1) continue;
                i64 G[3][6];
                for (auto &row : G) fill_n(row, 6, -i64(S) * S);
                for (int i = 0; i < x.count; i++)
                    for (int j = 0; j < y.count; j++)
                        for (int k = 0; k < z.count; k++) {
                            auto r = det(x.vertex[i], y.vertex[j], z.vertex[k]);
                            G[0][i] = max(G[0][i], r);
                            G[1][j] = max(G[1][j], r);
                            G[2][k] = max(G[2][k], r);
                        }
                // The old vertex maxima remain valid for the smaller sets.
                int src = a | b << 4 | c << 8;
                if (!p[a].restrict_to(G[0], w, step, src, a) || !p[b].restrict_to(G[1], w, step, src, b) ||
                    !p[c].restrict_to(G[2], w, step, src, c))
                    return false;
            }
            bool more = false;
            for (auto &x : p) more |= x.changed == step;
            if (!more) break;
        }
        return true;
    }

    // Taylor expansion at integer centers. For displacements v, enclose the
    // quadratic remainder by six radius products, leaving rows g.v >= b.
    // The result is true only on an exact integer certificate of infeasibility.
    bool linear_exclusion(Box &p, int passes = (N >= 13 ? 8 : 85)) const {
        Point center[N];
        int l[2 * N], u[2 * N], r[2 * N];
        bool fixed[N];
        for (int i = 0; i < N; i++) {
            auto &q = p[i];
            int x = (q.lo[0] + q.hi[0]) / 2, y = (q.lo[1] + q.hi[1]) / 2;
            fixed[i] = q.lo[2] == q.hi[2];
            if (fixed[i]) y = Total - q.lo[2] - x;
            center[i] = {x, y, Total - x - y};
            for (int j : {0, 1}) {
                int k = 2 * i + j;
                l[k] = q.lo[j] - center[i][j];
                u[k] = q.hi[j] - center[i][j];
                r[k] = max(abs(l[k]), abs(u[k]));
            }
        }
        using tangent::Row;
        Row rows[triples];
        int nr = 0;
        for (auto [a, b, c, w] : triangles) {
            Row z{};
            z.src = a | b << 4 | c << 8;
            z.b = w - det(center[a], center[b], center[c]);
            i64 mx = 0, mn = 0;
            auto add = [&](int i, int g) {
                if (!g || r[i] == 0) return;
                z.id[z.n] = i;
                z.g[z.n++] = g;
                z.norm += i64(g) * g;
                mx += i64(g) * (g > 0 ? u[i] : l[i]);
                mn += i64(g) * (g > 0 ? l[i] : u[i]);
            };
            auto vertex = [&](int i, int j, int k) {
                if constexpr (N < 13)
                    z.b -= i64(r[2 * i]) * r[2 * j + 1] + i64(r[2 * i + 1]) * r[2 * j];
                int gx = center[j][1] - center[k][1], gy = center[k][0] - center[j][0];
                if (fixed[i])
                    add(2 * i, gx - gy); // v_y = -v_x
                else {
                    add(2 * i, gx);
                    add(2 * i + 1, gy);
                }
            };
            if constexpr (N >= 13) {
                // For fixed x displacements, maximize over y by absolute
                // values. The maximum in x is at a corner. Simultaneous
                // sign reversal permits fixing the first sign.
                i64 err = 0;
                for (int u : {1, -1})
                    for (int v : {1, -1}) {
                        int A = r[2 * a], B = u * r[2 * b], C = v * r[2 * c];
                        err = max(err, i64(abs(B - C)) * r[2 * a + 1] +
                                           i64(abs(C - A)) * r[2 * b + 1] +
                                           i64(abs(A - B)) * r[2 * c + 1]);
                    }
                z.b -= err;
            }
            vertex(a, b, c);
            vertex(b, c, a);
            vertex(c, a, b);
            if (z.b > mx) {
                zhurnal::out.c('K'); zhurnal::out.u16(1); zhurnal::out.u16(z.src); zhurnal::out.u64(1);
                return true;
            }
            if (z.b > mn) {
                if (nr >= triples || z.norm <= 0) abort();
                rows[nr++] = z;
            }
        }
        // Every increment of (x,sum) satisfies (increment of x).v >=
        // increment of sum, by the row or by a coordinate bound.
        constexpr i64 scale = i64(1) << 30;
        i64 x[2 * N]{};
        i64 total[triples]{}, part[triples];
        wide sum = 0;
        for (int t = 0; t < passes; t++) {
            i64 old[2 * N];
            copy_n(x, 2 * N, old);
            wide prev = sum;
            fill_n(part, triples, 0);
            for (int a = 0; a < nr; a++) {
                auto &z = rows[a];
                wide gap = wide(scale) * z.b;
                for (int j = 0; j < z.n; j++) gap -= wide(z.g[j]) * x[z.id[j]];
                if (gap <= 0) continue;
                i64 k = i64(min<wide>(1 << 29, (gap + z.norm / 2) / z.norm));
                total[a] += k, part[a] += k;
                sum += wide(k) * z.b;
                for (int j = 0; j < z.n; j++) x[z.id[j]] += k * z.g[j];
            }
            wide s0 = 0, s1 = 0;
            bool stable = true;
            for (int i = 0; i < 2 * N; i++) {
                i64 b = clamp(x[i], scale * l[i], scale * u[i]);
                sum += wide(b - x[i]) * (b > x[i] ? l[i] : u[i]);
                x[i] = b;
                if (x[i] != old[i]) stable = false;
                s0 += wide(x[i]) * (x[i] > 0 ? u[i] : l[i]);
                s1 += wide(x[i] - old[i]) * (x[i] > old[i] ? u[i] : l[i]);
            }
            if (sum > s0 || sum - prev > s1) {
                i64 *k = sum > s0 ? total : part;
                int n = 0;
                for (int a = 0; a < nr; a++) n += k[a] > 0;
                zhurnal::out.c('K'); zhurnal::out.u16(n);
                for (int a = 0; a < nr; a++) if (k[a] > 0) zhurnal::out.u16(rows[a].src), zhurnal::out.u64(k[a]);
                return true;
            }
            if (stable) break;
        }

        if constexpr (N >= 13) {
            int low[2 * N], high[2 * N];
            copy_n(l, 2 * N, low);
            copy_n(u, 2 * N, high);
            int mid[2 * N];
            for (int i = 0; i < N; i++) mid[2 * i] = center[i][0], mid[2 * i + 1] = center[i][1];
            if (tangent::refine<N, S>(rows, nr, l, u, r, low, high, mid)) return true;
            zhurnal::out.c('v'); // all V of this round are applied at once
            for (int i = 0; i < N; i++) {
                for (int j : {0, 1}) {
                    p[i].lo[j] = center[i][j] + low[2 * i + j];
                    p[i].hi[j] = center[i][j] + high[2 * i + j];
                }
                if (!p[i].refresh()) { zhurnal::out.c('E'); return true; }
            }
        }
        return false;
    }

    bool inside(const Box &p) const {
        auto check = [&](const Neighborhood &box) {
            for (int i = 0; i < N; i++)
                for (int j = 0; j < 2; j++)
                    if (p[i].lo[j] < box[i][2 * j] || p[i].hi[j] > box[i][2 * j + 1]) return false;
            return true;
        };
        if (target) abort();
        for (size_t i = 0; i < variants.size(); i++)
            if (check(variants[i])) { zhurnal::out.c('N'); zhurnal::out.c(int(i)); return true; }
        return false;
    }

    bool visit(Box &p, int depth = 0) {
        stats.nodes++;
        stats.depth = max(depth, stats.depth);
        if (!clip(p)) {
            stats.clipped++;
            return true;
        }
        if (inside(p)) {
            stats.local++;
            return true;
        }
        if (linear_exclusion(p)) {
            stats.linear++;
            return true;
        }
        if constexpr (N >= 13)
            if (inside(p)) {
                stats.local++;
                return true;
            }
        int a = -1, c = -1, score = 0;
        for (int i = 0; i < N; i++)
            for (int j = 0; j < 3; j++) {
                int width = p[i].hi[j] - p[i].lo[j], z = width * (i < h ? 13 : 10);
                if (width >= 2 && z > score) score = z, a = i, c = j;
            }
        if (a < 0) return false; // never discard an inconclusive box
        int m = (p[a].hi[c] + p[a].lo[c]) / 2;
        zhurnal::out.c('S'); zhurnal::out.c(a); zhurnal::out.c(c); zhurnal::out.i32(m);
        Box q = p;
        q[a].hi[c] = m;
        if (!q[a].refresh()) abort();
        if (!visit(q, depth + 1)) return false;
        p[a].lo[c] = m;
        if (!p[a].refresh()) abort();
        return visit(p, depth + 1);
    }

    bool run(Box &p) {
        stats.placements++;
        for (auto &x : p)
            if (!x.refresh()) {
                stats.nodes++;
                stats.clipped++;
                zhurnal::out.c('E');
                return true;
            }
        // Process cheap rows involving the most boundary contacts first.
        auto score = [&](Triangle t) { return p[t.a].count * p[t.b].count * p[t.c].count; };
        stable_sort(triangles.begin(), triangles.end(),
                    [&](Triangle a, Triangle b) { return score(a) < score(b); });
        return visit(p);
    }
};
} // namespace regions
