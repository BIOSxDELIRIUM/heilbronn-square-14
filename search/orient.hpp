#pragma once
#include "separate.hpp"
#include <iostream>
#include <numeric>
#include <string>
#include <tuple>
#include <vector>

// Hull vertices are 0,...,h-1 counterclockwise, other points are interior.
// IDs 1,...,dim are the increasing triples. For any permutation of a
// triple, ref is the ID times the sign of that permutation.
namespace geom {
using namespace std;
using sep::MAX_D, sep::MAX_N, sep::id;
using Triple = array<int, 3>;
struct Signs {
    signed char s[MAX_D]{};
    int get(int r) const { return r < 0 ? -s[-r] : s[r]; }
    void set(int r, int v) { s[abs(r)] = r < 0 ? -v : v; }
};
using Profile = array<int, MAX_N>;
struct Problem {
    int n, h, dim = 0;
    int ref[MAX_N][MAX_N][MAX_N]{};
    Triple tri[MAX_D];
    vector<array<int, 4>> affine;
    vector<array<int, 6>> minor;
    Problem(int n, int h) : n(n), h(h) {
        assert(3 <= h && h <= n && n <= MAX_N);
        for (int i = 0; i < n; i++)
            for (int j = i + 1; j < n; j++)
                for (int k = j + 1; k < n; k++) {
                    tri[++dim] = {i, j, k};
                    ref[i][j][k] = ref[j][k][i] = ref[k][i][j] = dim;
                    ref[j][i][k] = ref[k][j][i] = ref[i][k][j] = -dim;
                }
        for (int a = 0; a < n; a++)
            for (int b = a + 1; b < n; b++)
                for (int c = b + 1; c < n; c++)
                    for (int d = c + 1; d < n; d++) {
                        affine.push_back(
                            {ref[b][c][d], -ref[a][c][d], ref[a][b][d], -ref[a][b][c]});
                    }
        for (int o = 0; o < n; o++)
            for (int a = 0; a < n; a++)
                if (o != a)
                    for (int b = a + 1; b < n; b++)
                        if (o != b)
                            for (int c = b + 1; c < n; c++)
                                if (o != c)
                                    for (int d = c + 1; d < n; d++)
                                        if (o != d) {
                                            auto &t = ref[o];
                                            minor.push_back({t[a][b], t[c][d], -t[a][c], t[b][d],
                                                             t[a][d], t[b][c]});
                                        }
    }

    // Propagate signs and collect all fully determined one-versus-many
    // identities. Return false only on a strict sign contradiction.
    bool propagate(Signs &s, sep::System &sys) const {
        bool more = true;
        while (more) {
            more = false;
            sys.prod.clear();
            sys.sums.clear();
            for (auto &r : affine) {
                int sum = s.get(r[0]) + s.get(r[1]) + s.get(r[2]) + s.get(r[3]);
                if (abs(sum) == 4) return false;
                if (abs(sum) == 3) {
                    for (int i : r)
                        if (!s.get(i)) s.set(i, -sum / 3);
                    more = true;
                }
                if (abs(sum) == 2) {
                    sep::Sum row{};
                    for (int i : r) {
                        if (s.get(i) * sum < 0)
                            row.a = abs(i);
                        else
                            row.rhs[row.len++] = abs(i);
                    }
                    if (row.a) sys.sums.push_back(row);
                }
            }
            for (auto &r : minor) {
                int a = s.get(r[0]) * s.get(r[1]), b = s.get(r[2]) * s.get(r[3]),
                    c = s.get(r[4]) * s.get(r[5]);
                if (a && b && c) {
                    if (a == b && a == c) return false;
                    int i = b == c ? 0 : a == c ? 2 : 4, j = (i + 2) % 6, k = (i + 4) % 6;
                    sys.prod.push_back({id(abs(r[i])), id(abs(r[i + 1])), id(abs(r[j])),
                                        id(abs(r[j + 1])), id(abs(r[k])), id(abs(r[k + 1])),
                                        std::uint32_t((&r - minor.data()) * 4 + i / 2)});
                } else if (abs(a + b + c) == 2) {
                    int i = !a ? 0 : !b ? 2 : 4;
                    int u = r[i], v = r[i + 1];
                    if (!s.get(u)) swap(u, v);
                    if (s.get(u)) {
                        s.set(v, -(a + b + c) / 2 * s.get(u));
                        more = true;
                    }
                }
            }
        }
        return true;
    }
    // Independently verify a proposed additive identity by cancelling
    // directed edges as formal symbols, including across wraparound chords.
    void check_sum(const Signs &s, const sep::Sum &r) const {
        int edges[MAX_N][MAX_N]{};
        auto edge = [&](int a, int b, int w) {
            edges[a][b] += w;
            edges[b][a] -= w;
        };
        auto triangle = [&](int t, int w) {
            if (t < 1 || t > dim || !s.s[t]) abort();
            auto [a, b, c] = tri[t];
            w *= s.s[t];
            edge(a, b, w);
            edge(b, c, w);
            edge(c, a, w);
        };
        if (r.a)
            triangle(r.a, -1);
        else
            for (int i = 0; i < h; i++) edge(i, (i + 1) % h, -1);
        for (int i = 0; i < r.len; i++) triangle(r.rhs[i], 1);
        for (int a = 0; a < n; a++)
            for (int b = a + 1; b < n; b++)
                if (edges[a][b]) abort();
    }
    void fans(sep::System &sys) const {
        for (int r = 0; r < n; r++) {
            sep::Sum f{};
            for (int i = 0; i < h; i++) {
                int t = ref[i][(i + 1) % h][r];
                if (t) f.rhs[f.len++] = abs(t);
            }
            sys.sums.push_back(f);
        }
    }
    // Cut along a chord a->b. On its right use a fan with apex a or b.
    // On its left use a fan from one of the interior points on that side.
    void chord_fans(const Signs &s, sep::System &sys) const {
        for (int a = 0; a < h; a++)
            for (int len = 2; len <= h - 2; len++)
                for (int r = h; r < n; r++) {
                    int b = (a + len) % h, chord = ref[a][b][r];
                    if (s.get(chord) != 1) continue;
                    for (int corner : {a, b}) {
                        sep::Sum f{};
                        f.rhs[f.len++] = abs(chord);
                        for (int j = 0; j < h; j++) {
                            int i = (a + j) % h;
                            int t = ref[i][(i + 1) % h][j < len ? corner : r];
                            if (t) f.rhs[f.len++] = abs(t);
                        }
                        check_sum(s, f);
                        sys.sums.push_back(f);
                    }
                }
    }
    int inside(const Signs &s, int k) const {
        auto [a, b, c] = tri[k];
        int z = s.s[k], m = 0;
        if (!z) return 0;
        for (int i = h; i < n; i++)
            m += s.get(ref[a][b][i]) == z && s.get(ref[b][c][i]) == z && s.get(ref[c][a][i]) == z;
        return m;
    }

    // Every interior point has one sector at each hull vertex i.
    // The rays to i+1,...,i+p precede the ray from i to this point.
    void profiles(vector<Profile> &out, int margin, int i = 0, Profile p = {}) const {
        if (i == h) {
            out.push_back(p);
            return;
        }
        for (int j = margin; j < h - margin; j++) {
            bool ok = true;
            for (int a = 0; a < i; a++)
                if ((p[a] >= i - a) == (j >= h + a - i)) {
                    ok = false;
                    break;
                }
            if (ok) {
                p[i] = j;
                profiles(out, margin, i + 1, p);
            }
        }
    }
    void seed(Signs &s, const vector<Profile> &p) const {
        for (int t = 1; t <= dim; t++) {
            auto [i, j, k] = tri[t];
            if (k < h)
                s.s[t] = 1;
            else if (j < h)
                s.s[t] = p[k - h][i] >= j - i ? 1 : -1;
            else if (i < h) {
                const auto &a = p[j - h], &b = p[k - h];
                if (a[i] != b[i]) s.s[t] = a[i] < b[i] ? 1 : -1;
                // Within an identical-profile block label by ray order at 0.
                else if (i == 0 && a == b)
                    s.s[t] = 1;
            }
        }
    }

    // Use only least multisets under the dihedral group.
    template <class Visit> void each(int margin, Visit visit) const {
        if (n == h) {
            visit(vector<Profile>{});
            return;
        }
        vector<Profile> ps;
        profiles(ps, margin);
        vector<vector<int>> maps(2 * h, vector<int>(ps.size()));
        for (int g = 0; g < 2 * h; g++)
            for (int j = 0; j < int(ps.size()); j++) {
                Profile r{};
                for (int i = 0; i < h; i++)
                    r[i] = g < h ? ps[j][(g + i) % h] : h - 1 - ps[j][(g - i) % h];
                auto it = lower_bound(ps.begin(), ps.end(), r);
                if (it == ps.end() || *it != r) abort();
                maps[g][j] = int(it - ps.begin());
            }
        vector<int> v(n - h), w(n - h);
        auto rec = [&](auto &self, int i, int minid) -> void {
            if (i < n - h) {
                for (int j = minid; j < int(ps.size()); j++) {
                    v[i] = j;
                    self(self, i + 1, j);
                }
                return;
            }
            for (int g = 1; g < 2 * h; g++) {
                for (int j = 0; j < n - h; j++) w[j] = maps[g][v[j]];
                sort(w.begin(), w.end());
                if (w < v) return;
            }
            vector<Profile> p;
            for (int j : v) p.push_back(ps[j]);
            visit(p);
        };
        rec(rec, 0, 0);
    }
    int split(const Signs &s) const {
        // Among pairs of interior points prefer a nearly determined one.
        int best = 0, score = 0;
        for (int j = h; j < n; j++)
            for (int k = j + 1; k < n; k++) {
                int t = 0, z = 0;
                for (int i = 0; i < h; i++)
                    if (!s.s[ref[i][j][k]]) {
                        if (!t) t = ref[i][j][k];
                        z++;
                    }
                if (t && h + 1 - z > score) best = t, score = h + 1 - z;
            }
        if (best) return best;
        for (int t = 1; t <= dim; t++)
            if (!s.s[t]) return t;
        return 0;
    }
};
} // namespace geom
