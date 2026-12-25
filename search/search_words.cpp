// Apply quantitative tests to complete words from the overlapping deletions.
#include "covariance.hpp"
#include <charconv>
#include <cstdio>
using namespace geom;

struct Bounds {
    int n;
    int hull;     // thousandths
    int triangle; // thousandths
    int first, second;
    bool disk;
    int cov = 0;                 // covariance passes for the disk-15 deletion chain (0: original schedule)
    int covcap = 0;              // millionths; set by the general mode "caps:N:HULL:TRI:COV"
};

Bounds bounds(string mode, int h) {
    if (mode.rfind("caps:", 0) == 0) {
        int n = 0, hull = 0, tri = 0, cov = 0;
        if (sscanf(mode.c_str() + 5, "%d:%d:%d:%d", &n, &hull, &tri, &cov) != 4 || n < 11 || n > 16 || hull < 1000 || tri < 1000 || cov < 1) throw invalid_argument("caps");
        return {n, hull, min(hull, tri), 100, 150, true, 3000, cov};
    }
    if (mode == "convex16" && 3 <= h && h <= 12) return {16, 44898, 44898, 220, 20000, false};
    if (3 <= h && h <= 11) {
        for (int n = 12; n <= 15; n++)
            if (mode == "reach" + to_string(n)) {
                int cap = h <= n - 4 ? 28900 + n * 1000 : 25100 + 2000 * n - 1000 * h;
                return {n, cap, cap, 90, 110, false};
            }
        if (mode == "triangle14") return {14, 42060, 42060, 100, 150, false};
        if (mode == "square14" && h >= 4) return {14, 41146, 20573, 100, 150, false, 600};
        if (mode == "deep12") return {12, 37800, 37800, 90, 110, false};
        if (mode == "deep13") return {13, 38800, 38800, 90, 110, false};
        if (mode == "deep14") return {14, 39800, 39800, 90, 110, false};
        if (mode == "convex14") return {14, 35926, 35926, 220, 20000, false};
        if (mode == "convex15") return {15, 40710, 40710, 220, 20000, false};
        if (mode == "wide12") return {12, 36700, 36700, 90, 110, false};
        if (mode == "triangle13") return {13, 37660, 37660, 90, 110, false};
        if (mode == "square13" && h >= 4) return {13, 37010, 18510, 90, 110, false};
        if (mode == "tight13") return {13, 34926, 34926, 150, 300, false};
    }
    if (3 <= h && h <= 10) {
        if (mode == "triangle12") return {12, 32300, 32300, 90, 110, false};
        if (mode == "square12" && h >= 4) return {12, 30700, 15350, 90, 110, false};
        if (mode == "convex13") return {13, 32324, 32324, 250, 40000, false};
    }
    // Deletion chains for fourteen points in a triangle (parent cap 42.06) and in a square (41.146, triangles 20.573).
    // One unit per deletion and one more per newly exposed hull vertex; twelve or more hull vertices need more than 44.7.
    if (mode == "t14c12" && 3 <= h && h <= 11) return {12, h <= 9 ? 40060 : h == 10 ? 39060 : 38060, h <= 9 ? 40060 : h == 10 ? 39060 : 38060, 90, 110, false};
    if (mode == "t14c13" && 3 <= h && h <= 11) return {13, h <= 10 ? 41060 : 40060, h <= 10 ? 41060 : 40060, 90, 110, false};
    if (mode == "s14c12" && 4 <= h && h <= 11) return {12, h <= 9 ? 39146 : h == 10 ? 38146 : 37146, 20573, 90, 110, false, 200};
    if (mode == "s14c13" && 4 <= h && h <= 11) return {13, h <= 10 ? 40146 : 39146, 20573, 90, 110, false, 200};
    // Deletion chain for fifteen points in a disk. Every subset lies in the same disk, so the triangle cap
    // 3*sqrt(3)/(2*delta) < 18.548 and the covariance cap 1/(4*delta^2) < 12.740712 hold at every level.
    // Hull caps: least of the inscribed regular h-gon and (parent cap) - 1 - (newly exposed vertices), rounded up.
    if (mode == "d15c12" && 4 <= h && h <= 11) {
        constexpr int limits[] = {28556, 33948, 37095, 38961, 39455, 38455, 37455, 36455};
        return {12, limits[h - 4], 18548, 90, 110, true, 300};
    }
    if (mode == "d15c13" && 4 <= h && h <= 11) {
        constexpr int limits[] = {28556, 33948, 37095, 39070, 39961, 40455, 39455, 38455};
        return {13, limits[h - 4], 18548, 90, 110, true, 300};
    }
    if (mode == "d15c14" && 4 <= h && h <= 11) {
        constexpr int limits[] = {28556, 33948, 37095, 39070, 40299, 40961, 41455, 40455};
        return {14, limits[h - 4], 18548, 100, 150, true, 600};
    }
    if (mode == "disk13" && 8 <= h && h <= 11) {
        constexpr int limits[] = {33008, 33757, 34298, 34702};
        return {13, limits[h - 8], 15160, 150, 250, true};
    }
    if (mode == "disk14" && 8 <= h && h <= 11) {
        constexpr int limits[] = {36869, 37705, 38310, 38761};
        return {14, limits[h - 8], 16934, 150, 300, true};
    }
    if (mode == "disk15" && 4 <= h && h <= 11) {
        constexpr int limits[] = {28556, 33948, 37095, 39070, 40384, 41299, 41961, 42455};
        return {15, limits[h - 4], 18548, 150, 300, true};
    }
    // Deletion chain for sixteen points in a disk (delta = 0.132269528621905...): triangles 19.643, covariance 14.289611.
    if (mode.rfind("d16c", 0) == 0 || mode == "disk16") {
        constexpr int limits[5][9] = {{30242, 35952, 39285, 40962, 41362, 40362, 39362, 38362, 0},
                                      {30242, 35952, 39285, 41377, 41962, 42362, 41362, 40362, 0},
                                      {30242, 35952, 39285, 41377, 42439, 42962, 43362, 42362, 0},
                                      {30242, 35952, 39285, 41377, 42738, 43439, 43962, 44362, 0},
                                      {30242, 35952, 39285, 41377, 42768, 43738, 44439, 44962, 45362}};
        int k = mode == "disk16" ? 16 : mode == "d16c12" ? 12 : mode == "d16c13" ? 13 : mode == "d16c14" ? 14 : mode == "d16c15" ? 15 : 0;
        if (k && 4 <= h && h <= 12 && limits[k - 12][h - 4]) return {k, limits[k - 12][h - 4], 19643, k < 14 ? 90 : k < 16 ? 100 : 150, k < 14 ? 110 : k < 16 ? 150 : 300, true, k < 14 ? 300 : k < 16 ? 600 : 10000};
    }
    throw invalid_argument("mode or hull size");
}

struct Filter : Problem {
    Bounds b;
    sep::System sys;
    sep::i64 low[14], high;

    Filter(Bounds b, int h) : Problem(b.n, h), b(b), high(-sep::lg(1000, b.triangle)) {
        // For k=8 and 9 use the eleven- and twelve-point results. For k >= 10
        // use the same twelve-point bound for a subset of the points.
        constexpr int sub[] = {10, 30, 74, 80, 140, 174, 205, 225, 235, 255, 255, 255, 255, 255};
        for (int i = 0; i <= 13; i++) low[i] = sep::lg(sub[i], 10);
    }

    // 0=survives, 1=sign conflict, 2=occupancy or basic separation,
    // 3=separation with chord fans, 4=separation using covariance.
    int test(const string &word) {
        if (int(word.size()) != dim) abort();
        Signs s;
        for (int t = 1; t <= dim; t++) {
            if (word[t - 1] != '+' && word[t - 1] != '-') abort();
            s.s[t] = word[t - 1] == '+' ? 1 : -1;
        }
        for (int i = 0; i < h; i++)
            for (int j = 0; j < n; j++)
                if (j != i && j != (i + 1) % h && s.get(ref[i][(i + 1) % h][j]) != 1) abort();
        sys.clear(dim, b.hull, 1000);
        if (!propagate(s, sys)) { svid::out.u8('C'); return 1; }
        fans(sys);
        for (auto &r : sys.sums) check_sum(s, r);
        for (int t = 1; t <= dim; t++) {
            int k = inside(s, t);
            if (k < 0 || k > 13) abort();
            sys.lo[t] = low[k];
            sys.hi[t] = high;
            if (sys.lo[t] > high) { svid::out.u8('O'); return 2; }
        }
        sep::Search obj(sys);
        if (obj.solve(b.first)) { obj.emit('X'); return 2; }
        chord_fans(s, sys);
        if (obj.solve(b.second)) { obj.emit('X'); return 3; }
        if (b.cov) {
            sep::Search next(sys);
            // unit disk: det of any weighted covariance <= 1/4; unit square: <= 1/16
            if (Covariance(*this, b.covcap ? b.covcap : !b.disk ? 26452506 : b.triangle == 19643 ? 14289611 : 12740712, 1000000).solve(next, b.cov)) { next.emit('X'); return 4; }
        } else if (b.disk) {
            for (int passes : {1200, 10000}) {
                sep::Search next(sys);
                int cap = b.n == 13 ? 8511813 : b.n == 14 ? 10619631 : 12740712;
                if (Covariance(*this, cap, 1000000).solve(next, passes)) {
                    next.emit('X');
                    return 4;
                }
            }
        }
        svid::out.u8('W');
        return 0;
    }
};
int main(int argc, char **argv) {
    svid::out.on = true;
    if (argc != 3) return 2;
    int h = 0;
    auto end = argv[2] + char_traits<char>::length(argv[2]);
    auto res = from_chars(argv[2], end, h);
    if (res.ec != errc{} || res.ptr != end) return 2;
    Bounds b = bounds(argv[1], h);
    Filter filter(b, h);
    long long cases;
    if (!(cin >> cases) || cases < 0 || cases > 1000000000) return 2;
    long long count[5]{};
    string word;
    for (long long i = 0; i < cases; i++) {
        if (!(cin >> word)) return 2;
        int result = filter.test(word);
        ++count[result];
    }
    if (cin >> word) return 2;
    svid::out.u8('E');
    svid::out.flush();
    cerr << b.n << " " << h << " " << b.hull << " " << b.triangle << " " << cases;
    for (int k : {1, 2, 3, 4, 0}) cerr << " " << count[k];
    cerr << endl;
}
