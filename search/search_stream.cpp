#include "covariance.hpp"

#include <charconv>
#include <cstdio>
#include <cstdlib>

using namespace geom;

// Lower bounds for a triangle containing k further points, in tenths
// of one minimum area. Entry 0 is trivial, entry 1 follows by a fan.
// Entries 2 to 7 are *proved* by the triangular-hull runs. A run never
// uses its own output as a bound.
constexpr int anchored[] = {10, 30, 74, 80, 140, 174, 205, 225};

struct Proof : Problem {
    int cutoff;
    bool empty_ears;
    long long roots = 0, nodes = 0, conflicts = 0, separated = 0, open = 0;
    // Optionally replay a disjoint residue class of frontier nodes.
    // Every process regenerates the same prefix. Only part zero counts it.
    int part = 0, parts = 1, level = 0;
    long long frontier = 0, assigned = 0;
    sep::System sys;
    sep::i64 low[10];

    bool disk15, square14, disk16 = false;
    int gcov = 0;                                    // general mode "caps:CAP:TRI:COV" (tenths, thousandths, millionths)
    Proof(int n, int h, int b, bool square, bool disk_child, bool disk15 = false, bool square14 = false, bool disk16_ = false)
        : Problem(n, h), cutoff(b), empty_ears(n == 12 && (b == 255 || (h == 7 && b == 261))), disk15(disk15), square14(square14) {
        sys.clear(dim, b, 10);
        for (int i = 0; i <= 9; i++)
            low[i] = (i + 3 < n && i <= 7) ? sep::lg(anchored[i], 10) : sep::lg(2 * i + 1, 1);
        // A triangle in a square has at most half the area of the square.
        if (square)
            for (int t = 1; t <= dim; ++t) sys.hi[t] = -sep::lg(20, b);
        // In the disk-13 deletion cover no individual normalized
        // triangle can exceed the area of an inscribed equilateral one.
        if (disk_child)
            for (int t = 1; t <= dim; ++t) sys.hi[t] = -sep::lg(100, 1516);
        // Square 14: no normalized triangle exceeds half the square, 1/m < 20.573.
        if (square14)
            for (int t = 1; t <= dim; ++t) sys.hi[t] = -sep::lg(1000, 20573);
        // Disk 15: no normalized triangle exceeds 3*sqrt(3)/2/delta < 18.548.
        if (disk15)
            for (int t = 1; t <= dim; ++t) sys.hi[t] = -sep::lg(1000, 18548);
        // Disk 16: delta = 0.13226952862..., no normalized triangle exceeds 3*sqrt(3)/2/delta < 19.643.
        disk16 = disk16_;
        if (disk16)
            for (int t = 1; t <= dim; ++t) sys.hi[t] = -sep::lg(1000, 19643);
        // The hull-12 deletion argument gives empty ears of measure <= 2.
        // The disk-12 heptagon case uses the 11-point heptagon bound
        // at 24.1 to give empty ears of measure <= 26.1 - 23.5.
        if (empty_ears) {
            for (int i = 0; i < h; i++) {
                int t = ref[i][(i + 1) % h][(i + 2) % h];
                sys.hi[abs(t)] = -sep::lg(10, b - 235);
            }
        }
    }

    // Stream: N another part, C contradictory signs, O occupancy, X certificate, S split on a triple, W a word is left
    void general(int tri, int cov) {
        gcov = cov;
        for (int t = 1; t <= dim; ++t) sys.hi[t] = min<sep::i64>(sys.hi[t], -sep::lg(1000, tri));
    }

    void visit(Signs s, const sep::Vector *prev = nullptr, int depth = 0) {
        if (depth == level) {
            if (frontier++ % parts != part) { svid::out.u8('N'); return; }
            ++assigned;
        }
        bool count = (depth >= level || part == 0);
        if (count) ++nodes;
        if (!propagate(s, sys)) {
            if (count) ++conflicts;
            svid::out.u8('C');
            return;
        }
        fans(sys);
        for (const auto &row : sys.sums) check_sum(s, row);
        for (int t = 1; t <= dim; t++) {
            int c = inside(s, t);
            if (c > 9) abort();
            sys.lo[t] = low[c];
            if (sys.lo[t] > sys.hi[t]) {
                if (count) ++separated;
                svid::out.u8('O');
                return;
            }
        }

        int j = split(s);
        sep::Search obj(sys);
        // The parent iterate gives a convenient starting point. All
        // inequalities used for this node are local to this new search.
        if (prev) copy(prev->x + 1, prev->x + dim + 1, obj.v.x + 1);
        int passes = n == h ? 40000 : (cutoff >= 300) ? (j ? 14 : 90) : (j ? 18 : 256);
        if (obj.solve(passes)) {
            if (count) ++separated;
            obj.emit('X');
            return;
        }
        if (j) {
            std::vector<unsigned char>().swap(obj.j_.b);
            svid::out.u8('S');
            svid::out.u16(j);
            for (int v : {1, -1}) {
                s.s[j] = v;
                visit(s, &obj.v, depth + 1);
            }
            return;
        }

        // Without an exclusion, keep the full sign pattern for independent
        // checking against the exact certificates. No timeout accepts a leaf.
        chord_fans(s, sys);
        if (obj.solve(cutoff == 274 ? 384 : (cutoff >= 300) ? 110 : 10000)) {
            if (count) ++separated;
            obj.emit('X');
            return;
        }
        // Any probability weights on points of the unit disk satisfy
        // sum w_i w_j w_k D^2 <= 1/4, so in units of delta the cap is 1/(4 delta^2) < 12.740712.
        // In a unit square both variances are at most 1/4, cap 1/(16 m^2) < 26.452506.
        if (disk15 || square14 || disk16 || gcov) {
            sep::Search next(sys);
            if (geom::Covariance(*this, gcov ? gcov : disk15 ? 12740712 : disk16 ? 14289611 : 26452506, 1000000).solve(next, 300)) {
                if (count) ++separated;
                next.emit('X');
                return;
            }
        }
        svid::out.u8('W');
        if (!count) return;
        ++open;
    }

    void run() {
        each(empty_ears ? 2 : 1, [&](const auto &p) {
            ++roots;
            Signs s;
            seed(s, p);
            svid::out.u8('R');
            for (const auto &q : p) for (int i = 0; i < h; i++) svid::out.u8(q[i]);
            visit(s);
        });
        long long effective = part == 0 ? roots - frontier + assigned : assigned;
        if (!roots || nodes + effective != 2 * (conflicts + separated + open)) abort();
        svid::out.u8('E');
        svid::out.flush();
        cerr << n << " " << h << " " << cutoff << " " << roots << " " << nodes << " " << conflicts
             << " " << separated << " " << open;
        if (parts > 1)
            cerr << " " << level << " " << frontier << " " << assigned << " " << part << " "
                 << parts;
        cerr << endl;
    }
};

int number(const char *arg) {
    int i = 0;
    auto end = arg + char_traits<char>::length(arg);
    auto result = from_chars(arg, end, i);
    if (result.ec != errc{} || result.ptr != end) abort();
    return i;
}

int main(int argc, char **argv) {
    svid::out.on = true;
    int part = 0, parts = 1;
    if (argc == 6) {
        part = number(argv[4]);
        parts = number(argv[5]);
        argc = 4;
        if (part < 0 || part >= parts || parts > 1000000) return 2;
    }
    if (argc != 3 && argc != 4) {
        cerr << "Usage: verify N H [disk|triangle|square|disk-child|extend|wide|deep|reach [PART "
                "PARTS]]\n";
        return 2;
    }
    int n = number(argv[1]), h = number(argv[2]), b = 0, gtri = 0, gcov = 0;
    if (argc == 4 && string(argv[3]) == "square") {
        if ((n != 11 && n != 12) || h < 4 || h > 10) return 2;
        b = n == 11 ? 270 : 307;
    } else if (argc == 4 && string(argv[3]) == "triangle") {
        if ((n != 11 && n != 12) || h < 3 || h > 10) return 2;
        b = n == 11 ? 274 : 323;
    } else if (argc == 4 && string(argv[3]) == "disk-child") {
        if (n != 12 || h < 7 || h > 10) return 2;
        b = h == 7 ? 321 : h == 8 ? 328 : h == 9 ? 333 : 338;
    } else if (argc == 4 && string(argv[3]) == "disk15-child") {
        // Eleven-point deletions of a fifteen-point disk challenger (hulls 4 to 11).
        // Caps in tenths, rounded up, from h*sin(2*pi/h)/delta and one unit per exposed vertex.
        // Three hull vertices: eight interior points need 22.5 > 18.548. Eleven: 34.455 < 34.6.
        if (n != 11 || h < 4 || h > 10) return 2;
        constexpr int caps[] = {286, 340, 371, 385, 375, 365, 355};
        b = caps[h - 4];
    } else if (argc == 4 && string(argv[3]).rfind("caps:", 0) == 0) {
        if (sscanf(argv[3] + 5, "%d:%d:%d", &b, &gtri, &gcov) != 3 || b < 10 || gtri < 1000 || gcov < 0) return 2;
    } else if (argc == 4 && string(argv[3]) == "disk16-child") {
        // Eleven-point deletions of a sixteen-point disk challenger (hulls 4 to 11), the same recursion with delta of the record for 16.
        if (n != 11 || h < 4 || h > 11) return 2;
        constexpr int caps[] = {303, 360, 393, 404, 394, 384, 374, 364};
        b = caps[h - 4];
    } else if (argc == 4 && string(argv[3]) == "convex-position") {
        // All points on the hull: eleven need more than 34.5, twelve more than 43.6 (true values 34.647 and 44.785).
        // Thirteen need more than 46.0 (true value 56.7); used for sixteen points in a disk.
        if (n != h || n < 11 || n > 13) return 2;
        b = n == 11 ? 345 : n == 12 ? 436 : 460;
    } else if (argc == 4 && string(argv[3]) == "triangle14-child") {
        // Eleven-point deletions of a fourteen-point triangle challenger, parent cap 42.06.
        // Eleven points in convex position need only 34.647, so that hull size stays.
        if (n != 11 || h < 3 || h > 11) return 2;
        b = h <= 8 ? 391 : h == 9 ? 381 : h == 10 ? 371 : 361;
    } else if (argc == 4 && string(argv[3]) == "square14-child") {
        // Eleven-point deletions of a fourteen-point square challenger, parent cap 41.146.
        if (n != 11 || h < 4 || h > 11) return 2;
        b = h <= 8 ? 382 : h == 9 ? 372 : h == 10 ? 362 : 352;
    } else if (argc == 4 && string(argv[3]) == "reach") {
        if (n != 11 || h < 3 || h > 11) return 2;
        // Every newly exposed vertex costs another unit on deletion.
        b = h <= 7 ? 399 : 391 - 10 * (h - 8);
    } else if (argc == 4 && string(argv[3]) == "deep") {
        if (n != 11 || h < 3 || h > 11) return 2;
        b = 368;
    } else if (argc == 4 && string(argv[3]) == "wide") {
        if (n != 11 || h < 3 || h > 11) return 2;
        b = 357;
    } else if (argc == 4 && string(argv[3]) == "extend") {
        if (n != 11 || h < 3 || h > 10) return 2;
        b = 313;
    } else if (argc == 4) {
        if (string(argv[3]) != "disk") return 2;
        if (n == 11 && h >= 7 && h <= 9)
            b = (h == 7 ? 241 : h == 8 ? 249 : 254);
        else if (n == 12 && h >= 7 && h <= 10)
            b = (h == 7 ? 261 : h == 8 ? 270 : h == 9 ? 276 : 281);
        else
            return 2;
    } else if (h == 3 && 5 <= n && n <= 10)
        b = anchored[n - 3];
    else if (h == 10 && n == 10)
        b = 261;
    else if (n == 11 && 3 <= h && h <= 9)
        b = 235;
    else if (n == 12 && 5 <= h && h <= 9)
        b = 255;
    else
        return 2;
    Proof proof(n, h, b, argc == 4 && string(argv[3]) == "square",
                argc == 4 && string(argv[3]) == "disk-child",
                argc == 4 && string(argv[3]) == "disk15-child",
                argc == 4 && string(argv[3]) == "square14-child",
                argc == 4 && string(argv[3]) == "disk16-child");
    if (gtri) proof.general(gtri, gcov);
    proof.part = part;
    proof.parts = parts;
    if (parts > 1) proof.level = h == 3 ? 12 : h == 4 ? 7 : h == 5 ? 2 : 0;
    proof.run();
}
