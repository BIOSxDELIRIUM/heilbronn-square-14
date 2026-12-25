#include "placements.hpp"
using namespace regions;

template <int N> struct SquareSearch : Search<N, 2 * S> {
    static_assert(N >= 11 && N <= 14);
    using Base = Search<N, 2 * S>;
    using Base::h, Base::triangles, Base::differences, Base::target, Base::run;
    using typename Base::Box;
    using typename Base::Neighborhood;
    static constexpr int first = 4, last = N >= 13 ? 11 : 10;
    static constexpr bool multiple = N >= 13;
    static constexpr i64 minimum =
        multiple ? i64(wide(S) * S * (N == 13 ? 54039833338 : 48607959241) / 1000000000000)
                 : i64(wide(S) * S * (N == 11 ? 74074074 : 65197717) / 1000000000);
    Word<N> word;
    SquareSearch(int h, const string &signs, Statistics &stats)
        : Base(h, stats), word(h, signs, minimum) {}

    bool placement(int a, int c, int r, int s, const Neighborhood *local) {
        int b = (a + 1) % h, d = (c + 1) % h;
        for (int x : {int('p'), a, c, r, s}) zhurnal::out.c(x);
        Box p;
        triangles = word.triangles;
        differences.clear();
        Base::projections.clear();
        target = local;
        p[a].hi[0] = p[b].hi[0] = 0;
        p[c].hi[1] = p[d].hi[1] = 0;
        p[r].lo[0] = S;
        p[s].lo[1] = S;
        // The opposite contact projects between the chosen flush endpoints.
        differences.push_back({a, r, 1, 0});
        differences.push_back({r, b, 1, 0});
        differences.push_back({d, s, 0, 0});
        differences.push_back({s, c, 0, 0});
        // Each coordinate is monotone from its minimum to its maximum on
        // both hull chains. The flat edges themselves already have fixed values.
        auto arc = [&](int i, int j, int axis, bool up) {
            for (int u = i; u != j; u = (u + 1) % h) {
                int v = (u + 1) % h;
                differences.push_back({up ? v : u, up ? u : v, axis, 0});
            }
        };
        arc(b, r, 0, true);
        arc(r, a, 0, false);
        arc(d, s, 1, true);
        arc(s, c, 1, false);
        if constexpr (N >= 13) {
            Base::add_projections(word, a, b, 0);
            Base::add_projections(word, c, d, 1);
        } else {
            projection_gaps(word, a, b, 0, minimum, differences);
            projection_gaps(word, c, d, 1, minimum, differences);
        }
        if (!run(p)) {
            cerr << "Contacts " << a << " " << c << " " << r << " " << s << endl;
            return false;
        }
        return true;
    }

    // The chosen first side can be any of the four sides of the
    // reference square. A clockwise quarter turn sends (x,y) to (y,S-x).
    bool match(int e, const string &reference, const Neighborhood &box, Neighborhood &out) {
        if (h != 8) return false;
        for (int j = 0; j < 4; j++) {
            if (!word.match(h, (e + 8 - 2 * j) % 8, reference, box, out)) continue;
            for (int k = 0; k < j; k++)
                for (auto &row : out) row = {row[2], row[3], S - row[1], S - row[0]};
            return true;
        }
        return false;
    }

    bool run_all(const string &, const string &reference, const Neighborhood &box) {
        for (int e = 0; e < h; e++) {
            Neighborhood out;
            auto local = !multiple && match(e, reference, box, out) ? &out : nullptr;
            for (int j = 1; j <= h - 2; j++)
                for (int u = j + 1; u < h; u++)
                    for (int v = max(j + 2, u); v <= h; v++)
                        if (!placement(e, (e + j) % h, (e + u) % h, (e + v) % h, local))
                            return false;
        }
        return true;
    }
};
int main(int argc, char **argv) {
    if (argc != 2) return 2;
    if (string(argv[1]) == "11") return read_cases<SquareSearch<11>>();
    if (string(argv[1]) == "12") return read_cases<SquareSearch<12>>();
    if (string(argv[1]) == "13") return read_cases<SquareSearch<13>>();
    if (string(argv[1]) == "14") return read_cases<SquareSearch<14>>();
    return 2;
}
