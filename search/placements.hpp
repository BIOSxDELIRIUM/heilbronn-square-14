#pragma once
#include "regions.hpp"
#include <iostream>
#include <string>

namespace regions {
// Read lexicographic signs on increasing triples and prepare oriented
// determinant inequalities. The occupancy constants are proved in the
// convex calculation. The eight-interior bound uses the convex 11 result.
template <int N> struct Word {
    int sign[N][N][N]{};
    i64 area[N][N][N]{};
    vector<Triangle> triangles;

    Word(int h, const string &word, i64 minimum) {
        if (h < 3 || h > N || word.size() != size_t(N * (N - 1) * (N - 2) / 6)) abort();
        int t = 0;
        for (int i = 0; i < N; i++)
            for (int j = i + 1; j < N; j++)
                for (int k = j + 1; k < N; k++) {
                    char s = word[t++];
                    if (s != '+' && s != '-') abort();
                    int z = s == '+' ? 1 : -1;
                    sign[i][j][k] = sign[j][k][i] = sign[k][i][j] = z;
                    sign[j][i][k] = sign[i][k][j] = sign[k][j][i] = -z;
                    triangles.push_back({i, z > 0 ? j : k, z > 0 ? k : j, minimum});
                }
        for (auto &[a, b, c, w] : triangles) {
            int count = 0;
            for (int i = h; i < N; i++)
                count += sign[a][b][i] > 0 && sign[b][c][i] > 0 && sign[c][a][i] > 0;
            constexpr int lower[] = {10, 30, 74, 80, 140, 174, 205, 225, 235, 235, 255, 255};
            if (count > 11) abort();
            w = minimum * lower[count] / 10;
            area[a][b][c] = area[a][c][b] = area[b][a][c] = area[b][c][a] = area[c][a][b] =
                area[c][b][a] = w;
        }
    }

    // Test a permuted copy of the certified neighborhood. Hull order is
    // cyclic. Interior ranks are the ray order from the first contact.
    template <class Neighborhood>
    bool match(int h, int e, const string &reference, const Neighborhood &box,
               Neighborhood &out) const {
        if (h < 3 || h >= N || e < 0 || e >= h) abort();
        int label[N];
        for (int i = 0; i < h; i++) label[i] = (e + i) % h;
        bool used[N]{};
        for (int i = h; i < N; i++) {
            int rank = 0;
            for (int j = h; j < N; j++) rank += sign[e][j][i] > 0;
            if (used[rank]) return false;
            used[rank] = true;
            label[h + rank] = i;
        }
        int index = 0;
        if (reference.size() != size_t(N * (N - 1) * (N - 2) / 6)) abort();
        for (int i = 0; i < N; i++)
            for (int j = i + 1; j < N; j++)
                for (int k = j + 1; k < N; k++) {
                    char s = sign[label[i]][label[j]][label[k]] > 0 ? '+' : '-';
                    if (reference[index++] != s) return false;
                }
        for (int i = 0; i < N; i++) out[label[i]] = box[i];
        return true;
    }
};

// The first two support types constrain an edge of the hull. Along any
// supporting line the other coordinate changes by at most S. Opposite
// signs on a pair of triangles give a directed gap of at least 2w/S.
template <int N>
void projection_gaps(const Word<N> &word, int a, int b, int axis, i64 w, vector<Difference> &out) {
    for (int u = 0; u < N; u++)
        for (int v = 0; v < N; v++)
            if (word.sign[a][u][v] > 0 && word.sign[b][u][v] < 0)
                out.push_back({v, u, axis, int(2 * w / S)});
}

template <class Checker> int read_cases() {
    int h;
    size_t count;
    string reference;
    int versions = 1;
    if (!(cin >> h >> count >> reference) || h < Checker::first || h > Checker::last) return 2;
    if constexpr (Checker::multiple)
        if (!(cin >> versions) || versions < 1 || versions > 256) return 2;
    vector<typename Checker::Neighborhood> boxes(versions);
    for (auto &box : boxes)
        for (auto &row : box) {
            for (int &v : row)
                if (!(cin >> v) || v < 0 || v > S) return 2;
            if (row[0] > row[1] || row[2] > row[3]) return 2;
        }
    Statistics stats;
    string word;
    for (size_t i = 0; i < count; i++) {
        if (!(cin >> word)) return 2;
        zhurnal::out.c('W');
        Checker test(h, word, stats);
        if constexpr (Checker::multiple)
            if (word == reference) test.variants = boxes;
        if (!test.run_all(word, reference, boxes[0])) {
            cerr << "Unresolved word " << word << " in position " << i << endl;
            return 1;
        }
    }
    if (cin >> word) return 2;
    stats.check();
    zhurnal::out.c('Z');
    zhurnal::out.flush();
    cerr << h << " " << Checker::minimum << " " << count << " " << stats.placements << " "
         << stats.nodes << " " << stats.clipped << " " << stats.linear << " " << stats.local << " "
         << stats.depth << endl;
    return 0;
}
} // namespace regions
