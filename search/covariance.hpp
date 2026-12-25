#pragma once
#include "orient.hpp"
namespace geom {
// An optional log row for the covariance bound. All contact weights and
// AM-GM weights are integers. No claim is made that either choice is optimal.
struct Covariance {
    using i64 = sep::i64;
    static constexpr int total = 4096, bound = total + sep::MAX_D;
    struct Logs {
        i64 lo[bound + 1]{}, hi[bound + 1]{};
        Logs() {
            for (int j = 1; j <= bound; j++) {
                lo[j] = sep::lg(j, 1);
                hi[j] = -sep::lg(1, j);
            }
        }
    };
    const Problem &p;
    svid::Journal *jr = nullptr;
    int w[sep::MAX_N]{};
    int list[sep::MAX_D], nt = 0;
    i64 cap;
    Covariance(const Problem &p, int num, int den) : p(p), cap(-sep::lg(den, num)) {
        for (int t = 1; t <= p.dim; t++)
            if (p.tri[t][2] < p.h) list[nt++] = t;
        for (int i = 0; i < p.h; i++) w[i] = 1;
    }
    void step(sep::Vector &v) {
        static const Logs log;
        i64 rho[sep::MAX_D], area[sep::MAX_D], grad[sep::MAX_D];
        for (int t = 0; t < nt; t++)
            area[t] = sep::tb.expo[clamp<i64>((2 * v.x[list[t]] + sep::unit / 2) / sep::unit, 0,
                                              sep::limit)];
        int sw = 0, q = 0, mass[sep::MAX_N]{};
        for (int loop = 0; loop < 2; loop++) {
            sw = accumulate(w, w + p.h, 0);
            i64 sum = 0;
            for (int k = 0; k < nt; k++) {
                auto [a, b, c] = p.tri[list[k]];
                rho[k] = area[k] * w[a] * w[b] * w[c];
                sum += rho[k];
            }
            q = 0;
            fill_n(mass, p.h, 0);
            for (int k = 0; k < nt; k++) {
                int m = int((sep::i128(total) * rho[k] + sum / 2) / sum);
                grad[k] = 2 * m;
                q += m;
                for (int i : p.tri[list[k]]) mass[i] += m;
            }
            // Refresh contact weights once. The last mass is used with
            // exactly the w and sw at which it was computed.
            if (!loop)
                for (int i = 0; i < p.h; i++) w[i] = 1 + mass[i] * total / (3 * q);
        }
        if (q < 1 || q > bound || sw < 1 || sw > bound) abort();
        i64 con = q * (log.lo[q] - cap - 3 * log.hi[sw]);
        for (int i = 0; i < p.h; i++) con += mass[i] * log.lo[w[i]];
        i64 norm = 0, val = 0;
        for (int t = 0; t < nt; t++) {
            i64 g = grad[t];
            con -= g / 2 * log.hi[g / 2];
            norm += g * g;
            val += g * v.x[list[t]];
        }
        if (con + val <= 0) return;
        i64 mult = min<i64>(1 << 20, (con + val + norm / 2) / norm);
        if (svid::out.on) {
            jr->u8(3);
            for (int i = 0; i < p.h; i++) jr->u16(w[i]);
            int c = 0;
            for (int t = 0; t < nt; t++) c += grad[t] > 0;
            jr->u16(c);
            for (int t = 0; t < nt; t++) if (grad[t] > 0) jr->u16(list[t]), jr->u16(unsigned(grad[t] / 2));
            jr->u32(unsigned(mult));
        }
        v.sum += sep::i128(mult) * con;
        for (int t = 0; t < nt; t++) v.x[list[t]] -= mult * grad[t];
    }
    bool solve(sep::Search &engine, int passes) {
        sep::Vector begin, last, mid;
        auto &v = engine.v;
        begin.copy(v, p.dim);
        jr = &engine.j_;
        size_t jb = jr->b.size(), jl = jb, jm = jb;
        for (int i = 1; i <= passes; i++) {
            last.copy(v, p.dim);
            jl = jr->b.size();
            if ((i & (i - 1)) == 0) mid.copy(v, p.dim), jm = jl;
            step(v);
            for (auto r : engine.s.prod) engine.product(r);
            for (auto &r : engine.s.sums) engine.addition(r);
            engine.clip();
            if (engine.impossible_since(last)) { engine.from = jl; return true; }
            if (engine.impossible_since(mid)) { engine.from = jm; return true; }
            if (engine.impossible_since(begin)) { engine.from = jb; return true; }
        }
        return false;
    }
};
} // namespace geom
