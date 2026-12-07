// The Arb C interface supplies rigorous real balls for exp, log and I_d.
#include <arb.h>
#include <arb_hypgeom.h>
#include <cstdio>
#include <stdexcept>

constexpr slong prec = 192;
constexpr int last = 28;

struct Ball {
    arb_t v;
    explicit Ball(long k = 0) { arb_init(v); arb_set_si(v, k); }
    Ball(const Ball& other) { arb_init(v); arb_set(v, other.v); }
    Ball& operator=(const Ball& other) { arb_set(v, other.v); return *this; }
    ~Ball() { arb_clear(v); }
};

Ball add(const Ball& a, const Ball& b) {
    Ball r; arb_add(r.v, a.v, b.v, prec); return r;
}
Ball sub(const Ball& a, const Ball& b) {
    Ball r; arb_sub(r.v, a.v, b.v, prec); return r;
}
Ball mul(const Ball& a, const Ball& b) {
    Ball r; arb_mul(r.v, a.v, b.v, prec); return r;
}
Ball divv(const Ball& a, const Ball& b) {
    Ball r; arb_div(r.v, a.v, b.v, prec); return r;
}
Ball power(const Ball& a, unsigned n) {
    Ball r; arb_pow_ui(r.v, a.v, n, prec); return r;
}
Ball expo(const Ball& a) { Ball r; arb_exp(r.v, a.v, prec); return r; }
Ball logg(const Ball& a) { Ball r; arb_log(r.v, a.v, prec); return r; }
Ball bessel(unsigned d, const Ball& beta) {
    Ball r, order(d); arb_hypgeom_bessel_i(r.v, order.v, beta.v, prec); return r;
}

// The sum through d=D is increased by an interval [0, q^D/(1-q)].
// Each normalized character weight at d is at most q^(d-1).
Ball finish_sum(const Ball& sum, const Ball& q) {
    if (!arb_is_positive(sub(Ball(1), q).v)) throw std::runtime_error("tail ratio");
    Ball tail = divv(power(q, last), sub(Ball(1), q));
    Ball interval, zero;
    arb_union(interval.v, zero.v, tail.v, prec);
    return add(sum, interval);
}

Ball heat_sum(const Ball& t) {
    Ball sum;
    for (long d = 1; d <= last; ++d) {
        sum = add(sum, expo(divv(mul(Ball(1 - d*d), t), Ball(2))));
    }
    return finish_sum(sum, expo(divv(mul(Ball(-3), t), Ball(2))));
}

Ball cost(const Ball& z, const Ball& doubled) {
    return sub(mul(Ball(2), logg(z)), logg(doubled));
}

Ball heat(const Ball& t) {
    return cost(heat_sum(t), heat_sum(mul(Ball(2), t)));
}

Ball finite(unsigned n, const Ball& beta) {
    Ball i1 = bessel(1, beta);
    Ball q = power(divv(bessel(2, beta), i1), n);
    Ball sum, doubled;
    for (int d = 1; d <= last; ++d) {
        Ball weight = power(divv(bessel(d, beta), i1), n);
        sum = add(sum, weight);
        doubled = add(doubled, power(weight, 2));
    }
    return cost(finish_sum(sum, q), finish_sum(doubled, power(q, 2)));
}

void display(const Ball& b) { arb_printn(b.v, 18, 0); }

int main() {
    const long grid = 100000000;
    const Ball threshold = divv(Ball(1), Ball(45));
    auto residual = [&](long x) { return sub(heat(divv(Ball(x), Ball(grid))), threshold); };
    long low = 2*grid, high = 4*grid;
    if (!arb_is_positive(residual(low).v) || !arb_is_negative(residual(high).v)) return 1;
    while (high - low > 1) {
        long mid = (low + high) / 2;
        Ball value = residual(mid);
        if (arb_is_positive(value.v)) low = mid;
        else if (arb_is_negative(value.v)) high = mid;
        else throw std::runtime_error("threshold test inconclusive");
    }
    std::printf("threshold endpoints times 100000000, residuals\n");
    for (long end : {low, high}) {
        std::printf("%ld ", end); display(residual(end)); std::puts("");
    }
    std::printf("t N Wilson_H heat_H Wilson_minus_heat\n");
    for (long t : {2, 3, 4}) {
        Ball continuum = heat(Ball(t));
        for (unsigned n : {8u, 32u, 128u, 512u, 2048u}) {
            Ball lattice = finite(n, divv(Ball(n), Ball(t)));
            if (!arb_is_finite(lattice.v)) return 2;
            std::printf("%ld %u ", t, n); display(lattice); std::printf(" ");
            display(continuum); std::printf(" "); display(sub(lattice, continuum)); std::puts("");
        }
    }
}
