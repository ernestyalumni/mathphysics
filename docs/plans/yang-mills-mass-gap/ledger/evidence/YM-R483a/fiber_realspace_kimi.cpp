#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace {

int parity(int x) {
    int r = 0;
    while (x) {
        r ^= 1;
        x &= x - 1;
    }
    return r;
}

int character(int q, int r) {
    return parity(q & r) ? -1 : 1;
}

struct Field {
    int p;

    int norm(std::int64_t x) const {
        std::int64_t r = x % p;
        if (r < 0) r += p;
        return static_cast<int>(r);
    }
    int add(int a, int b) const {
        int s = a + b;
        if (s >= p) s -= p;
        return s;
    }
    int sub(int a, int b) const {
        int s = a - b;
        if (s < 0) s += p;
        return s;
    }
    int neg(int a) const { return a ? p - a : 0; }
    int mul(int a, int b) const {
        return static_cast<int>((static_cast<std::int64_t>(a) * b) % p);
    }
    int pow(int a, std::int64_t e) const {
        int r = 1;
        while (e) {
            if (e & 1) r = mul(r, a);
            a = mul(a, a);
            e >>= 1;
        }
        return r;
    }
    int inv(int a) const { return pow(a, static_cast<std::int64_t>(p) - 2); }
};

struct Plaquette {
    std::array<int, 4> edge{};
    std::array<int, 4> eps{};
};

struct Geometry {
    int d, R, N, E, T = 0, n = 0;
    std::vector<unsigned char> forest, prescribed;
    std::vector<int> prescribedEdge;
    std::vector<int> freeIndex, freeEdges;
    std::vector<Plaquette> plaquettes;
    std::vector<int> D0;

    static std::array<int, 4> coordinates(int v) {
        std::array<int, 4> x{};
        for (int i = 0; i < 4; ++i) x[i] = (v >> (2 * i)) & 3;
        return x;
    }
    static int vertex(const std::array<int, 4>& x) {
        int v = 0;
        for (int i = 0; i < 4; ++i) v |= x[i] << (2 * i);
        return v;
    }
    int edge(const std::array<int, 4>& x, int mu) const {
        return vertex(x) * d + mu;
    }
    static std::array<int, 4> step(std::array<int, 4> x, int mu) {
        x[mu] = (x[mu] + 1) & 3;
        return x;
    }

    explicit Geometry(int dim) : d(dim) {
        R = 1 << d;
        N = 1;
        for (int i = 0; i < d; ++i) N *= 4;
        E = N * d;

        forest.assign(E, 0);
        prescribed.assign(E, 0);
        prescribedEdge.assign(R * d, -1);

        // Root each cell at its all-even vertex.  The parent removes the
        // first nonzero parity bit.
        for (int c = 0; c < R; ++c) {
            std::array<int, 4> root{};
            for (int i = 0; i < d; ++i)
                root[i] = 2 * ((c >> i) & 1);

            for (int mask = 1; mask < R; ++mask) {
                int b = 0;
                while (!(mask & (1 << b))) ++b;
                const int parent = mask ^ (1 << b);
                auto x = root;
                for (int i = 0; i < d; ++i)
                    if (parent & (1 << i)) ++x[i];
                forest[edge(x, b)] = 1;
            }

            // Second half of U_{a,mu} U_{a+mu,mu}.
            for (int mu = 0; mu < d; ++mu) {
                auto x = root;
                ++x[mu];
                const int e = edge(x, mu);
                prescribed[e] = 1;
                prescribedEdge[c * d + mu] = e;
            }
        }

        std::vector<int> typeOf(R * d, -1);
        std::vector<int> edgeType(E, -1), edgeTranslation(E, 0);
        int freeCount = 0;

        for (int v = 0; v < N; ++v) {
            const auto x = coordinates(v);
            for (int mu = 0; mu < d; ++mu) {
                const int e = v * d + mu;
                if (forest[e] || prescribed[e]) continue;

                int par = 0, tr = 0;
                for (int i = 0; i < d; ++i) {
                    if (x[i] & 1) par |= 1 << i;
                    if (x[i] & 2) tr |= 1 << i;
                }
                const int typeKey = par * d + mu;
                if (typeOf[typeKey] < 0) typeOf[typeKey] = T++;
                edgeType[e] = typeOf[typeKey];
                edgeTranslation[e] = tr;
                ++freeCount;
            }
        }

        n = T * R;
        if (T != (d - 1) * (R - 1) || freeCount != n)
            throw std::runtime_error("incorrect free-link orbit count");

        freeIndex.assign(E, -1);
        freeEdges.assign(n, -1);
        for (int v = 0; v < N; ++v) {
            for (int mu = 0; mu < d; ++mu) {
                const int e = v * d + mu;
                if (edgeType[e] < 0) continue;
                const int idx = edgeTranslation[e] * T + edgeType[e];
                freeIndex[e] = idx;
                freeEdges[idx] = e;
            }
        }
        for (int idx : freeEdges)
            if (idx < 0) throw std::runtime_error("incomplete free-link orbit");

        // Canonical positive plaquette: bottom, right, backward top,
        // backward left.
        for (int v = 0; v < N; ++v) {
            const auto x = coordinates(v);
            for (int mu = 0; mu < d; ++mu) {
                for (int nu = mu + 1; nu < d; ++nu) {
                    const auto xm = step(x, mu);
                    const auto xn = step(x, nu);
                    Plaquette pl;
                    pl.edge = {edge(x, mu), edge(xm, nu),
                               edge(xn, mu), edge(x, nu)};
                    pl.eps = {1, 1, -1, -1};
                    plaquettes.push_back(pl);
                }
            }
        }

        D0.assign(n * n, 0);
        for (const auto& pl : plaquettes) {
            for (int j = 0; j < 4; ++j) {
                const int a = freeIndex[pl.edge[j]];
                if (a < 0) continue;
                for (int k = 0; k < 4; ++k) {
                    const int b = freeIndex[pl.edge[k]];
                    if (b >= 0)
                        D0[a * n + b] += pl.eps[j] * pl.eps[k];
                }
            }
        }
    }
};

// Invert the real-space block-circulant D0 by its coarse translation orbits.
// This also gives det(D0) without a 720-by-720 cubic elimination.
bool invertD0(const Geometry& g, const Field& F,
              int& determinant, std::vector<int>& G) {
    const int T = g.T, R = g.R, n = g.n, width = 2 * T;
    std::vector<int> inverseBlocks(R * T * T, 0);
    determinant = 1;

    for (int k = 0; k < R; ++k) {
        std::vector<int> a(T * width, 0);

        for (int t = 0; t < T; ++t) {
            a[t * width + T + t] = 1;
            for (int u = 0; u < T; ++u) {
                int value = 0;
                for (int v = 0; v < R; ++v) {
                    const int x = F.norm(g.D0[t * n + (v * T + u)]);
                    value = character(k, v) > 0 ? F.add(value, x)
                                                : F.sub(value, x);
                }
                a[t * width + u] = value;
            }
        }

        int blockDet = 1;
        for (int col = 0; col < T; ++col) {
            int pivot = col;
            while (pivot < T && a[pivot * width + col] == 0) ++pivot;
            if (pivot == T) {
                determinant = 0;
                G.clear();
                return false;
            }
            if (pivot != col) {
                for (int j = 0; j < width; ++j)
                    std::swap(a[pivot * width + j], a[col * width + j]);
                blockDet = F.neg(blockDet);
            }

            const int pv = a[col * width + col];
            blockDet = F.mul(blockDet, pv);
            const int ip = F.inv(pv);
            for (int j = col; j < width; ++j)
                a[col * width + j] = F.mul(a[col * width + j], ip);

            for (int i = 0; i < T; ++i) {
                if (i == col) continue;
                const int factor = a[i * width + col];
                if (!factor) continue;
                for (int j = col; j < width; ++j) {
                    const int term = F.mul(factor, a[col * width + j]);
                    a[i * width + j] = F.sub(a[i * width + j], term);
                }
            }
        }

        determinant = F.mul(determinant, blockDet);
        for (int t = 0; t < T; ++t)
            for (int u = 0; u < T; ++u)
                inverseBlocks[k * T * T + t * T + u] =
                    a[t * width + T + u];
    }

    G.assign(n * n, 0);
    const int scale = F.inv(R);
    for (int k = 0; k < R; ++k) {
        for (int r = 0; r < R; ++r) {
            for (int s = 0; s < R; ++s) {
                const int sign = character(k, r ^ s);
                for (int t = 0; t < T; ++t) {
                    for (int u = 0; u < T; ++u) {
                        int term = F.mul(
                            scale, inverseBlocks[k * T * T + t * T + u]);
                        if (sign < 0) term = F.neg(term);
                        int& destination = G[(r * T + t) * n + (s * T + u)];
                        destination = F.add(destination, term);
                    }
                }
            }
        }
    }

    // Sparse independent check of the orbit inversion and its orientation.
    std::vector<std::vector<std::pair<int, int>>> rows(n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            if (g.D0[i * n + j])
                rows[i].push_back({j, F.norm(g.D0[i * n + j])});

    for (int i = 0; i < n; ++i) {
        for (int k = 0; k < n; ++k) {
            int value = 0;
            for (const auto& [j, dij] : rows[i])
                value = F.add(value, F.mul(dij, G[j * n + k]));
            if (value != (i == k ? 1 : 0))
                throw std::runtime_error("D0 orbit inverse check failed");
        }
    }
    return true;
}

struct Result {
    int classical, longitudinal, transverse, phase, total;
};

Result computeKey(const Geometry& g, const Field& F,
                  const std::vector<int>& G, int q, int sourceMu) {
    const int n = g.n;
    std::vector<int> h(g.E, 0), rhs(n, 0);

    for (int c = 0; c < g.R; ++c) {
        for (int mu = 0; mu < g.d; ++mu) {
            if (mu == sourceMu)
                h[g.prescribedEdge[c * g.d + mu]] =
                    F.norm(character(q, c));
        }
    }

    // rhs = C_f^* C_r w, followed by h_f = -G rhs.
    for (const auto& pl : g.plaquettes) {
        int prescribedCurl = 0;
        for (int j = 0; j < 4; ++j) {
            const int value = h[pl.edge[j]];
            prescribedCurl = pl.eps[j] > 0
                ? F.add(prescribedCurl, value)
                : F.sub(prescribedCurl, value);
        }
        for (int j = 0; j < 4; ++j) {
            const int idx = g.freeIndex[pl.edge[j]];
            if (idx < 0) continue;
            rhs[idx] = pl.eps[j] > 0
                ? F.add(rhs[idx], prescribedCurl)
                : F.sub(rhs[idx], prescribedCurl);
        }
    }

    for (int i = 0; i < n; ++i) {
        int value = 0;
        for (int j = 0; j < n; ++j)
            value = F.add(value, F.mul(G[i * n + j], rhs[j]));
        h[g.freeEdges[i]] = F.neg(value);
    }

    std::vector<int> Zparallel(n * n, 0), Ztransverse(n * n, 0);
    std::vector<int> M(n * n, 0);
    int classical = 0;

    for (const auto& pl : g.plaquettes) {
        std::array<int, 4> alpha{};
        int prefix = 0;

        for (int j = 0; j < 4; ++j) {
            alpha[j] = prefix;
            if (pl.eps[j] < 0)
                alpha[j] = F.sub(alpha[j], h[pl.edge[j]]);
            prefix = pl.eps[j] > 0
                ? F.add(prefix, h[pl.edge[j]])
                : F.sub(prefix, h[pl.edge[j]]);
        }
        const int theta = prefix;
        const int theta2 = F.mul(theta, theta);
        classical = F.add(classical, theta2);

        for (int j = 0; j < 4; ++j) {
            const int a = g.freeIndex[pl.edge[j]];
            if (a < 0) continue;

            for (int k = 0; k < 4; ++k) {
                const int b = g.freeIndex[pl.edge[k]];
                if (b < 0) continue;
                const int ep = F.norm(pl.eps[j] * pl.eps[k]);
                const int term = F.neg(F.mul(theta2, ep));
                int& destination = Zparallel[a * n + b];
                destination = F.add(destination, term);
            }

            int& diagonal = Ztransverse[a * n + a];
            diagonal = F.sub(diagonal, theta2);
        }

        for (int j = 0; j < 4; ++j) {
            const int a = g.freeIndex[pl.edge[j]];
            if (a < 0) continue;
            for (int k = j + 1; k < 4; ++k) {
                const int b = g.freeIndex[pl.edge[k]];
                if (b < 0) continue;

                // A = 2(alpha_k-alpha_j)-theta_p, for row j, column k.
                const int difference = F.sub(alpha[k], alpha[j]);
                const int A = F.sub(F.mul(2, difference), theta);
                const int ep = F.norm(pl.eps[j] * pl.eps[k]);

                const int z = F.neg(F.mul(ep, F.mul(A, A)));
                Ztransverse[a * n + b] =
                    F.add(Ztransverse[a * n + b], z);
                Ztransverse[b * n + a] =
                    F.add(Ztransverse[b * n + a], z);

                const int m = F.mul(ep, A);
                M[a * n + b] = F.add(M[a * n + b], m);
                M[b * n + a] = F.sub(M[b * n + a], m);
            }
        }
    }

    int trParallel = 0, trTransverse = 0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            const int idx = i * n + j;
            // Both Z matrices are symmetric, so Z_{j,i}=Z_{i,j}.
            trParallel = F.add(
                trParallel, F.mul(G[idx], Zparallel[idx]));
            trTransverse = F.add(
                trTransverse, F.mul(G[idx], Ztransverse[idx]));
        }
    }

    // K=G M using the sparse real-space M.  Then tr(K^2) needs no
    // dense cubic matrix multiplication.
    std::vector<std::vector<std::pair<int, int>>> mRows(n);
    std::vector<int> activeRows;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j)
            if (M[i * n + j]) mRows[i].push_back({j, M[i * n + j]});
        if (!mRows[i].empty()) activeRows.push_back(i);
    }

    std::vector<int> K(n * n, 0);
    for (int i = 0; i < n; ++i) {
        for (const int j : activeRows) {
            const int gij = G[i * n + j];
            if (!gij) continue;
            for (const auto& [k, mjk] : mRows[j]) {
                int& destination = K[i * n + k];
                destination = F.add(destination, F.mul(gij, mjk));
            }
        }
    }

    int phase = 0;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            phase = F.add(phase, F.mul(K[i * n + j], K[j * n + i]));

    Result result;
    result.classical = classical;
    result.longitudinal = F.mul(F.inv(2), trParallel);
    result.transverse = trTransverse;
    result.phase = phase;
    result.total = F.add(F.add(result.longitudinal,
                               result.transverse), result.phase);
    return result;
}

} // namespace

int main() {
    bool success = true;
    try {
        const std::array<int, 3> primes =
            {998244353, 1000000007, 1000000009};

        std::vector<Geometry> geometries;
        geometries.reserve(3);
        for (int d = 2; d <= 4; ++d) geometries.emplace_back(d);

        for (const int prime : primes) {
            const Field F{prime};

            for (int d = 2; d <= 4; ++d) {
                const Geometry& g = geometries[d - 2];
                std::vector<int> G;
                int determinant = 0;

                if (!invertD0(g, F, determinant, G)) {
                    std::cout << "DET " << prime << ' ' << d << " 0\n";
                    std::cerr << "Singular D0: p=" << prime
                              << " d=" << d << '\n';
                    success = false;
                    continue;
                }

                std::cout << "DET " << prime << ' ' << d << ' '
                          << determinant << '\n';

                std::vector<std::pair<int, int>> keys =
                    {{1, 0}, {1, 1}, {3, 1}, {(1 << d) - 1, 1}};
                std::sort(keys.begin(), keys.end());
                keys.erase(std::unique(keys.begin(), keys.end()), keys.end());

                for (const auto& [q, mu] : keys) {
                    const Result r = computeKey(g, F, G, q, mu);

                    if (q == 1 && mu == 0 &&
                        (r.classical != 0 || r.total != 0))
                        throw std::runtime_error("pure-gradient control failed");

                    if (d == 2 && mu == 1 && (q == 1 || q == 3)) {
                        // B_face(4)=-13/32 and the summed squared coarse
                        // curl is 16.
                        const int face =
                            F.mul(F.norm(-13), F.inv(32));
                        const int expected = F.mul(face, 16);
                        if (r.classical != 4 || r.total != expected)
                            throw std::runtime_error("disk control failed");
                    }

                    std::cout << "HESS " << prime << ' ' << d << ' '
                              << q << ' ' << mu << ' '
                              << r.classical << ' '
                              << r.longitudinal << ' '
                              << r.transverse << ' '
                              << r.phase << ' '
                              << r.total << '\n';
                }
            }
        }
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << '\n';
        return 1;
    }
    return success ? 0 : 1;
}
