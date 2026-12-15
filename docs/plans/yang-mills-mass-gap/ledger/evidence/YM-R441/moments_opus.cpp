// ym_r441_quat_reader.cpp -- YM-R441 independent exact reader (C++17, single file).
//
// Computes C^(k)_{ij} = <f_i, M^k f_j>, k = 0,1,2, on the retained j in {0,1/2} gauge-invariant
// basis of the (1,1,2) two-site SU(2) graph, with M = (1/2) sum_p Tr U_p over the six indexed faces.
//
// Conventions (registered design):
//   links 0..5 = X0,Y0,Z0,X1,Y1,Z1; X_i,Y_i are self-loops at site i; Z_i : i -> 1-i.
//   A selected link contributes (U_e eps)_{a b}, a at its tail slot, b at its head slot, with
//   eps_{01} = 1, eps_{10} = -1. At each site the slots are ordered by link index, tail before head.
//   Each noncrossing perfect pairing of the slots is contracted with eps oriented from the earlier
//   slot to the later one. Pairings are listed in lexicographic order of their ascending pair lists.
//   Basis order: sector e_x + 2 e_y + 4 e_z, then increasing support mask, then site-0 pairing
//   (major) and site-1 pairing (minor). e_x, e_y = XOR of loop selections; e_z = selection of Z1.
//   Words (site-major): [X_i,Y_i], X_i Z_i X_{1-i}^{-1} Z_i^{-1}, Y_i Z_i Y_{1-i}^{-1} Z_i^{-1}.
//
// Independent route (this is NOT the epsilon-projector cycle algorithm):
//   * U = q0 I + q1 (i s1) + q2 (i s2) + q3 (i s3) is a 2x2 matrix of linear forms in the four real
//     quaternion coordinates. U^{-1} = U^dagger, U eps and conj(U eps) come from 2x2 algebra.
//   * The Haar expectation of a product of linear forms on one link is expanded into monomials and
//     integrated with E prod q_mu^{2 b_mu} = prod (2 b_mu - 1)!! / (4*6*...*(2 + 2 sum b)), scaled by
//     192. The result is an exact integer for degree <= 6; this is checked and never rounded.
//   * Binary wires: one per bond of every trace, and one per basis epsilon. An epsilon wire takes
//     value w at the earlier slot and 1-w at the later slot, with factor (-1)^w on the occurrence at
//     the earlier slot.
//   * Each link gets one exact tensor, scaled by 192 even when inactive. A wire with both ends on the
//     same link is summed locally. The other wires are contracted by greedy exact variable
//     elimination in __int128 Gaussian integers, after an a-priori magnitude bound check.
//   * value = Re(sum over ordered word sequences) / (192^6 * 2^k). The imaginary part must vanish
//     exactly.
//
// Command line:
//   --pilot        (default) eight rank rows plus the pilot entries:
//                  for k = 0,1,2: (sector 0: 0,0), (sector 1: 0,0), (0,1), (1,1)
//                  = vacuum diagonal, chi(X0) and chi(X1) diagonals, and their off-diagonal.
//   --full         eight rank rows plus every upper-triangle entry for k = 0,1,2.
//   --missing-z    mutant: link Z1 and its two indexed faces X1 Z1 X0^-1 Z1^-1 and Y1 Z1 Y0^-1 Z1^-1
//                  are removed, and no basis vector selects Z1. Registered: rank 25, and the k=1
//                  x-loop off-diagonal is 1/4.
//   --wrong-seam   mutant: e_z := sel(Z0) XOR sel(Z1) (both z bonds marked as the seam). The graph and
//                  M are unchanged, all 125 states fall into sectors 0..3, and the z sectors are empty.
//                  A mutant flag on its own selects the pilot; add --full for complete mutant matrices.
//                  In both mutants the pilot positions still hold the vacuum and chi(X0), chi(X1); this
//                  is asserted at run time.
//   --control      exact contraction control: every pilot entry is recomputed by brute-force
//                  enumeration of all wire values (no elimination) and compared exactly (stderr).
// Output (stdout): eight rows "rank S N" (N = number of basis vectors of sector S), then rows
//   "entry K S ROW COL VALUE" ordered by K, S, ROW, COL with ROW <= COL. VALUE is a reduced fraction
//   "p/q" with q > 1, or an integer "p".
// Diagnostics go to stderr only. Exit codes: 0 ok; 1 usage; 2 fatal (self-test, overflow guard,
//   nonreal value); 3 an exact internal control failed; 4 a registered prediction did not match.

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {

typedef __int128 i128;
typedef unsigned __int128 u128;

[[noreturn]] void die(const char* msg) {
  std::fflush(stdout);
  std::fprintf(stderr, "FATAL %s\n", msg);
  std::exit(2);
}

i128 addC(i128 a, i128 b) {
  i128 r;
  if (__builtin_add_overflow(a, b, &r)) die("int128 overflow (add)");
  return r;
}
i128 subC(i128 a, i128 b) {
  i128 r;
  if (__builtin_sub_overflow(a, b, &r)) die("int128 overflow (sub)");
  return r;
}
i128 mulC(i128 a, i128 b) {
  i128 r;
  if (__builtin_mul_overflow(a, b, &r)) die("int128 overflow (mul)");
  return r;
}
i128 absI(i128 a) { return a < 0 ? -a : a; }

std::string str128(i128 v) {
  if (v == 0) return "0";
  const bool neg = v < 0;
  u128 u = neg ? (u128(0) - u128(v)) : u128(v);
  std::string s;
  while (u != 0) {
    s.push_back(char('0' + int(u % 10)));
    u /= 10;
  }
  if (neg) s.push_back('-');
  std::reverse(s.begin(), s.end());
  return s;
}

i128 gcd128(i128 a, i128 b) {
  a = absI(a);
  b = absI(b);
  while (b != 0) {
    const i128 t = a % b;
    a = b;
    b = t;
  }
  return a;
}

// ------------------------------------------------------------------ Gaussian integers
struct Cx {
  i128 re, im;
};
inline Cx cxMul(const Cx& a, const Cx& b) {  // unchecked; used only after the a-priori bound
  return Cx{a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
}
Cx cxMulChk(const Cx& a, const Cx& b) {
  return Cx{subC(mulC(a.re, b.re), mulC(a.im, b.im)), addC(mulC(a.re, b.im), mulC(a.im, b.re))};
}
Cx cxAddChk(const Cx& a, const Cx& b) { return Cx{addC(a.re, b.re), addC(a.im, b.im)}; }
bool cxEq(const Cx& a, const Cx& b) { return a.re == b.re && a.im == b.im; }

struct G {
  long long re, im;
};
G gmul(G a, G b) { return G{a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re}; }
G gadd(G a, G b) { return G{a.re + b.re, a.im + b.im}; }
G gconj(G a) { return G{a.re, -a.im}; }
bool gnz(G a) { return a.re != 0 || a.im != 0; }

// ------------------------------------------------------------------ quaternion linear forms
struct LF {
  G c[4];  // sum_mu c[mu] q_mu
};
LF lfZero() {
  LF f;
  for (auto& x : f.c) x = G{0, 0};
  return f;
}
LF lfAdd(const LF& a, const LF& b) {
  LF r;
  for (int m = 0; m < 4; ++m) r.c[m] = gadd(a.c[m], b.c[m]);
  return r;
}
LF lfScale(const LF& a, G s) {
  LF r;
  for (int m = 0; m < 4; ++m) r.c[m] = gmul(a.c[m], s);
  return r;
}
LF lfConj(const LF& a) {
  LF r;
  for (int m = 0; m < 4; ++m) r.c[m] = gconj(a.c[m]);
  return r;
}

enum { T_U = 0, T_UINV = 1, T_UEPS = 2, T_CUEPS = 3 };
LF FORM[16];
int formId(int type, int r, int c) { return type * 4 + r * 2 + c; }

void buildForms() {
  const G I2[2][2] = {{G{1, 0}, G{0, 0}}, {G{0, 0}, G{1, 0}}};
  const G SIG[3][2][2] = {{{G{0, 0}, G{1, 0}}, {G{1, 0}, G{0, 0}}},
                          {{G{0, 0}, G{0, -1}}, {G{0, 1}, G{0, 0}}},
                          {{G{1, 0}, G{0, 0}}, {G{0, 0}, G{-1, 0}}}};
  const G EPS[2][2] = {{G{0, 0}, G{1, 0}}, {G{-1, 0}, G{0, 0}}};
  const G IU{0, 1};
  LF U[2][2], Ui[2][2], Ue[2][2], Ce[2][2];
  for (int a = 0; a < 2; ++a)
    for (int b = 0; b < 2; ++b) {
      U[a][b] = lfZero();
      U[a][b].c[0] = I2[a][b];
      for (int k = 0; k < 3; ++k) U[a][b].c[k + 1] = gmul(IU, SIG[k][a][b]);
    }
  for (int a = 0; a < 2; ++a)
    for (int b = 0; b < 2; ++b) Ui[a][b] = lfConj(U[b][a]);  // U^{-1} = U^dagger on |q| = 1
  for (int a = 0; a < 2; ++a)
    for (int b = 0; b < 2; ++b) {
      Ue[a][b] = lfZero();
      for (int c = 0; c < 2; ++c) Ue[a][b] = lfAdd(Ue[a][b], lfScale(U[a][c], EPS[c][b]));
      Ce[a][b] = lfConj(Ue[a][b]);
    }
  for (int a = 0; a < 2; ++a)
    for (int b = 0; b < 2; ++b) {
      FORM[formId(T_U, a, b)] = U[a][b];
      FORM[formId(T_UINV, a, b)] = Ui[a][b];
      FORM[formId(T_UEPS, a, b)] = Ue[a][b];
      FORM[formId(T_CUEPS, a, b)] = Ce[a][b];
    }
}

// ------------------------------------------------------------------ Haar moments on S^3, scale 192
long long oddDoubleFactorial(int b) {  // (2b-1)!!
  long long r = 1;
  for (int k = 2 * b - 1; k > 1; k -= 2) r *= k;
  return r;
}

i128 moment192(const int ex[4]) {
  int B = 0;
  i128 num = 192;
  for (int m = 0; m < 4; ++m) {
    if (ex[m] & 1) return 0;
    B += ex[m] / 2;
    num *= oddDoubleFactorial(ex[m] / 2);
  }
  i128 den = 1;
  for (int t = 1; t <= B; ++t) den *= (2 + 2 * t);
  if (num % den != 0) die("Haar moment not integral at scale 192 (degree > 6?)");
  return num / den;
}

void expandDfs(const int* ids, int n, int k, int ex[4], G coef, Cx& acc) {
  if (k == n) {
    const i128 m = moment192(ex);
    if (m != 0) {
      acc.re += i128(coef.re) * m;
      acc.im += i128(coef.im) * m;
    }
    return;
  }
  const LF& f = FORM[ids[k]];
  for (int mu = 0; mu < 4; ++mu) {
    if (!gnz(f.c[mu])) continue;
    ++ex[mu];
    expandDfs(ids, n, k + 1, ex, gmul(coef, f.c[mu]), acc);
    --ex[mu];
  }
}

std::unordered_map<uint64_t, Cx> g_ecache;

// 192 * E[prod_k FORM[ids[k]]]; sorts ids in place (multiset key).
Cx E192(int* ids, int n) {
  if (n > 8) die("more than eight occurrences on one link");
  for (int i = 1; i < n; ++i) {
    const int v = ids[i];
    int j = i - 1;
    while (j >= 0 && ids[j] > v) {
      ids[j + 1] = ids[j];
      --j;
    }
    ids[j + 1] = v;
  }
  if (n & 1) return Cx{0, 0};
  uint64_t key = uint64_t(n);
  for (int k = 0; k < n; ++k) key |= uint64_t(ids[k] + 1) << (4 + 5 * k);
  auto it = g_ecache.find(key);
  if (it != g_ecache.end()) return it->second;
  Cx acc{0, 0};
  int ex[4] = {0, 0, 0, 0};
  expandDfs(ids, n, 0, ex, G{1, 0}, acc);
  g_ecache.emplace(key, acc);
  return acc;
}

// ------------------------------------------------------------------ geometry and basis
const int NLINK = 6;
const char* LINK_NAME[NLINK] = {"X0", "Y0", "Z0", "X1", "Y1", "Z1"};
int tailSite(int e) { return e / 3; }
int headSite(int e) { return (e % 3 == 2) ? 1 - e / 3 : e / 3; }
int bitOf(int mask, int e) { return (mask >> e) & 1; }

typedef std::vector<std::pair<int, int>> Pairing;

void allMatchings(std::vector<int>& used, Pairing& cur, std::vector<Pairing>& out) {
  int a = -1;
  for (int i = 0; i < int(used.size()); ++i)
    if (!used[i]) {
      a = i;
      break;
    }
  if (a < 0) {
    out.push_back(cur);
    return;
  }
  used[a] = 1;
  for (int b = a + 1; b < int(used.size()); ++b) {
    if (used[b]) continue;
    used[b] = 1;
    cur.push_back({a, b});
    allMatchings(used, cur, out);
    cur.pop_back();
    used[b] = 0;
  }
  used[a] = 0;
}

std::vector<Pairing> nonCrossingPairings(int n) {
  std::vector<Pairing> out;
  if (n % 2 != 0) return out;
  std::vector<int> used(n, 0);
  Pairing cur;
  std::vector<Pairing> all;
  allMatchings(used, cur, all);
  for (auto& p : all) {
    bool ok = true;
    for (size_t i = 0; i < p.size() && ok; ++i)
      for (size_t j = 0; j < p.size() && ok; ++j) {
        if (i == j) continue;
        const int a = p[i].first, b = p[i].second, c = p[j].first, d = p[j].second;
        if (a < c && c < b && b < d) ok = false;
      }
    if (ok) {
      std::sort(p.begin(), p.end());
      out.push_back(p);
    }
  }
  std::sort(out.begin(), out.end());
  return out;
}

struct Occ {
  int link;
  int type;
  int rv, cv;  // wire variables of the row and column index
  bool rf, cf;  // index value is 1 - wire
  bool rs, cs;  // carries the epsilon sign (-1)^wire
};

struct Basis {
  int mask = 0;
  int sector = 0;
  int npairs = 0;
  Pairing p0, p1;
  std::vector<Occ> occ;  // one per selected link, wire ids local to this vector, type unset
};

struct Config {
  bool missingZ = false;
  bool wrongSeam = false;
};

struct SlotRef {
  int var;
  bool flip;
  bool sign;
};

std::vector<std::vector<Basis>> buildBasis(const Config& cf) {
  std::vector<std::vector<Basis>> sec(8);
  for (int mask = 0; mask < 64; ++mask) {
    if (cf.missingZ && bitOf(mask, 5)) continue;
    std::vector<std::pair<int, int>> slots[2];  // (link, end) with end 0 = tail, 1 = head
    for (int e = 0; e < NLINK; ++e) {
      if (!bitOf(mask, e)) continue;
      slots[tailSite(e)].push_back({e, 0});
      slots[headSite(e)].push_back({e, 1});
    }
    const int n0 = int(slots[0].size()), n1 = int(slots[1].size());
    if (n0 % 2 != 0 || n1 % 2 != 0) continue;  // odd incidence: no invariants
    const int ex = bitOf(mask, 0) ^ bitOf(mask, 3);
    const int ey = bitOf(mask, 1) ^ bitOf(mask, 4);
    const int ez = cf.wrongSeam ? (bitOf(mask, 2) ^ bitOf(mask, 5)) : bitOf(mask, 5);
    const int s = ex + 2 * ey + 4 * ez;
    const std::vector<Pairing> P0 = nonCrossingPairings(n0), P1 = nonCrossingPairings(n1);
    for (const auto& p0 : P0)
      for (const auto& p1 : P1) {
        Basis b;
        b.mask = mask;
        b.sector = s;
        b.p0 = p0;
        b.p1 = p1;
        b.npairs = (n0 + n1) / 2;
        std::vector<SlotRef> ref[2];
        ref[0].assign(n0, SlotRef{-1, false, false});
        ref[1].assign(n1, SlotRef{-1, false, false});
        for (size_t j = 0; j < p0.size(); ++j) {
          ref[0][p0[j].first] = SlotRef{int(j), false, true};
          ref[0][p0[j].second] = SlotRef{int(j), true, false};
        }
        for (size_t j = 0; j < p1.size(); ++j) {
          const int v = int(p0.size() + j);
          ref[1][p1[j].first] = SlotRef{v, false, true};
          ref[1][p1[j].second] = SlotRef{v, true, false};
        }
        auto find = [&](int site, int e, int end) -> SlotRef {
          for (size_t k = 0; k < slots[site].size(); ++k)
            if (slots[site][k].first == e && slots[site][k].second == end) return ref[site][k];
          die("slot lookup failed");
        };
        for (int e = 0; e < NLINK; ++e) {
          if (!bitOf(mask, e)) continue;
          const SlotRef t = find(tailSite(e), e, 0), h = find(headSite(e), e, 1);
          if (t.var < 0 || h.var < 0) die("unpaired slot");
          b.occ.push_back(Occ{e, -1, t.var, h.var, t.flip, h.flip, t.sign, h.sign});
        }
        sec[s].push_back(b);
      }
  }
  return sec;
}

typedef std::vector<std::pair<int, bool>> Word;  // (link, inverse)

std::vector<Word> buildWords(const Config& cf) {
  std::vector<Word> w;
  for (int i = 0; i < 2; ++i) {
    const int X = 3 * i, Y = 3 * i + 1, Z = 3 * i + 2, Xo = 3 * (1 - i), Yo = 3 * (1 - i) + 1;
    w.push_back(Word{{X, false}, {Y, false}, {X, true}, {Y, true}});
    if (cf.missingZ && Z == 5) continue;
    w.push_back(Word{{X, false}, {Z, false}, {Xo, true}, {Z, true}});
    w.push_back(Word{{Y, false}, {Z, false}, {Yo, true}, {Z, true}});
  }
  return w;
}

int appendHalf(std::vector<Occ>& out, const Basis& b, int type, int base) {
  for (Occ o : b.occ) {
    o.type = type;
    o.rv += base;
    o.cv += base;
    out.push_back(o);
  }
  return b.npairs;
}

int appendWord(std::vector<Occ>& out, const Word& w, int base) {
  const int L = int(w.size());
  for (int m = 0; m < L; ++m)
    out.push_back(Occ{w[m].first, w[m].second ? T_UINV : T_U, base + m, base + (m + 1) % L, false,
                      false, false, false});
  return L;
}

void checkEndpoints(const std::vector<Occ>& occ, int nv) {
  if (nv > 30) die("too many wires");
  int ep[32] = {0};
  for (const auto& o : occ) {
    if (o.rv < 0 || o.rv >= nv || o.cv < 0 || o.cv >= nv) die("wire id out of range");
    ++ep[o.rv];
    ++ep[o.cv];
  }
  for (int v = 0; v < nv; ++v)
    if (ep[v] != 2) die("wire without exactly two endpoints");
}

// ------------------------------------------------------------------ link tensors and contraction
struct Factor {
  uint32_t mask = 0;  // wires, table index bit k <-> k-th smallest wire in mask
  std::vector<Cx> t;
};

void occIdsAndSign(const std::vector<const Occ*>& lo, const int* val, int* ids, bool& neg) {
  neg = false;
  for (size_t j = 0; j < lo.size(); ++j) {
    const Occ& o = *lo[j];
    const int r = val[o.rv] ^ int(o.rf), c = val[o.cv] ^ int(o.cf);
    ids[j] = formId(o.type, r, c);
    if (o.rs && val[o.rv]) neg = !neg;
    if (o.cs && val[o.cv]) neg = !neg;
  }
}

// Returns false if the whole tensor vanishes.
bool buildLink(const std::vector<const Occ*>& lo, Factor& F, double& log2max) {
  int cnt[32] = {0};
  for (const Occ* o : lo) {
    ++cnt[o->rv];
    ++cnt[o->cv];
  }
  std::vector<int> ext, loc;
  for (int v = 0; v < 32; ++v) {
    if (cnt[v] == 1) ext.push_back(v);
    else if (cnt[v] == 2) loc.push_back(v);
    else if (cnt[v] > 2) die("wire with more than two endpoints");
  }
  if (ext.size() + loc.size() > 16) die("link tensor too large");
  if (lo.size() > 8) die("too many occurrences on a link");
  F.mask = 0;
  for (int v : ext) F.mask |= 1u << v;
  const size_t nX = size_t(1) << ext.size(), nL = size_t(1) << loc.size();
  F.t.assign(nX, Cx{0, 0});
  int val[32] = {0};
  int ids[8];
  i128 maxAbs = 0;
  for (size_t x = 0; x < nX; ++x) {
    for (size_t k = 0; k < ext.size(); ++k) val[ext[k]] = int((x >> k) & 1u);
    Cx acc{0, 0};
    for (size_t l = 0; l < nL; ++l) {
      for (size_t k = 0; k < loc.size(); ++k) val[loc[k]] = int((l >> k) & 1u);
      bool neg;
      occIdsAndSign(lo, val, ids, neg);
      const Cx e = E192(ids, int(lo.size()));
      if (neg) {
        acc.re -= e.re;
        acc.im -= e.im;
      } else {
        acc.re += e.re;
        acc.im += e.im;
      }
    }
    F.t[x] = acc;
    const i128 a = absI(acc.re) + absI(acc.im);
    if (a > maxAbs) maxAbs = a;
  }
  if (maxAbs == 0) return false;
  log2max = std::log2(double(maxAbs));
  return true;
}

Cx contract(std::vector<Factor> fs) {
  Cx scalar{1, 0};
  for (;;) {
    std::vector<Factor> rest;
    rest.reserve(fs.size());
    for (auto& f : fs) {
      if (f.mask == 0) scalar = cxMul(scalar, f.t[0]);
      else rest.push_back(std::move(f));
    }
    fs.swap(rest);
    if (fs.empty()) return scalar;
    uint32_t live = 0;
    for (const auto& f : fs) live |= f.mask;
    int bestV = -1, bestC = 1 << 30;
    for (int v = 0; v < 32; ++v) {
      if (!((live >> v) & 1u)) continue;
      uint32_t u = 0;
      for (const auto& f : fs)
        if ((f.mask >> v) & 1u) u |= f.mask;
      const int c = __builtin_popcount(u);
      if (c < bestC) {
        bestC = c;
        bestV = v;
      }
    }
    std::vector<size_t> grp;
    uint32_t U = 0, O = 0;
    for (size_t i = 0; i < fs.size(); ++i) {
      if ((fs[i].mask >> bestV) & 1u) {
        grp.push_back(i);
        U |= fs[i].mask;
      } else {
        O |= fs[i].mask;
      }
    }
    const uint32_t R = U & O, E = U & ~O;
    std::vector<int> rv, ev;
    for (int v = 0; v < 32; ++v) {
      if ((R >> v) & 1u) rv.push_back(v);
      if ((E >> v) & 1u) ev.push_back(v);
    }
    if (rv.size() + ev.size() > 24) die("contraction intermediate too large");
    const size_t nR = size_t(1) << rv.size(), nE = size_t(1) << ev.size();
    const size_t ng = grp.size();
    std::vector<std::vector<uint32_t>> iR(ng), iE(ng);
    for (size_t g = 0; g < ng; ++g) {
      const uint32_t fm = fs[grp[g]].mask;
      auto w = [fm](int v) -> uint32_t {
        return ((fm >> v) & 1u) ? (1u << __builtin_popcount(fm & ((1u << v) - 1u))) : 0u;
      };
      std::vector<uint32_t> wR(rv.size()), wE(ev.size());
      for (size_t k = 0; k < rv.size(); ++k) wR[k] = w(rv[k]);
      for (size_t k = 0; k < ev.size(); ++k) wE[k] = w(ev[k]);
      iR[g].assign(nR, 0u);
      iE[g].assign(nE, 0u);
      for (size_t r = 1; r < nR; ++r) iR[g][r] = iR[g][r & (r - 1)] + wR[__builtin_ctzll(r)];
      for (size_t e = 1; e < nE; ++e) iE[g][e] = iE[g][e & (e - 1)] + wE[__builtin_ctzll(e)];
    }
    Factor nf;
    nf.mask = R;
    nf.t.assign(nR, Cx{0, 0});
    for (size_t r = 0; r < nR; ++r) {
      Cx acc{0, 0};
      for (size_t e = 0; e < nE; ++e) {
        Cx p = fs[grp[0]].t[iR[0][r] + iE[0][e]];
        if (p.re == 0 && p.im == 0) continue;
        for (size_t g = 1; g < ng; ++g) p = cxMul(p, fs[grp[g]].t[iR[g][r] + iE[g][e]]);
        acc.re += p.re;
        acc.im += p.im;
      }
      nf.t[r] = acc;
    }
    std::vector<Factor> next;
    size_t gp = 0;
    for (size_t i = 0; i < fs.size(); ++i) {
      if (gp < ng && grp[gp] == i) {
        ++gp;
        continue;
      }
      next.push_back(std::move(fs[i]));
    }
    next.push_back(std::move(nf));
    fs.swap(next);
  }
}

// Exact network value scaled by 192^6.
Cx evalTerm(const std::vector<Occ>& occ, int nv) {
  int cnt[NLINK] = {0};
  for (const auto& o : occ) ++cnt[o.link];
  for (int e = 0; e < NLINK; ++e)
    if (cnt[e] & 1) return Cx{0, 0};  // odd Haar degree on a link vanishes (center -1)
  checkEndpoints(occ, nv);
  std::vector<Factor> fs;
  double logB = double(nv) + 1.0;
  for (int e = 0; e < NLINK; ++e) {
    Factor F;
    if (cnt[e] == 0) {
      F.mask = 0;
      F.t.assign(1, Cx{192, 0});
      logB += std::log2(192.0);
    } else {
      std::vector<const Occ*> lo;
      for (const auto& o : occ)
        if (o.link == e) lo.push_back(&o);
      double lm = 0;
      if (!buildLink(lo, F, lm)) return Cx{0, 0};
      logB += lm;
    }
    fs.push_back(std::move(F));
  }
  if (logB > 118.0) die("a-priori int128 magnitude bound exceeded");
  return contract(std::move(fs));
}

// Control path: brute-force enumeration of every wire value, no elimination, checked arithmetic.
Cx evalBrute(const std::vector<Occ>& occ, int nv) {
  checkEndpoints(occ, nv);
  if (nv > 22) die("brute-force control too large");
  std::vector<const Occ*> by[NLINK];
  for (const auto& o : occ) by[o.link].push_back(&o);
  Cx tot{0, 0};
  int val[32] = {0};
  int ids[8];
  for (uint32_t g = 0; g < (1u << nv); ++g) {
    for (int v = 0; v < nv; ++v) val[v] = int((g >> v) & 1u);
    Cx prod{1, 0};
    for (int e = 0; e < NLINK; ++e) {
      if (by[e].empty()) {
        prod = cxMulChk(prod, Cx{192, 0});
        continue;
      }
      if (by[e].size() > 8) die("too many occurrences on a link");
      bool neg;
      occIdsAndSign(by[e], val, ids, neg);
      Cx v = E192(ids, int(by[e].size()));
      if (neg) v = Cx{-v.re, -v.im};
      prod = cxMulChk(prod, v);
      if (prod.re == 0 && prod.im == 0) break;
    }
    tot = cxAddChk(tot, prod);
  }
  return tot;
}

Cx entryRaw(int k, const Basis& bi, const Basis& bj, const std::vector<Word>& words, bool brute) {
  std::vector<std::vector<int>> seqs;
  if (k == 0) {
    seqs.push_back({});
  } else if (k == 1) {
    for (size_t p = 0; p < words.size(); ++p) seqs.push_back({int(p)});
  } else {
    for (size_t p = 0; p < words.size(); ++p)
      for (size_t q = 0; q < words.size(); ++q) seqs.push_back({int(p), int(q)});
  }
  Cx sum{0, 0};
  std::vector<Occ> occ;
  for (const auto& sq : seqs) {
    occ.clear();
    int nv = 0;
    const int nb = appendHalf(occ, bi, T_CUEPS, nv);  // bra: conj(U eps)
    nv += nb;
    const int nk = appendHalf(occ, bj, T_UEPS, nv);  // ket: U eps
    nv += nk;
    for (int p : sq) {
      const int nw = appendWord(occ, words[p], nv);
      nv += nw;
    }
    sum = cxAddChk(sum, brute ? evalBrute(occ, nv) : evalTerm(occ, nv));
  }
  return sum;
}

// ------------------------------------------------------------------ rationals
i128 scale6() {
  i128 s = 1;
  for (int i = 0; i < 6; ++i) s *= 192;
  return s;
}

struct Q {
  i128 n, d;
};
Q makeQ(i128 n, i128 d) {
  if (d <= 0) die("nonpositive denominator");
  const i128 g = gcd128(n, d);
  if (g == 0) return Q{0, 1};
  return Q{n / g, d / g};
}
std::string qstr(const Q& q) { return q.d == 1 ? str128(q.n) : str128(q.n) + "/" + str128(q.d); }
Q toQ(const Cx& raw, int k) {
  if (raw.im != 0) die("nonzero imaginary part (real-valuedness control failed)");
  return makeQ(raw.re, scale6() << k);
}

// ------------------------------------------------------------------ self-tests
void selfTestForms() {
  for (int order = 0; order < 2; ++order) {
    const int A = order == 0 ? T_U : T_UINV, B = order == 0 ? T_UINV : T_U;
    for (int a = 0; a < 2; ++a)
      for (int b = 0; b < 2; ++b) {
        G S[4][4];
        for (auto& row : S)
          for (auto& x : row) x = G{0, 0};
        for (int c = 0; c < 2; ++c) {
          const LF& x = FORM[formId(A, a, c)];
          const LF& y = FORM[formId(B, c, b)];
          for (int m = 0; m < 4; ++m)
            for (int n = 0; n < 4; ++n) {
              const int lo = std::min(m, n), hi = std::max(m, n);
              S[lo][hi] = gadd(S[lo][hi], gmul(x.c[m], y.c[n]));
            }
        }
        for (int m = 0; m < 4; ++m)
          for (int n = m; n < 4; ++n) {
            const long long want = (a == b && m == n) ? 1 : 0;
            if (S[m][n].re != want || S[m][n].im != 0) die("self-test: U U^{-1} != |q|^2 I");
          }
      }
  }
  for (int a = 0; a < 2; ++a)
    for (int b = 0; b < 2; ++b)
      for (int c = 0; c < 2; ++c)
        for (int d = 0; d < 2; ++d) {
          int ids[2] = {formId(T_U, a, b), formId(T_UINV, c, d)};
          Cx e = E192(ids, 2);
          if (!cxEq(e, Cx{(a == d && b == c) ? 96 : 0, 0})) die("self-test: E[U U^{-1}] orthogonality");
          int ids2[2] = {formId(T_UEPS, a, b), formId(T_CUEPS, c, d)};
          e = E192(ids2, 2);
          if (!cxEq(e, Cx{(a == c && b == d) ? 96 : 0, 0})) die("self-test: E[Ueps conj(Ueps)]");
        }
  const long long catalan[4] = {1, 1, 2, 5};
  for (int n = 0; n <= 3; ++n) {
    Cx sum{0, 0};
    const int deg = 2 * n;
    for (uint32_t m = 0; m < (1u << deg); ++m) {
      int ids[8];
      for (int k = 0; k < deg; ++k) {
        const int a = int((m >> k) & 1u);
        ids[k] = formId(T_U, a, a);
      }
      sum = cxAddChk(sum, E192(ids, deg));
    }
    if (!cxEq(sum, Cx{i128(192) * catalan[n], 0})) die("self-test: E (Tr U)^{2n} != Catalan(n)");
  }
}

const Basis* findByMask(const std::vector<std::vector<Basis>>& sec, int mask) {
  const Basis* f = nullptr;
  for (const auto& s : sec)
    for (const auto& b : s)
      if (b.mask == mask) {
        if (f) die("self-test: support expected to carry one vector");
        f = &b;
      }
  return f;
}

void selfTestChiSigns(const std::vector<std::vector<Basis>>& sec) {
  const Basis* vac = findByMask(sec, 0);
  if (!vac) die("self-test: vacuum missing");
  const int loops[4] = {0, 1, 3, 4};
  for (int L : loops) {
    const Basis* f = findByMask(sec, 1 << L);
    if (!f) die("self-test: single-loop vector missing");
    for (int dir = 0; dir < 2; ++dir) {
      std::vector<Occ> occ;
      int nv = 0;
      const Basis& bra = dir == 0 ? *vac : *f;
      const Basis& ket = dir == 0 ? *f : *vac;
      const int nb = appendHalf(occ, bra, T_CUEPS, nv);
      nv += nb;
      const int nk = appendHalf(occ, ket, T_UEPS, nv);
      nv += nk;
      // <1, Tr(L^{-1}) f_L> and <f_L, Tr(L) 1> both equal +1 iff f_L = +Tr U_L.
      const int nw = appendWord(occ, Word{{L, dir == 0}}, nv);
      nv += nw;
      const Cx a = evalTerm(occ, nv), b = evalBrute(occ, nv);
      if (!cxEq(a, Cx{scale6(), 0}) || !cxEq(b, Cx{scale6(), 0}))
        die("self-test: single-site chi basis sign is not +Tr U");
    }
  }
}

// ------------------------------------------------------------------ advisory long double checks
long double minEigen(std::vector<long double> a, int n) {
  if (n == 0) return 0;
  for (int sweep = 0; sweep < 200; ++sweep) {
    long double off = 0;
    for (int p = 0; p < n; ++p)
      for (int q = p + 1; q < n; ++q) off += a[p * n + q] * a[p * n + q];
    if (off < 1e-40L) break;
    for (int p = 0; p < n; ++p)
      for (int q = p + 1; q < n; ++q) {
        const long double apq = a[p * n + q];
        if (fabsl(apq) < 1e-300L) continue;
        const long double theta = (a[q * n + q] - a[p * n + p]) / (2 * apq);
        const long double t = (theta >= 0 ? 1.0L : -1.0L) / (fabsl(theta) + sqrtl(theta * theta + 1));
        const long double c = 1 / sqrtl(t * t + 1), s = t * c;
        for (int k = 0; k < n; ++k) {
          const long double akp = a[k * n + p], akq = a[k * n + q];
          a[k * n + p] = c * akp - s * akq;
          a[k * n + q] = s * akp + c * akq;
        }
        for (int k = 0; k < n; ++k) {
          const long double apk = a[p * n + k], aqk = a[q * n + k];
          a[p * n + k] = c * apk - s * aqk;
          a[q * n + k] = s * apk + c * aqk;
        }
      }
  }
  long double m = a[0];
  for (int i = 1; i < n; ++i) m = std::min(m, a[i * n + i]);
  return m;
}

bool solveLD(std::vector<long double> A, std::vector<long double> B, int n, std::vector<long double>& X) {
  for (int col = 0; col < n; ++col) {
    int piv = col;
    for (int r = col + 1; r < n; ++r)
      if (fabsl(A[r * n + col]) > fabsl(A[piv * n + col])) piv = r;
    if (fabsl(A[piv * n + col]) < 1e-30L) return false;
    if (piv != col)
      for (int k = 0; k < n; ++k) {
        std::swap(A[piv * n + k], A[col * n + k]);
        std::swap(B[piv * n + k], B[col * n + k]);
      }
    for (int r = 0; r < n; ++r) {
      if (r == col) continue;
      const long double f = A[r * n + col] / A[col * n + col];
      if (f == 0) continue;
      for (int k = 0; k < n; ++k) {
        A[r * n + k] -= f * A[col * n + k];
        B[r * n + k] -= f * B[col * n + k];
      }
    }
  }
  X.assign(size_t(n) * n, 0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j) X[i * n + j] = B[i * n + j] / A[i * n + i];
  return true;
}

void usage() {
  std::fprintf(stderr,
               "usage: ym_r441_quat_reader [--pilot | --full] [--missing-z | --wrong-seam] [--control]\n");
}

int run(int argc, char** argv) {
  bool pilot = false, full = false, control = false;
  Config cf;
  for (int a = 1; a < argc; ++a) {
    const std::string s = argv[a];
    if (s == "--pilot") pilot = true;
    else if (s == "--full") full = true;
    else if (s == "--missing-z") cf.missingZ = true;
    else if (s == "--wrong-seam") cf.wrongSeam = true;
    else if (s == "--control") control = true;
    else {
      usage();
      return 1;
    }
  }
  if ((pilot && full) || (cf.missingZ && cf.wrongSeam)) {
    usage();
    return 1;
  }
  if (!full) pilot = true;
  const auto t0 = std::chrono::steady_clock::now();
  auto elapsed = [&]() {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  };
  std::fprintf(stderr, "MODE %s%s%s\n", full ? "full" : "pilot",
               cf.missingZ ? " missing-z" : (cf.wrongSeam ? " wrong-seam" : ""), control ? " control" : "");

  buildForms();
  selfTestForms();
  const std::vector<std::vector<Basis>> sec = buildBasis(cf);
  const std::vector<Word> words = buildWords(cf);
  selfTestChiSigns(sec);
  std::fprintf(stderr, "CHECK selftest ok (forms, Haar moments, chi signs)\n");

  // Pilot positions: vacuum, chi(X0), chi(X1).
  if (sec[0].empty() || sec[0][0].mask != 0) die("pilot: sector 0 index 0 is not the vacuum");
  if (sec[1].size() < 2 || sec[1][0].mask != (1 << 0) || sec[1][1].mask != (1 << 3))
    die("pilot: sector 1 indices 0,1 are not chi(X0), chi(X1)");

  // Registered predictions (stderr comparison only).
  std::vector<long long> rankPred;
  std::map<std::array<int, 4>, std::string> pred;
  pred[{0, 0, 0, 0}] = "1";
  pred[{0, 1, 0, 0}] = "1";
  pred[{0, 1, 0, 1}] = "0";
  pred[{0, 1, 1, 1}] = "1";
  if (cf.missingZ) {
    rankPred = {7, 6, 6, 6, 0, 0, 0, 0};
    pred[{1, 1, 0, 1}] = "1/4";
  } else if (cf.wrongSeam) {
    rankPred = {41, 30, 30, 24, 0, 0, 0, 0};
  } else {
    rankPred = {7, 6, 6, 6, 34, 24, 24, 18};
    pred[{1, 0, 0, 0}] = "1/2";
    pred[{1, 1, 0, 0}] = "3/4";
    pred[{1, 1, 0, 1}] = "1/2";
    pred[{1, 1, 1, 1}] = "3/4";
    pred[{2, 0, 0, 0}] = "49/24";
    pred[{2, 1, 0, 1}] = "1";
  }

  int controlFails = 0, predFails = 0;
  for (int s = 0; s < 8; ++s) {
    std::printf("rank %d %zu\n", s, sec[s].size());
    if (static_cast<long long>(sec[s].size()) != rankPred[s]) {
      ++predFails;
      std::fprintf(stderr, "CHECK pred rank S=%d got %zu want %lld MISMATCH\n", s, sec[s].size(), rankPred[s]);
    }
  }
  std::fflush(stdout);

  std::vector<std::array<int, 4>> todo;
  if (pilot) {
    for (int k = 0; k <= 2; ++k) {
      todo.push_back({k, 0, 0, 0});
      todo.push_back({k, 1, 0, 0});
      todo.push_back({k, 1, 0, 1});
      todo.push_back({k, 1, 1, 1});
    }
  } else {
    for (int k = 0; k <= 2; ++k)
      for (int s = 0; s < 8; ++s)
        for (int i = 0; i < int(sec[s].size()); ++i)
          for (int j = i; j < int(sec[s].size()); ++j) todo.push_back({k, s, i, j});
  }

  std::vector<std::vector<std::vector<long double>>> vals(3, std::vector<std::vector<long double>>(8));
  if (full)
    for (int k = 0; k <= 2; ++k)
      for (int s = 0; s < 8; ++s) vals[k][s].assign(sec[s].size() * sec[s].size(), 0);

  int lastK = -1, lastS = -1;
  for (const auto& p : todo) {
    const int k = p[0], s = p[1], i = p[2], j = p[3];
    if (k != lastK || s != lastS) {
      std::fflush(stdout);
      std::fprintf(stderr, "PROGRESS k=%d sector=%d n=%zu t=%.1fs\n", k, s, sec[s].size(), elapsed());
      lastK = k;
      lastS = s;
    }
    const Basis& bi = sec[s][i];
    const Basis& bj = sec[s][j];
    const Q q = toQ(entryRaw(k, bi, bj, words, false), k);
    std::printf("entry %d %d %d %d %s\n", k, s, i, j, qstr(q).c_str());

    // exact internal controls
    if (k == 0 && i == j && !(q.n == 1 && q.d == 1)) {
      ++controlFails;
      std::fprintf(stderr, "CHECK gram-diagonal S=%d %d value %s FAIL\n", s, i, qstr(q).c_str());
    }
    if (k == 0 && bi.mask != bj.mask && q.n != 0) {
      ++controlFails;
      std::fprintf(stderr, "CHECK gram-cross-support S=%d %d %d value %s FAIL\n", s, i, j, qstr(q).c_str());
    }
    i128 bound = 1;
    for (int t = 0; t < k; ++t) bound *= 6;
    if (absI(q.n) > bound * q.d) {
      ++controlFails;
      std::fprintf(stderr, "CHECK bound-6^k k=%d S=%d %d %d value %s FAIL\n", k, s, i, j, qstr(q).c_str());
    }
    auto it = pred.find(p);
    if (it != pred.end()) {
      const bool ok = qstr(q) == it->second;
      if (!ok) ++predFails;
      std::fprintf(stderr, "CHECK pred k=%d S=%d %d %d got %s want %s %s\n", k, s, i, j, qstr(q).c_str(),
                   it->second.c_str(), ok ? "ok" : "MISMATCH");
    }
    if (full) {
      const int n = int(sec[s].size());
      const long double v = static_cast<long double>(q.n) / static_cast<long double>(q.d);
      vals[k][s][i * n + j] = v;
      vals[k][s][j * n + i] = v;
    }
  }
  std::fflush(stdout);

  if (control) {
    const int pos[4][3] = {{0, 0, 0}, {1, 0, 0}, {1, 0, 1}, {1, 1, 1}};
    for (int k = 0; k <= 2; ++k)
      for (const auto& ps : pos) {
        const Basis& bi = sec[ps[0]][ps[1]];
        const Basis& bj = sec[ps[0]][ps[2]];
        const Cx a = entryRaw(k, bi, bj, words, false);
        const Cx b = entryRaw(k, bi, bj, words, true);
        const bool ok = cxEq(a, b);
        if (!ok) ++controlFails;
        std::fprintf(stderr, "CHECK control-bruteforce k=%d S=%d %d %d elim=%s brute=%s %s\n", k, ps[0], ps[1],
                     ps[2], str128(a.re).c_str(), str128(b.re).c_str(), ok ? "ok" : "FAIL");
      }
  }

  if (full) {
    for (int s = 0; s < 8; ++s) {
      const int n = int(sec[s].size());
      if (n == 0) continue;
      const long double e0 = minEigen(vals[0][s], n);
      std::vector<long double> X;
      long double es = 0;
      bool solved = solveLD(vals[0][s], vals[1][s], n, X);
      if (solved) {
        std::vector<long double> S(size_t(n) * n);
        for (int a = 0; a < n; ++a)
          for (int b = 0; b < n; ++b) {
            long double acc = vals[2][s][a * n + b];
            for (int c = 0; c < n; ++c) acc -= vals[1][s][a * n + c] * X[c * n + b];
            S[a * n + b] = acc;
          }
        for (int a = 0; a < n; ++a)
          for (int b = a + 1; b < n; ++b) {
            const long double m = (S[a * n + b] + S[b * n + a]) / 2;
            S[a * n + b] = m;
            S[b * n + a] = m;
          }
        es = minEigen(S, n);
      }
      std::fprintf(stderr,
                   "CHECK advisory(long double, not a gate) S=%d n=%d min_eig_C0=%.6Le min_eig_C2-C1C0^-1C1=%.6Le %s\n",
                   s, n, e0, es, (solved && e0 > 1e-12L && es > -1e-12L) ? "ok" : "ATTENTION");
    }
  }

  std::fprintf(stderr, "SUMMARY entries=%zu control_failures=%d prediction_mismatches=%d moment_cache=%zu t=%.1fs\n",
               todo.size(), controlFails, predFails, g_ecache.size(), elapsed());
  (void)LINK_NAME;
  if (controlFails) return 3;
  if (predFails) return 4;
  return 0;
}

}  // namespace

int main(int argc, char** argv) { return run(argc, argv); }
