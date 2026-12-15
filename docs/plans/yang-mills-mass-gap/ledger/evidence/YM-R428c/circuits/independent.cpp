// Exact blind enumeration of non-backtracking closed walks on periodic
// simple-cubic tori (meet in the middle), with edge-multiset keys.
//
// Build: c++ -std=c++17 -O3 -o circuits circuits.cpp
// Run:   ./circuits keys.bin > rows.txt
//
// stdout: "w", "r" and (n<=8) "k" rows. argv[1]: binary key stream (the only
// file written). stderr: progress.
//
// Method per (L, n), with m = n/2:
//  1. DFS all non-backtracking half-paths of m steps from vertex 0. Each
//     stores its sorted edge ids, endpoint, first/last direction and seam
//     flux. At most 6*5^5 = 18750 paths, so memory is tiny. Full-length open
//     paths are never built.
//  2. Group the half-paths by endpoint. Every ordered pair (A,B) at the same
//     endpoint with A.last != B.last (junction) and A.first != B.first
//     (cyclic seam) is exactly one directed closed walk A followed by
//     reverse(B). Its flux is A.flux ^ B.flux, and its edge multiset is the
//     union of the two edge lists.
//  3. Keys (sorted edge ids, zero padded) go into a buffer. The buffer is
//     sorted and deduplicated whenever it fills, and once more at the end.
//  4. For each unique key compute f (from the key), v, p and d.
//
// Direction codes: 0..5 = axis*2 + (negative?1:0). The reverse of d is d^1.

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <tuple>
#include <unordered_map>
#include <vector>

using Key = std::array<uint16_t, 12>;  // sorted edge ids, zeros after n

[[noreturn]] static void fail(const char* msg) {
  std::fprintf(stderr, "FATAL: %s\n", msg);
  std::exit(1);
}

// ---------------------------------------------------------------- half paths
struct Half {
  uint16_t e[6];   // sorted edge ids
  uint32_t end;    // endpoint vertex
  uint8_t first, last, flux;
};

struct Ctx {
  int L, m;
  uint16_t cur[6];
  std::vector<Half> halves;
};

static inline uint32_t vid(int L, const int* p) {
  return (uint32_t)(p[0] + L * (p[1] + L * p[2]));
}

static void dfs(Ctx& c, int depth, int* pos, int first, int last, int flux) {
  const int L = c.L;
  if (depth == c.m) {
    Half h;
    for (int i = 0; i < 6; i++) h.e[i] = 0;
    for (int i = 0; i < c.m; i++) h.e[i] = c.cur[i];
    std::sort(h.e, h.e + c.m);
    h.end = vid(L, pos);
    h.first = (uint8_t)first;
    h.last = (uint8_t)last;
    h.flux = (uint8_t)flux;
    c.halves.push_back(h);
    return;
  }
  const uint32_t v0 = vid(L, pos);
  for (int d = 0; d < 6; d++) {
    if (depth > 0 && d == (last ^ 1)) continue;  // no immediate reversal
    const int axis = d >> 1, neg = d & 1;
    const int old = pos[axis];
    int startc;
    uint32_t edge;
    if (!neg) {
      startc = old;  // link starts here
      edge = 3 * v0 + axis;
      pos[axis] = (old + 1) % L;
    } else {
      pos[axis] = (old + L - 1) % L;
      startc = pos[axis];  // link starts at the new vertex
      edge = 3 * vid(L, pos) + axis;
    }
    const int nf = flux ^ (startc == L - 1 ? (1 << axis) : 0);
    c.cur[depth] = (uint16_t)edge;
    dfs(c, depth + 1, pos, depth == 0 ? d : first, d, nf);
    pos[axis] = old;
  }
}

// ------------------------------------------------------------ key analysis
struct Info {
  int f, v;
  uint64_t p, d;
};

// Local factor: coef x^0 minus coef x^2 of prod_e (x^-i + x^-i+2 + ... + x^i),
// cached by the sorted multiplicity tuple.
static std::unordered_map<uint32_t, int64_t> g_cache;

static int64_t local_factor(const int* mult, int k, uint32_t code) {
  auto it = g_cache.find(code);
  if (it != g_cache.end()) return it->second;
  int S = 0;
  for (int i = 0; i < k; i++) S += mult[i];
  if (S > 30) fail("local degree too large");
  int64_t poly[64] = {0}, nxt[64];
  poly[S] = 1;  // exponent t stored at index t+S
  int cur = 0;  // current max |exponent|
  for (int q = 0; q < k; q++) {
    const int i = mult[q];
    for (int t = 0; t <= 2 * S; t++) nxt[t] = 0;
    for (int t = -cur; t <= cur; t++) {
      const int64_t cf = poly[t + S];
      if (!cf) continue;
      for (int s = -i; s <= i; s += 2) nxt[t + s + S] += cf;
    }
    cur += i;
    for (int t = 0; t <= 2 * S; t++) poly[t] = nxt[t];
  }
  const int64_t c0 = poly[S];
  const int64_t c2 = (S + 2 <= 2 * S) ? poly[S + 2] : 0;
  const int64_t r = c0 - c2;
  g_cache[code] = r;
  return r;
}

static Info analyze(const Key& key, int L, int n) {
  Info in;
  in.f = 0;
  in.p = 0;
  uint32_t dedge[12];
  int dmult[12], nd = 0;
  for (int i = 0; i < n;) {
    int j = i;
    while (j < n && key[j] == key[i]) j++;
    dedge[nd] = key[i];
    dmult[nd] = j - i;
    nd++;
    i = j;
  }
  uint32_t ent[24];
  int ne = 0;
  for (int q = 0; q < nd; q++) {
    const uint32_t e = dedge[q];
    const int i = dmult[q];
    if (i > 15) fail("multiplicity above 15");
    const uint32_t u = e / 3;
    const int axis = (int)(e % 3);
    int pos[3] = {(int)(u % L), (int)((u / L) % L), (int)(u / (L * L))};
    // f: parity of traversals of a positive seam link in this axis.
    if (pos[axis] == L - 1 && (i & 1)) in.f ^= (1 << axis);
    pos[axis] = (pos[axis] + 1) % L;
    const uint32_t w = vid(L, pos);
    ent[ne++] = (u << 8) | (uint32_t)i;
    ent[ne++] = (w << 8) | (uint32_t)i;
    // p = sum 16^(i-1), checked
    const uint64_t term = 1ULL << (4 * (i - 1));
    if (in.p + term < in.p) fail("p overflow");
    in.p += term;
  }
  std::sort(ent, ent + ne);
  uint64_t d = 1;
  int v = 0;
  for (int a = 0; a < ne;) {
    int b = a;
    int mult[8];
    int k = 0;
    uint32_t code = 0;
    while (b < ne && (ent[b] >> 8) == (ent[a] >> 8)) {
      if (k >= 6) fail("vertex degree above 6");
      mult[k] = (int)(ent[b] & 255);
      code |= (uint32_t)mult[k] << (4 * k);
      k++;
      b++;
    }
    v++;
    const int64_t lf = local_factor(mult, k, code);
    if (lf <= 0) fail("non-positive local factor");
    if (d > UINT32_MAX / (uint64_t)lf) fail("d overflow");
    d *= (uint64_t)lf;
    a = b;
  }
  if (d == 0) fail("d not positive");
  in.v = v;
  in.d = d;
  return in;
}

// ------------------------------------------------------------ binary output
static FILE* g_bin = nullptr;
static std::vector<uint8_t> g_obuf;

static void flush_bin(bool force) {
  if (g_obuf.size() >= (1u << 20) || (force && !g_obuf.empty())) {
    if (std::fwrite(g_obuf.data(), 1, g_obuf.size(), g_bin) != g_obuf.size())
      fail("write error on binary file");
    g_obuf.clear();
  }
}

static void write_record(const Key& key, int L, int n, const Info& in) {
  g_obuf.push_back((uint8_t)L);
  g_obuf.push_back((uint8_t)n);
  g_obuf.push_back((uint8_t)in.f);
  g_obuf.push_back((uint8_t)in.v);
  for (int i = 0; i < n; i++) {
    g_obuf.push_back((uint8_t)(key[i] & 255));
    g_obuf.push_back((uint8_t)(key[i] >> 8));
  }
  const uint32_t d = (uint32_t)in.d;
  for (int s = 0; s < 32; s += 8) g_obuf.push_back((uint8_t)(d >> s));
  flush_bin(false);
}

static void compact(std::vector<Key>& v) {
  std::sort(v.begin(), v.end());
  v.erase(std::unique(v.begin(), v.end()), v.end());
}

typedef unsigned long long ull;

int main(int argc, char** argv) {
  if (argc != 2) fail("usage: circuits <binary-output-file>");
  g_bin = std::fopen(argv[1], "wb");
  if (!g_bin) fail("cannot open output file");

  std::vector<Key> buf;  // reused across all cases
  size_t thr = (size_t)1 << 22;
  buf.reserve(thr + 1);

  for (int L = 4; L <= 14; L += 2) {
    if (3 * L * L * L > 65535) fail("edge id exceeds 16 bits");
    for (int n = 4; n <= 12; n += 2) {
      const int m = n / 2;
      std::fprintf(stderr, "L=%d n=%d: half paths\n", L, n);

      // 1. half paths, grouped by endpoint
      Ctx c;
      c.L = L;
      c.m = m;
      int pos[3] = {0, 0, 0};
      dfs(c, 0, pos, 0, 0, 0);
      std::sort(c.halves.begin(), c.halves.end(),
                [](const Half& a, const Half& b) { return a.end < b.end; });
      const std::vector<Half>& H = c.halves;

      // 2. pair half paths at common midpoints
      ull cnt[8] = {0};
      buf.clear();
      for (size_t a = 0; a < H.size();) {
        size_t b = a;
        while (b < H.size() && H[b].end == H[a].end) b++;
        for (size_t i = a; i < b; i++) {
          for (size_t j = a; j < b; j++) {
            const Half& A = H[i];
            const Half& B = H[j];
            if (A.last == B.last || A.first == B.first) continue;
            const int f = A.flux ^ B.flux;
            cnt[f]++;
            Key k;
            k.fill(0);
            int x = 0, y = 0, o = 0;  // merge two sorted lists
            while (x < m && y < m)
              k[o++] = (A.e[x] <= B.e[y]) ? A.e[x++] : B.e[y++];
            while (x < m) k[o++] = A.e[x++];
            while (y < m) k[o++] = B.e[y++];
            buf.push_back(k);
            if (buf.size() >= thr) {
              compact(buf);
              if (buf.size() > thr / 2) {  // mostly unique: grow
                thr *= 2;
                buf.reserve(thr + 1);
              }
            }
          }
        }
        a = b;
      }
      compact(buf);
      std::fprintf(stderr, "L=%d n=%d: %zu unique keys\n", L, n, buf.size());

      // 3. output: w rows
      for (int f = 0; f < 8; f++)
        std::printf("w %d %d %d %llu\n", L, n, f, cnt[f]);

      // 4. aggregate r rows and write binary records
      std::map<std::tuple<int, int, uint64_t>, std::pair<uint64_t, uint64_t>> agg;
      for (const Key& k : buf) {
        const Info in = analyze(k, L, n);
        auto& slot = agg[std::make_tuple(in.f, in.v, in.p)];
        slot.first++;
        if (slot.second + in.d < slot.second) fail("sum_d overflow");
        slot.second += in.d;
        write_record(k, L, n, in);
      }
      for (const auto& kv : agg)
        std::printf("r %d %d %d %d %llu %llu %llu\n", L, n,
                    std::get<0>(kv.first), std::get<1>(kv.first),
                    (ull)std::get<2>(kv.first), (ull)kv.second.first,
                    (ull)kv.second.second);

      // 5. k rows (small n only), lexicographic key order
      if (n <= 8) {
        for (const Key& k : buf) {
          const Info in = analyze(k, L, n);
          std::printf("k %d %d %d %d %llu %llu", L, n, in.f, in.v,
                      (ull)in.p, (ull)in.d);
          for (int i = 0; i < n; i++) std::printf(" %u", (unsigned)k[i]);
          std::printf("\n");
        }
      }
    }
  }
  flush_bin(true);
  if (std::fclose(g_bin) != 0) fail("close error on binary file");
  if (std::fflush(stdout) != 0) fail("stdout flush error");
  return 0;
}
