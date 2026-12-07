// Integrate the triple deduction. Q scales densities and row constants,
// U scales the final integral. All spatial coordinates in value() are in
// units 1/n, except that completion lists are normalised to total M.
#include <algorithm>
#include <array>
#include <cassert>
#include <climits>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <string>
#include <unordered_map>
using namespace std;
using I = __int128_t;
using L = long long;
using V = array<int, 3>;
#include "stopping.inc"
constexpr int M = 4096, P = 6, F = 20;
constexpr int nrow = sizeof(rosser_table) / sizeof(rosser_table[0]);
L weights[nrow][F];
constexpr L Q = 100000000, U = 1000000000000000LL;
constexpr int fac[] = {1, 1, 2, 6, 24, 120, 720, 5040, 40320};
constexpr int N = 288, R = 20, n = N * R * P, a = 136 * R * P, d = n - a,
              g = d - a, u = 44 * R * P, c = 64 * R * P, w = 64 * R * P,
              arity = (a - 1) / g;
static_assert(arity <= 8);
L fit(I x) {
  assert(0 <= x && x <= LLONG_MAX);
  return L(x);
}
L up(I x, I y) {
  assert(x >= 0 && y > 0);
  return fit(x / y + (x % y != 0));
}
I powi(I x, int k) {
  I y = 1;
  while (k--)
    y *= x;
  return y;
}
L logu(L x, L y) {
  if (x <= y)
    return 0;
  assert(y > 0);
  if (x > 2 * y)
    return 69314719 + logu(x, 2 * y);
  L a = up(I(Q) * (x - y), x + y), b = up(I(a) * a, Q);
  L h = up(I(Q) * Q, 15 * (Q - b));
  for (int j = 13; j >= 1; j -= 2)
    h = up(Q, j) + up(I(h) * b, Q);
  return 2 * up(I(a) * h, Q);
}
struct Range {
  int l, h;
};
struct Density {
  int lo[3], hi[3], floorY;
  Range intervals[8], choices[8];
  int count, m;
  L total;
  // The same list of pair tests is used with reflected sums.
  bool allowed(int l, int h) {
    for (int j = 0; j < 3; j++) {
      if (l >= lo[j] && h <= hi[j])
        return false;
      if (M - h >= lo[j] && M - l <= hi[j])
        return false;
    }
    return true;
  }
  // Every completing entry must change some subset type. Track necessary
  // changes simultaneously by a bit mask over the entries of this box.
  bool test() {
    int l[256] = {}, h[256] = {}, mask = (1 << m) - 1, essential = 0;
    for (int z = 1; z <= mask; z++) {
      int j = __builtin_ctz((unsigned)z);
      l[z] = l[z & (z - 1)] + choices[j].l;
      h[z] = h[z & (z - 1)] + choices[j].h;
    }
    for (int z = 0; z <= mask; z++) {
      l[z] = max(l[z], M - h[mask ^ z]);
      h[z] = min(h[z], M - l[mask ^ z]);
      if (!allowed(l[z], h[z]))
        return false;
    }
    for (int z = 0; z <= mask && essential != mask; z++) {
      if (l[z] >= lo[2])
        continue;
      for (int t = mask & ~(z | essential); t; t &= t - 1) {
        int b = t & -t;
        for (int j = 0; j < 3; j++)
          if (l[z] < lo[j] && h[z | b] > hi[j]) {
            essential |= b;
            break;
          }
      }
    }
    return essential == mask;
  }
  L price(int xl, int multiplicity) {
    I volume = 0, denom = 1;
    for (int mask = 0; mask < (1 << m); mask++) {
      int h = M - xl;
      for (int t = mask; t; t &= t - 1) {
        Range r = choices[__builtin_ctz((unsigned)t)];
        h -= r.h - r.l;
      }
      if (h > 0)
        volume +=
            (__builtin_popcount((unsigned)mask) % 2 ? -1 : 1) * powi(h, m - 1);
    }
    assert(volume >= 0);
    int gap = M - xl;
    for (int i = m - 1; i >= 0; i--) {
      int d = min(gap, choices[i].h - choices[i].l);
      denom *= choices[i].l + d;
      gap -= d;
    }
    assert(!gap);
    // Filling from the right minimises the product in this slice.
    return up(volume * M * Q, denom * fac[m - 1] * multiplicity);
  }
  void rec(int t, int start, int xl, int xh, int rep, int multiplicity) {
    if (t == m) {
      if (xl < M && xh > M && test())
        total += price(xl, multiplicity);
      return;
    }
    for (int j = start; j < count; j++) {
      auto y = intervals[j];
      if (xl + (m - t) * y.l >= M)
        break;
      if (xh + y.h + (m - t - 1) * intervals[count - 1].h <= M)
        continue;
      int r = j == start ? rep + 1 : 1;
      choices[t] = y;
      rec(t + 1, j, xl + y.l, xh + y.h, r, multiplicity * r);
    }
  }
  // Cell lower leaf endpoints in units 1/n, cell width P/n.
  // s is a lower endpoint of low total, in the same units.
  L get(V x, int s) {
    int bl = n - x[0] - x[1] - x[2] - 3 * P - s, bh = bl + 3 * P;
    assert(bl > 0);
    int cuts[14] = {0, M};
    int sz = 2;
    for (int j = 0; j < 3; j++) {
      int p = x[(j + 1) % 3] + x[(j + 2) % 3];
      L endpoint = up(I(M) * max(0, a - s - p), bh - P);
      assert(endpoint <= M);
      lo[j] = int(endpoint);
      hi[j] = M * (d - p - 2 * P) / (bh - 2 * P);
      assert(0 <= lo[j] && lo[j] <= hi[j] && hi[j] <= M);
      assert(2 * lo[j] < M);
      cuts[sz++] = lo[j];
      cuts[sz++] = hi[j];
      cuts[sz++] = M - lo[j];
      cuts[sz++] = M - hi[j];
    }
    assert(lo[0] <= lo[1] && lo[1] <= lo[2]);
    assert(hi[0] <= hi[1] && hi[1] <= hi[2]);
    floorY = M * g / bh;
    assert(floorY > 0);
    sort(cuts, cuts + sz);
    count = 0;
    total = Q;
    for (int j = 1; j < sz; j++) {
      int l = max(floorY, cuts[j - 1]), h = cuts[j];
      if (l >= h || !allowed(l, h))
        continue;
      assert(count < 8);
      intervals[count++] = {l, h};
      // Two entries. Both need to be essential.
      int z = max(l, hi[0]), y = min(h, M / 2);
      if (z < y)
        total += logu(L(y) * (M - z), L(z) * (M - y));
    }
    if (!count)
      return total;
    if (lo[2] < M / 2 && lo[1] <= hi[0] && lo[2] <= hi[1] &&
        2 * lo[0] <= hi[2] && 3 * hi[2] >= M)
      return total;
    for (m = 3; m <= arity && m * floorY < M; m++)
      rec(0, 0, 0, 0, 0, 1);
    return total;
  }
};
unordered_map<L, L> cache;
L value(V y) {
  sort(y.begin(), y.end());
  int x = y[0], j = y[1], k = y[2];
  int bh = n - x - j - k, bl = bh - 3 * P;
  if (x < u || x >= c || bl >= a || j + k >= a || k - x - j - 2 * P >= -g)
    return 0;
  L key = (L(x) * n + j) * n + k;
  auto p = cache.find(key);
  if (p != cache.end())
    return p->second;
  int D = bl - x - P - w, Dh = bh - x - w;
  assert(D > 0 && Dh < 3 * g);
  int e = 2 * (x - u), eh = e + 2 * P;
  Density f;
  auto h = [&](int t, L z) {
    assert(t <= z && z < bl);
    return up(I(f.get(y, t)) * n, bl - z);
  };
  L empty = h(0, 0), sup = 0, tail = 0, H[F] = {};
  for (int t = F / 3; t < F; t++) {
    H[t] = h(t * D / F, up((t + 1) * Dh, F));
    if (t >= 3 * F / 5)
      sup = max(sup, H[t]);
  }
  for (int t = 0; t < F; t++)
    tail += h(D + t * e / F, Dh + up((t + 1) * eh, F));
  // One common stopping row for all nodes reaching this sorted box.
  I best = -1;
  for (int r = 0; r < nrow; r++) {
    I z = up(I(tail) * eh * rosser_table[r][5], F * D) +
          I(sup) * rosser_table[r][4];
    for (int t = F / 3; t < F; t++)
      z += I(H[t]) * weights[r][t];
    if (best < 0 || z < best)
      best = z;
  }
  L ans = empty + up(best, Q);
  return cache[key] = up(I(ans) * U * P * P * P, I(Q) * x * j * k * 6);
}
int mult[8];
// Integrate over shifts exactly. mult[mask] counts orders of the four
// fractional parts with this descent mask.
L one(V p) {
  I sum = 0;
  do {
    for (int x = -R; x < R; x++)
      for (int y = -R; y < R; y++)
        for (int z = -R; z < R; z++) {
          int weight = 0;
          for (int m = 0; m < 8; m++) {
            int t = x + (m & 1), b = t + y + ((m >> 1) & 1),
                c = b + z + ((m >> 2) & 1);
            weight +=
                mult[m] * max(0, R - max({0, t, b, c}) + min({0, t, b, c}));
          }
          if (weight)
            sum += I(weight) * value({(p[0] * R + x) * P, (p[1] * R + y) * P,
                                      (p[2] * R + z) * P});
        }
  } while (next_permutation(p.begin(), p.end()));
  return up(sum, 24 * R);
}
int main() {
  for (int r = 0; r < nrow; r++)
    for (int t = 0; t < F; t++) {
      int c = rosser_table[r][0];
      weights[r][t] = logu(c * (t + 1), max(c * t, F * 100));
    }
  array<int, 4> p = {0, 1, 2, 3};
  do {
    int m = 0;
    for (int i = 0; i < 3; i++)
      if (p[i] > p[i + 1])
        m |= 1 << i;
    mult[m]++;
  } while (next_permutation(p.begin(), p.end()));
  string line;
  I total = 0;
  while (getline(cin, line)) {
    istringstream in(line);
    string tag;
    in >> tag;
    if (tag != "t")
      continue;
    V x;
    L w;
    in >> x[0] >> x[1] >> x[2] >> w;
    assert(in && w >= 0 && is_sorted(x.begin(), x.end()) && x[0] > 0 &&
           x[2] < N);
    L v = one(x);
    total += I(v) * w;
    cout << x[0] << " " << x[1] << " " << x[2] << " " << v << endl;
  }
  cerr << "price denominator " << U << ", total rounded up with denominator "
       << U << ": " << up(total, 10000) << ", cells " << cache.size() << "\n";
}
