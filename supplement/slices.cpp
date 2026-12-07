// C++17. Use signed overflow trapping, keep assertions enabled.
#include <algorithm>
#include <cassert>
#include <climits>
#include <cstdlib>
#include <iostream>
#include <vector>
using namespace std;
using I = __int128_t;
using L = long long;
static_assert(sizeof(unsigned) * CHAR_BIT == 32);
constexpr int M = 17, B = 1 << M;
constexpr L T = 3000000000LL, S = 10000000000000000LL;
constexpr int N = 576, a = 272, d = 304, g = 32, u = 88;
int m, R, b[M], sum[B], sz[B], U, full;
bool sm[B];
L total, nc, cl[M + 1][M + 1][M + 1];
I qp[M + 1][512];
I pw(I x, int n) {
  I z = 1;
  while (n--)
    z *= x;
  return z;
}
L fac(int n) { return n ? n * fac(n - 1) : 1; }
L bin(int n, int j) { return fac(n) / fac(j) / fac(n - j); }
I up(I x, I y) {
  assert(y > 0);
  return x / y + (x % y > 0);
}
L small(I x) {
  assert(x >= -LLONG_MAX && x <= LLONG_MAX);
  return (L)x;
}
int first(int z) { return __builtin_ctz((unsigned)z); }
int last(int z) { return 31 - __builtin_clz((unsigned)z); }
L clip(int e, int r, int t) {
  // Factorial-normalised volume with one cut on r coordinates.
  I z = 0;
  for (int i = 0; i <= r && i < t; i++)
    for (int j = 0; j <= m - r; j++) {
      int n = e - i - j;
      if (n <= 0)
        continue;
      int y = min(n, t - i);
      for (int h = r; h < m; h++)
        z += ((i + j) % 2 ? -1 : 1) * pw(y, h) * pw(n - y, m - 1 - h) *
             bin(m - 1, h) * bin(r, i) * bin(m - r, j);
    }
  return small(z);
}
// Factorial-normalized slice volume on one two-coordinate R by R box,
// multiplied by R^(m-1). s is the sum of the subinterval floors.
I mass(int e, int s) {
  I z = 0;
  for (int j = 0; j <= m - 2; j++)
    for (int h = 0; h <= 2; h++) {
      int n = R * (e - j) - s - h;
      if (n > 0)
        z += ((j + h) % 2 ? -1 : 1) * bin(m - 2, j) * bin(2, h) * pw(n, m - 1);
    }
  assert(z >= 0);
  return z;
}
struct Span {
  L l, h;
};
#include "pairs.h"
Span H(int i, int j, L D) {
  if (i > j)
    swap(i, j);
  if ((L)i * N < (L)u * D || 2LL * N * (i + j + 2) <= (2 * N - 3 * a) * D ||
      (L)N * (2 * j - i - 1) >= (3 * a - N) * D)
    return {0, 0};
  auto t = env(i, j, D);
  L den = 10000 * (D / 288);
  L h = small(up((I)T * t.h, den)), l = 0;
  if (2LL * N * (i + j) >= (2 * N - 3 * a) * D &&
      (L)N * (2 * j + 2 - i) <= (3 * a - N) * D)
    l = small((I)T * t.l / den);
  return {l, h};
}
// lo,hi enclose pointwise values, avl,avh enclose full-slice means.
struct Box {
  L lo, hi, avl, avh;
};
Box exact(L x) { return {x, x, x, x}; }
void add(Box &z, Box x, int k = 1) {
  if (k < 0) {
    swap(x.lo, x.hi);
    swap(x.avl, x.avh);
  }
  z.lo += x.lo * k;
  z.hi += x.hi * k;
  z.avl += x.avl * k;
  z.avh += x.avh * k;
}
struct Pair {
  Box h;
  bool ready = false;
};
vector<Pair> table;
Pair &get(int e, int i, int j) {
  assert(i <= j && j < a);
  auto &z = table[((e - 1) * a + i) * a + j];
  if (z.ready)
    return z;
  z.ready = true;

  if (i < u || 2 * (i + j + 2) <= 2 * N - 3 * a || 2 * j - i - 1 >= 3 * a - N) {
    z.h = exact(0);
    return z;
  }
  z.h = {LLONG_MAX, 0, 0, 0};
  I vl = 0, vh = 0, vol = 0;
  for (int p = 0; p < R; p++)
    for (int q = 0; q < R; q++) {
      I w = qp[e][p + q];
      if (!w)
        continue;
      auto t = H(i * R + p, j * R + q, (L)N * R);

      vol += w;
      vl += w * t.l;
      vh += w * t.h;
      z.h.lo = min(z.h.lo, t.l);
      z.h.hi = max(z.h.hi, t.h);
    }
  assert(vol == cl[e][1][m] * pw(R, m - 1));
  z.h.avl = small(vl / vol);
  z.h.avh = small(up(vh, vol));

  return z;
}
int E[B], cc[B];
L pair_rebate(int e) {
  // Upper bound for -T*G on the retained region. Charge every possible
  // independent cycle and use only gains guaranteed across the cell.
  assert(2 * g < u && u < 3 * g);
  L extra = 0;
  if (sz[U] < 2)
    return 0;
  for (int Y = 1; Y < full; Y++)
    if (sm[Y]) {
      int I = 0;
      for (int q = U & ~Y; q; q &= q - 1) {
        int i = q & -q;
        if (!sm[Y | i])
          I |= i;
      }
      if (sz[I] < 2)
        continue;
      L credit = sz[Y] % 2 ? 0 : 2 * T;
      if (sz[Y] == 2)
        credit -= min(2 * T, get(e, b[first(Y)], b[last(Y)]).h.hi);
      bool heavy = (Y & U) && b[first(Y & U)] >= 2 * g;
      for (int p = I; p; p &= p - 1)
        for (int q = p & (p - 1); q; q &= q - 1) {
          int i = first(p), j = first(q);
          if (b[i] + b[j] >= u)
            break;
          if (i != first(I))
            extra += 2 * T;
          if (b[i] + b[j] + 2 > u)
            continue;
          if (heavy)
            extra -= sz[Y] % 2 ? T : 2 * T;
          else if (!(Y & U) || b[j] > b[last(Y & U)]) {
            extra -= credit;
            if (sz[Y] % 2 && (Y & U) && sm[(Y ^ (1 << last(Y & U))) | (1 << j)])
              extra -= T;
          }
        }
    }
  for (int C = 1; C < full; C++)
    if (sz[C] == 2 && sz[C & U] == 1 && sm[C]) {
      int k = first(C & U);
      if (b[k] < 2 * g || b[k] >= u)
        continue;
      for (int q = U & ~C; q; q &= q - 1) {
        int i = first(q);
        if (b[i] < 2 * g || b[i] >= b[k] || sm[C | (1 << i)])
          continue;
        int Y = full ^ C ^ (1 << i);
        for (int t = Y & U; t; t &= t - 1) {
          int A = Y ^ (t & -t);
          if (!sm[A | (1 << k)] && !sm[A | (1 << i)])
            extra -= 4 * T / 3;
        }
      }
    }
  return extra;
}

void visit(int e) {
  if (b[m - 1] >= d)
    return; // with a large singleton E_pair=0 and h3 cannot fit
  L vf = cl[e][1][m], vol = vf, vl = vf;
  sm[0] = true;
  sm[full] = false;
  for (int J = 1; J < full; J++)
    if (2 * sz[J] <= m) {
      int s = sum[J], r = sz[J];
      if (s >= a && s + r <= d)
        return;
      assert(!(s < a && s + r > d));
      bool sl = s < a;
      if (2 * r == m && J > (full ^ J)) {
        if (sm[J] != sl)
          return;
      } else {
        sm[J] = sl;
        sm[full ^ J] = !sl;
      }
      int r0 = sl ? r : m - r, t = a - (sl ? s : sum[full] - s);
      if (t <= 0)
        return;
      if (t < r0) {
        vol = min(vol, cl[e][r0][t]);
        vl = max(0LL, vl - vf + cl[e][r0][t]);
      }
    }
  if (!vol)
    return;
  nc++;
  U = 0;
  for (int i = 0; i < m; i++) {
    if (b[i] < u)
      U |= 1 << i;
  }
  L f = 0;
  for (int J = 1; J < full; J++)
    if (sz[J] == 2) {
      E[J] = cc[J] = 0;
    }
  for (int J = 0; J < full; J++)
    if (sm[J]) {
      int s = sz[J], sg = (s % 2 ? -1 : 1);
      f -= sg * T;
      if (s == 3 && !(J & U))
        f += 4 * T;
      for (int p = J; p; p &= p - 1)
        for (int q = p & (p - 1); q; q &= q - 1)
          E[(p & -p) | (q & -q)] += sg;
      for (int t = U & ~J; t; t &= t - 1) {
        int i = t & -t;
        if (sm[J | i])
          continue;
        assert(s);
        f += s == 1 ? -T : T;
        if (s == 2)
          cc[J]++;
      }
    }
  Box z = exact(f);
  for (int Ls = 1; Ls < full; Ls++)
    if (sz[Ls] >= 4 && !(sz[Ls] % 2) && !sm[Ls] && (Ls & U)) {
      int active = 0;
      for (int p = Ls; p; p &= p - 1)
        if (sm[Ls ^ (p & -p)])
          active |= p & -p;
      if (!(active & U))
        continue;
      L cap = 2 * T * sz[active & U], c = 2 * T;
      if (sz[Ls] == 4 && sz[Ls & U] == 1)
        c += 4 * T;
      Box h = exact(0);
      for (int p = Ls; p; p &= p - 1)
        for (int q = p & (p - 1); q; q &= q - 1)
          add(h, get(e, b[first(p)], b[first(q)]).h);
      // max(-cap,h-c); absorb linear branch in E before enclosure.
      if (h.lo >= c - cap) {
        z.lo -= c;
        z.hi -= c;
        z.avl -= c;
        z.avh -= c;
        for (int p = Ls; p; p &= p - 1)
          for (int q = p & (p - 1); q; q &= q - 1)
            E[(p & -p) | (q & -q)]++;
      } else if (h.hi <= c - cap)
        add(z, exact(-cap));
      else {
        L hi = h.hi - c;
        add(z, {-cap, hi, max(-cap, h.avl - c),
                -cap + small(up((I)(hi + cap) * (h.avh - h.lo), h.hi - h.lo))});
      }
    }
  for (int J = 1; J < full; J++)
    if (sz[J] == 2 && sm[J] && (E[J] || cc[J])) {
      auto &p = get(e, b[first(J)], b[last(J)]);
      add(z, p.h, E[J]);
      add(z, p.h, -cc[J]);
    }
  add(z, exact(pair_rebate(e)));
  // Mask 24 picks the two largest floors. Keep negative contributions
  // for the five-part configuration covered by the vertex certificate.
  bool signed5 = m == 5 && !U && sm[24];
  if (!signed5 && z.hi <= 0)
    return;

  // Enclose R0 = product b_i/(b_i+theta_i) via -log R0.
  L mn = 0, mx = 0, all = 0, rl = T;
  for (int i = 0; i < m; i++) {
    L t = 2 * T / (2 * b[i] + 1);
    all += t;
    if (i >= m - e)
      mn += t;
    if (i < e) {
      mx += t;
      rl -= small(up(T, b[i]));
    }
  }
  L rh = min(T, T - mn + small(up((I)mn * mn, 2 * T)));
  L ra = min(T, T + small(up((I)(mx - 2 * T) * e * all, 2 * T * m)));
  assert(mx < 2 * T);
  I y;
  if (signed5) {
    I integral =
        (I)z.avh * (z.avh < 0 ? rl : ra) + up((I)(z.hi - z.lo) * (rh - rl), 4);
    y = integral * vf - (I)z.lo * (z.lo < 0 ? (vf - vl) * rh : (vf - vol) * rl);
    y = min(y, (I)z.hi * (z.hi < 0 ? vl * rl : vol * rh));
  } else if (vol == vf) {
    // Gruss covariance inequality on the full slice
    I integral = max(0LL, z.avh) * (I)ra + up((I)(z.hi - z.lo) * (rh - rl), 4);
    y = min(integral, (I)z.hi * rh) * vf;
  } else {
    I t = (I)(z.avh - z.lo) * vf + (I)max(0LL, z.lo) * vol;
    y = min(t, (I)z.hi * vol) * rh;
  }
  assert(signed5 || y >= 0);
  I x = up(y, (I)T * fac(m - 1));
  x = up(x * S * N, T);
  for (int i = 0, t = 0; i < m; i++) {
    t = (i && b[i] == b[i - 1] ? t + 1 : 1);
    x = up(x, t * b[i]);
  }
  total += small(x);
}
void rec(int j, int s) {
  int n = m - j, lo = j ? b[j - 1] : g;
  if (n == 1)
    lo = max(lo, s - m + 1);
  for (int x = lo; x <= (s - 1) / n && x < a; x++) {
    b[j] = x;
    bool ok = true;
    for (int h = 0; h < (1 << j); h++) {
      int z = sum[h] + x;
      if (z >= a && z + sz[h] + 1 <= d) {
        ok = false;
        break;
      }
      sum[h + (1 << j)] = z;
    }
    if (ok) {
      if (n == 1)
        visit(s - x);
      else
        rec(j + 1, s - x);
    }
  }
}
int main(int argc, char **argv) {
  init();
  assert(argc == 2);
  m = atoi(argv[1]);
  assert(5 <= m && m <= M);
  R = m <= 7 ? 18 : (m <= 12 ? 4 : 2);
  full = (1 << m) - 1;
  for (int h = 0; h <= full; h++)
    sz[h] = __builtin_popcount((unsigned)h);
  for (int e = 1; e < m; e++) {
    for (int r = 1; r < m; r++)
      for (int t = 1; t <= m; t++)
        cl[e][r][t] = clip(e, r, t);
    for (int t = 0; t <= 2 * R - 2; t++)
      qp[e][t] = mass(e, t);
  }
  table.resize((m - 1) * a * a);
  rec(0, N);
  cout << m << " " << N << " " << R << " " << nc << " " << total << " / " << S
       << endl;
}
