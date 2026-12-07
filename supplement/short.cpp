// Signed 128-bit arithmetic. Keep assertions and enable overflow traps.
#include <algorithm>
#include <cassert>
#include <climits>
#include <cstdlib>
#include <iostream>
using namespace std;
using I = __int128_t;
using L = long long;
constexpr L F = 100000000000000000LL;
I up(I x, I y) {
  assert(x >= 0 && y > 0);
  return x / y + (x % y > 0);
}
L fit(I x) {
  assert(x >= 0 && x <= LLONG_MAX);
  return (L)x;
}
I cube(I x) { return x * x * x; }
I logp(I a, I b, bool hi = true) {
  // Positive part of log(a/b), upper or lower in units 1/F.
  if (a <= b)
    return 0;
  assert(b > 0);
  I t = hi ? up(F * (a - b), a + b) : F * (a - b) / (a + b);
  I t2 = hi ? up(t * t, F) : t * t / F;
  assert(t2 < F);
  I s = hi ? up((I)F * F, 17 * (F - t2)) : 0;
  for (int j = 15; j >= 1; j -= 2) {
    s = hi ? up(F, j) + up(t2 * s, F) : F / j + t2 * s / F;
  }
  return hi ? up(2 * t * s, F) : 2 * t * s / F;
}
L N = 576, a = 272, d = 304, g = 32, u = 88;
struct Span {
  L l, h;
};
#include "pairs.h"
Span affine(L i, L j) { return env(i, j, N); }
bool maybe(L i, L j) {
  return j >= u && 2 * i - j - 1 <= 3 * a - N &&
         2 * (i + j + 2) >= 2 * N - 3 * a;
}
L credit(L i, L j) {
  L h = 0;
  if (maybe(i, j) && 2 * i + 2 - j <= 3 * a - N && 2 * (i + j) >= 2 * N - 3 * a)
    h = max(0LL, affine(i, j).l);

  return min(20000 * (N / 288), h);
}
I three(L n) {
  // Jensen bound averaged over all count triples.
  I c = 0;
  L w = 3 * a - N;
  for (L i = 0; i <= n; i++)
    for (L j = 0; j <= n - i; j++) {
      L k = n - i - j;
      c += up(F * cube(N * n),
              (I)(a * n - w * i) * (a * n - w * j) * (a * n - w * k));
    }
  return up(c * w * w, (I)N * N * 3 * (n + 1) * (n + 2));
}
I low() {
  // R and S are savings (round down), H and Q costs (round up).
  I R = 0, H = 0, S = 0;
  for (L i = g; i < u; i++)
    R += 2 * N * logp(a, d - i, false) / ((i + 1) * (N - i));
  for (L i = u; i <= a - u; i++)
    for (L j = max({u, (2 * N - 3 * a) / 2 - i - 2, 2 * i - (3 * a - N) - 1});
         j <= min(i, a - i); j++) {
      L h = affine(i, j).h;
      if (h <= 0)
        continue;
      L s = i + j;
      I l =
          logp((a - i) * a, (d - s - 2) * (d - j - 1)) + logp(a - j, d - i - 1);
      H += up(h * (F + l) * N, (I)10000 * (N / 288) * i * j * (N - s - 2));
    }

  I Q = up(100 * (I)F * N * cube(max(0LL, a - 3 * u)), (I)900 * u * u * u * d);
  for (L i = g; i < a - g; i++)
    for (L j = max(g, d - u - i + 1); j <= min(i - 1, a - i - 2); j++) {
      L s = i + j, z = min(u, a - i - 1);
      if (z <= d - s)
        continue;
      L h = credit(i, j);
      if (!h)
        continue;
      I l = logp(z * a, (d - s) * (N - s - z), false);
      S += h * l * N / ((I)10000 * (N / 288) * (i + 1) * (j + 1) * (N - s));
    }
  cout << "R H Q S " << fit(R) << " " << fit(H) << " " << fit(Q) << " "
       << fit(S) << endl;
  return H + Q - R - S;
}
int main() {
  init();
  I e = three(12000);
  cout << "alternating " << fit(e) << endl;
  N *= 120;
  a *= 120;
  d *= 120;
  g *= 120;
  u *= 120;
  I z = low();
  cout << "total " << fit(e + z) << " / " << F << " mesh " << N << endl;
}
