#include "pair_nodes.inc"
// Raw pair interpolant at (i,j)/D, scaled by 10000*(D/288).
L pt(L i, L j, L D) {
  assert(D % 288 == 0);
  L r = D / 288, x = i / r, y = j / r, p = i % r, q = j % r;
  auto c = [](L i, L j) {
    assert(min(i, j) >= 0 && max(i, j) < 200);
    return nodes[min(i, j)][max(i, j)];
  };
  if (p + q <= r)
    return (r - p - q) * c(x, y) + p * c(x + 1, y) + q * c(x, y + 1);
  return (p + q - r) * c(x + 1, y + 1) + (r - p) * c(x, y + 1) +
         (r - q) * c(x + 1, y);
}
Span env(L i, L j, L D) {
  L a = pt(i, j, D), b = pt(i + 1, j, D), c = pt(i, j + 1, D),
    d = pt(i + 1, j + 1, D);
  return {min({a, b, c, d}), max({a, b, c, d})};
}
