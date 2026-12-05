"""Exact bounds for the sieve in Primes of the form x^2 + y^6, by Tseng.

The cell enumeration adapts Sections 5.2 and 5.3 and the supplement of
Tseng, Missing-digit primes in bases six through eleven, revision
541db7d46a2321c202b78ae48081434b26d1db8b of the public repository
https://github.com/Tseng-math/missing-digit-primes (reference [Tse]).

Here a match requires at least two primes on the long side.
"""

from collections import Counter
from fractions import Fraction
from math import comb, factorial

SCALE = 10**15


def up(n, d):
    return (n + d - 1) // d


def interval(lo, hi):
    """Bit mask of all nonnegative integers between lo and hi."""
    lo = max(0, lo)
    return (1 << (hi + 1)) - (1 << lo) if hi >= lo else 0


def numerator(mesh, r):
    left = up(51 * mesh, 100)
    right = 58 * mesh // 100
    first = 7 * mesh // 100
    stop_at = up(58 * mesh, 100)
    n = r - 1
    # The volume of the slice of the unit cube, multiplied by n!
    volumes = [sum((-1)**j * comb(r, j) * (h - j)**n for j in range(h + 1))
               for h in range(r)]
    # Masks for early pruning and for pruning with a known fractional sum.
    early = [interval(left, right - k) if 2 <= k < r else 0
             for k in range(r + 1)]
    test = [[interval(left - max(0, h - r + k), right - min(h, k))
             for k in range(r)] for h in range(r)]
    if min(volumes) < 0 or sum(volumes) != factorial(n):
        raise ArithmeticError("Invalid slice volumes")
    floors = []

    def leaves(count, total, least, h):
        # All further marked positions must have index below least.
        low = total + floors[least] + max(0, h - r + count)
        high = total + floors[least] + min(h, count) + 1
        stop = int(least == 0 and high >= stop_at)
        expanded = 0
        if low < stop_at and count + 2 < r:
            for i in range(1, least):
                for j in range(i):
                    marked = total + floors[i] + floors[j]
                    expanded += leaves(count + 2, marked, j, h)
        return max(stop, expanded)

    def cell(h, masks):
        if any(masks[k] & test[h][k] for k in range(2, r)):
            return 0
        count = sum(leaves(2, floors[i] + floors[j], j, h)
                    for i in range(1, r) if 2 * floors[i] < mesh
                    for j in range(i))
        if not count:
            return 0
        cost = up(SCALE * mesh * volumes[h], factorial(n))
        for j in floors:
            cost = up(cost, j)
        for size in Counter(floors).values():
            cost = up(cost, factorial(size))
        return count * cost

    def visit(total, minimum, masks):
        # Bit s of masks[k] records a k-element subset of floor sum s.
        remaining = r - len(floors)
        if remaining == 0:
            return cell(mesh - total, masks)
        maximum = (mesh - 1 - total) // remaining
        if remaining == 1:
            minimum = max(minimum, mesh - r + 1 - total)
        subtotal = 0
        for j in range(minimum, maximum + 1):
            new = masks + [0]
            for k in range(1, len(new)):
                added = masks[k - 1] << j
                if added & early[k]:
                    break
                new[k] |= added
            else:
                floors.append(j)
                subtotal += visit(total + j, j, new)
                floors.pop()
        return subtotal

    return visit(0, first, [1])


def check():
    blocks = [(1000, 3, 3, 835162124601841), (600, 4, 4, 80041656300824),
              (300, 5, 5, 15847361882718), (200, 6, 7, 516539025429),
              (100, 8, 14, 6060429145)]
    total = 0
    next_rank = 3
    for mesh, low, high, expected in blocks:
        if low != next_rank:
            raise ArithmeticError("Missing ranks")
        subtotal = 0
        for rank in range(low, high + 1):
            value = numerator(mesh, rank)
            print(mesh, rank, value, flush=True)
            subtotal += value
        if subtotal != expected:
            raise ArithmeticError("Unexpected simplex bound")
        total += subtotal
        next_rank = high + 1
    if next_rank <= 100 // 7 or total != 931573742239957:
        raise ArithmeticError("Unexpected simplex total")

    rho = [SCALE] * 101
    for i in range(101, 525):
        rho.append(up(sum(rho[i - 100:i]), i))
    if rho[524] != 192254036282:
        raise ArithmeticError("Unexpected Dickman bound")

    linear = Fraction(2 * 5101 * 40 * rho[524], 1560 * SCALE)
    coefficient = 40 * 3 * sum(2**j * 4**(j-1) for j in range(2, 24))
    if coefficient * 4 * 40 > 10**32:
        raise ArithmeticError("Invalid coefficient for narrow bands")
    bands = Fraction(2**41 * 2 * 10**32 * 2, 10**60)
    if linear >= Fraction(50292, 10**6) or bands >= Fraction(1, 10**12):
        raise ArithmeticError("Unexpected sieve or band cost")
    if Fraction(total, SCALE) >= Fraction(932, 1000):
        raise ArithmeticError("No room for continuity")
    if 1 - Fraction(932, 1000) - linear - bands <= Fraction(17, 1000):
        raise ArithmeticError("Insufficient final margin")
    print("Simplex numerator", total)
    print("Dickman numerator", rho[524])
    print("All integer checks passed")


if __name__ == "__main__":
    check()
