"""Check the five-part inequality and generate the C++ pair table."""
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path

GRID = 288
TOTAL = 6 * GRID
MINIMUM = 6 * 44
PAIR_LIMIT = 6 * 136


def gen(prefix=(), remaining=TOTAL):
    """Enumerate the covering set of vertices in sixths of a grid step."""
    slots = 5 - len(prefix)
    if slots == 0:
        if remaining == 0:
            yield prefix
        return

    lower = prefix[-1] if prefix else MINIMUM
    upper = remaining // slots
    if prefix:
        upper = min(upper, PAIR_LIMIT - prefix[-1])
    for x in range(lower, upper + 1):
        if x % 6 in (1, 5):
            continue
        if prefix and (prefix[0] % 6 in (2, 4)) != (x % 6 in (2, 4)):
            continue
        if slots == 1 and x != remaining:
            continue
        yield from gen(prefix + (x,), remaining - x)


def read_table():
    pairs, triples = {}, {}
    for line in Path("weights.txt").read_text().splitlines():
        kind, *fields = line.split()
        *node, value = map(int, fields)
        assert value > 0 and node == sorted(node)
        assert min(node) >= 44 and max(node) < 200
        if kind == "h":
            assert len(node) == 2 and sum(node) >= 94 and value < 20000
            table = pairs
        else:
            assert kind == "t" and len(node) == 3
            assert GRID - sum(node) - node[0] - 64 >= 3
            table = triples
        assert tuple(node) not in table
        table[tuple(node)] = value
    assert len(pairs) == 122 and len(triples) == 1594
    return pairs, triples


def check():
    pairs, triples = read_table()
    with open("pair_nodes.inc", "w") as out:
        print("int nodes[200][200];", "void init(){", sep="\n", file=out)
        for (i, j), value in pairs.items():
            print(f"  nodes[{i}][{j}] = {value};", file=out)
        print("}", file=out)

    # All arguments are in sixths. Sample one shift per sixth to
    # integrate the piecewise constant lookup exactly, in every order.
    @lru_cache(None)
    def score(entries):
        if len(entries) == 3 and entries[0] >= 6 * 64:
            return 0
        table = pairs if len(entries) == 2 else triples
        total = 0
        for order in permutations(entries):
            for shift in range(6):
                node = []
                carry = shift
                for value in order:
                    rounded, carry = divmod(value + carry, 6)
                    node.append(rounded)
                total += table.get(tuple(sorted(node)), 0)
        # Common denominator 36 times the table scale.
        return 3 * total if len(entries) == 2 else total

    count = 0
    minimum = None
    for vertex in gen():
        assert sum(vertex) == TOTAL and vertex[0] >= MINIMUM
        assert vertex[-1] + vertex[-2] <= PAIR_LIMIT
        value = sum(score(pair) for pair in combinations(vertex, 2))
        value += sum(score(triple) for triple in combinations(vertex, 3))
        assert value > 6 * 360000
        minimum = value if minimum is None else min(minimum, value)
        count += 1
    print("Nonzero pairs and triples", len(pairs), len(triples))
    print("Vertices tested", count, "minimum", minimum, "/ 360000")


if __name__ == "__main__":
    check()
