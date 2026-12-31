"""Additional exact checks for Equivariant graph products and hyperfinite subfactors.

Run python3 checks.py beside moments.py and results.txt. Python 3.9 or later.
"""
from collections import Counter
from itertools import combinations, product
from math import comb
from pathlib import Path
import sys

sys.dont_write_bytecode = True
from moments import normalize, dual


def empty_su2(k):
    """Extract degree k-1 from (1+2w)^(3k) (1+w)^(-k), then divide by k."""
    coefficient = sum((-1)**j * comb(k+j-1, j) * comb(3*k, k-1-j) * 2**(k-1-j)
                      for j in range(k))
    assert coefficient % k == 0
    return coefficient // k


def s3(word, i, distances):
    """Multiply by 1 + sign + standard at i. The two nontrivial labels are 1, 2."""
    for pos in reversed(range(len(word))):
        j, label = word[pos]
        if i == j:
            # sign * Y = Y, standard * Y = 1 + sign + 3 standard.
            for new_label in (0, 1, 2):
                site = ((i, new_label),) if new_label else ()
                yield (normalize(word[:pos] + site + word[pos+1:], distances),
                       3 if label == new_label == 2 else 1)
            return
        if abs(i-j) not in distances:
            break
    yield word, 1
    for new_label in (1, 2):
        yield normalize(word + ((i, new_label),), distances), 1


def append_involution(word, i, distances):
    """Normal form is increasing site order, then independent central commutators."""
    sites, center = word
    swaps = {(i, j) for j in sites if j > i and j-i not in distances}
    return sites ^ {i}, center ^ swaps


def central(word, i, distances):
    """Choose either the identity or the involution at i."""
    yield word, 1
    yield append_involution(word, i, distances), 1


def inverse(state, distances):
    """Reverse the involutions and transport all indices by the inverse isometry."""
    (sites, center), i, s = state
    def move(j):
        return s*(j-i)
    pairs = frozenset(tuple(sorted((move(j), move(k)))) for j, k in center)
    word = frozenset(), pairs
    for j in sorted(sites, reverse=True):
        word = append_involution(word, move(j), distances)
    return word, -s*i, s


def counts(distances, empty, lamp, invert):
    """Expand four steps and pair the halves of every length through eight."""
    unit = empty, 0, 1
    powers = [Counter({unit: 1})]
    for _ in range(4):
        new = Counter()
        for (word, i, s), count in powers[-1].items():
            for updated, multiplicity in lamp(word, i, distances):
                # Right multiplication by b^epsilon a^eta after the lamp.
                for direction in (s, -s):
                    new[updated, i, direction] += count * multiplicity
                    new[updated, i+direction, -direction] += count * multiplicity
        powers.append(new)
    rows = []
    for k in range(9):
        left, right = powers[k//2], powers[k-k//2]
        rows.append(sum(c * right[invert(x, distances)] for x, c in left.items()))
        if k <= 4:
            assert rows[-1] == powers[k][unit]
    return rows


def check_family(name, empty, lamp, invert, jump, symbol="p"):
    print(name + f"   bits for 1,2 followed by {symbol}_0 through {symbol}_8")
    rows = {}
    for bits in product((0, 1), repeat=2):
        distances = {i+1 for i, bit in enumerate(bits) if bit}
        row = rows[bits] = counts(distances, empty, lamp, invert)
        assert row[:2] == [1, 1]
        print("".join(map(str, bits)), *row)
    for x, y in combinations(rows, 2):
        d = 1 if x[0] != y[0] else 2
        assert rows[x][:4*d] == rows[y][:4*d]
        assert rows[y][4*d] - rows[x][4*d] >= d * jump
    differences = [rows[1, 0][4] - rows[0, 0][4],
                   rows[0, 1][8] - rows[0, 0][8],
                   rows[1, 1][8] - rows[1, 0][8]]
    print(f"Jumps at {symbol}_4, {symbol}_8 without 1, {symbol}_8 with 1:", *differences)
    return differences


if __name__ == "__main__":
    lines = Path(__file__).with_name("results.txt").read_text().splitlines()
    row = next(line.split()[1:] for line in lines if line.startswith("000 "))
    assert [1] + [empty_su2(k) for k in range(1, 13)] == list(map(int, row))
    print("SU(2) empty graph formula agrees with results.txt through degree 12.")
    jumps = check_family("S3 standard", (), s3, dual, 4)
    assert jumps == [4, 8, 344]
    jumps = check_family("Nicoara-Popa index 8", (frozenset(), frozenset()), central, inverse, 1, "q")
    assert jumps == [1, 4, 16]
