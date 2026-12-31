"""Positive box dimensions for the two reflections and the defining SU(2) representation.

Run with Python 3.9 or later. No dependencies.
A letter (i,j) denotes spin j > 0 at the integer i. Only integer spins occur.
"""
from collections import Counter
from itertools import product
from math import comb, prod


def normalize(word, distances):
    """Lexicographically first vertex sequence under the allowed neighboring swaps."""
    left = list(word)
    result = []
    while left:
        eligible = [k for k, (site, _) in enumerate(left)
                    if all(abs(site - other) in distances for other, _ in left[:k])]
        pos = min(eligible, key=lambda k: left[k][0])
        result.append(left.pop(pos))
    return tuple(result)


def multiply_lamp(word, site, distances):
    """Multiply a reduced word by the sum of spin zero and spin one."""
    yield word, 1
    for pos in reversed(range(len(word))):
        other, spin = word[pos]
        if other == site:
            for new_spin in (spin - 1, spin, spin + 1):
                middle = ((site, new_spin),) if new_spin else ()
                yield normalize(word[:pos] + middle + word[pos+1:], distances), 1
            return
        if abs(other - site) not in distances:
            break
    yield normalize(word + ((site, 1),), distances), 1


def extend(coefficients, distances):
    """Append Y_0 (1+b) (1+a). The dihedral element acts by x -> i+s*x."""
    output = Counter()
    for (word, i, s), count in coefficients.items():
        for new_word, multiplicity in multiply_lamp(word, i, distances):
            for direction in (s, -s):
                output[new_word, i, direction] += count * multiplicity
                output[new_word, i+direction, -direction] += count * multiplicity
    return output


def dual(state, distances):
    """Invert the dihedral element, reverse the word and move it by the inverse."""
    word, i, s = state
    letters = [(s*(j-i), spin) for j, spin in reversed(word)]
    return normalize(letters, distances), -s*i, s


def moments(distances, k=12):
    """Use the trivial multiplicity in a product of two shorter expansions."""
    distances = frozenset(distances)
    assert all(x > 0 for x in distances) and k >= 0
    powers = [Counter({((), 0, 1): 1})]
    for _ in range((k+1)//2):
        powers.append(extend(powers[-1], distances))
    result = []
    for length in range(k+1):
        m = length//2
        left, right = powers[m], powers[length-m]
        result.append(sum(c * right[dual(s, distances)] for s, c in left.items()))
        if length < len(powers):
            assert result[-1] == powers[length][(), 0, 1]
    return result


def complete_graph(k):
    """Independent check using the Catalan moments and the local times of a walk."""
    paths = Counter({(0, 1, ()): 1})
    values = [1]
    for _ in range(k):
        new = Counter()
        for (i, sign, visits), count in paths.items():
            after = tuple(sorted(visits + (i,)))
            for direction in (sign, -sign):
                new[i, direction, after] += count
                new[i+direction, -direction, after] += count
        paths = new
        values.append(sum(count * prod(comb(2*c, c)//(c+1) for c in Counter(v).values())
                          for (i, sign, v), count in paths.items() if i == 0 and sign == 1))
    return values


def main():
    rows = {}
    print("Membership of 1,2,3 followed by p_0 through p_12")
    for bits in product((0, 1), repeat=3):
        distances = {i+1 for i, bit in enumerate(bits) if bit}
        row = rows[bits] = moments(distances)
        print("".join(map(str, bits)), *row)
        assert row[0:2] == [1, 1]
    for first, second in product(rows, repeat=2):
        if first == second:
            continue
        d = next(i+1 for i in range(3) if first[i] != second[i])
        if second[d-1]:
            assert rows[first][:4*d] == rows[second][:4*d]
            assert rows[second][4*d] - rows[first][4*d] >= d
    print("All 28 comparisons agree with the first differing distance.")
    reference = complete_graph(12)
    assert rows[1, 1, 1] == reference == moments(range(1, 13))
    print("The complete graph agrees with the independent Catalan calculation.")


if __name__ == "__main__":
    main()
