"""Arithmetic on packed fermionic words, the internal form used for commutators.

A packed word gives each orbital one of five letters: create a+_p, annihilate a_p, occupied n_p,
empty 1 - n_p, or identity.  It is the product of its letters in increasing orbital order, e.g.
`PackedWord(create=0b001, annihilate=0b100, occupied=0b010, empty=0)` is a+_0 n_1 a_2.  The four
fields are integer bit masks (bit p is orbital p), so any orbital label works, including above 64.

An expression is a dict from `PackedWord` to its (possibly complex) weight.  The functions here
keep only nonzero weights.  Two expressions with empty checks can be equal without having equal
dicts; `expand_empty_checks` gives the canonical form, which is equal for equal operators.
"""

from collections import defaultdict
from math import fsum
from typing import Dict, NamedTuple, Optional, Tuple


class PackedWord(NamedTuple):
    """Bit masks of the orbitals carrying each letter; see the module docstring."""

    create: int
    annihilate: int
    occupied: int
    empty: int


def orbital_mask(labels) -> int:
    """The bit mask of distinct orbital labels, e.g. (0, 3) -> 0b1001."""
    return sum(1 << label for label in labels)


def _ascending_sign(create, annihilate) -> int:
    """The sign from reordering a+_create[0] ... a_annihilate[0] into increasing orbital order.

    E.g. a+_0 a+_3 a_4 a_1 becomes +a+_0 a_1 a+_3 a_4, and a+_0 a+_1 a_3 a_2 becomes
    -a+_0 a+_1 a_2 a_3.
    """
    labels = (*create, *reversed(annihilate))
    inversions = sum(x > y for i, x in enumerate(labels) for y in labels[i + 1:])
    return -1 if inversions % 2 else 1


def collect_nonzero(values) -> Dict[PackedWord, complex]:
    """`values` as a plain dict without its zero weights."""
    return {word: weight for word, weight in values.items() if weight != 0}


def pack_weighted_words(words) -> Dict[PackedWord, complex]:
    """The expression for a sum of validated `WeightedWord` records (from `_weighted_words()`).

    This is the only place the written ladder order is converted to increasing orbital order.
    E.g. `WeightedWord(0.5, (), (0, 1), (2, 3))`, for 0.5 a+_0 a+_1 a_3 a_2, packs to weight -0.5 on
    a+_0 a+_1 a_2 a_3.  Words that cancel are dropped.
    """
    out = defaultdict(int)
    for weight, occupied, create, annihilate in words:
        word = PackedWord(orbital_mask(create), orbital_mask(annihilate), orbital_mask(occupied), 0)
        out[word] += weight * _ascending_sign(create, annihilate)
    return collect_nonzero(out)


def multiply_words(left: PackedWord, right: PackedWord) -> Optional[Tuple[PackedWord, int]]:
    """The product `left * right` as `(word, sign)`, or None if it is zero.

    On each orbital the right letter acts first, so a+_p times a_p is n_p and a_p times a+_p is
    1 - n_p, while a+_p times a+_p is zero.  The sign is -1 for each create or annihilate letter of
    `right` that passes one of `left` on a strictly higher orbital.  E.g. a+_0 a_1 times a+_1 a_2
    is a+_0 (1 - n_1) a_2 with sign +1, and a+_1 a_2 times a+_0 a_1 is a+_0 n_1 a_2 with sign -1.
    """
    c1, d1, n1, h1 = left
    c2, d2, n2, h2 = right
    # Zero if left needs an occupation that right does not leave behind.
    if ((d1 | n1) & (d2 | h2)) or ((c1 | h1) & (c2 | n2)):
        return None
    support1, support2 = c1 | d1 | n1 | h1, c2 | d2 | n2 | h2
    support = support1 | support2
    # Occupation after the product (out) and required before it (in), on the combined support.
    out_filled = (c1 | n1) | ((c2 | n2) & ~support1)
    in_filled = (d2 | n2) | ((d1 | n1) & ~support2)
    out_empty, in_empty = support ^ out_filled, support ^ in_filled
    word = PackedWord(out_filled & in_empty, out_empty & in_filled,
                      out_filled & in_filled, out_empty & in_empty)
    odd_left, odd_right = c1 | d1, c2 | d2
    parity = 0
    while odd_right:
        bit = odd_right & -odd_right
        parity ^= (odd_left >> bit.bit_length()).bit_count() & 1
        odd_right ^= bit
    return word, (-1 if parity else 1)


def expand_empty_checks(expression) -> Dict[PackedWord, complex]:
    """The canonical form of `expression`: each 1 - n_p expanded, like words added, zeros dropped.

    E.g. 0.3 a+_0 (1 - n_1) a_2 becomes 0.3 a+_0 a_2 - 0.3 a+_0 n_1 a_2.  The result has no empty
    letters, and it is the empty dict exactly when the operator is zero.  k empty checks in one
    word give 2^k words.
    """
    out = defaultdict(int)
    for (create, annihilate, occupied, empty), weight in expression.items():
        subset = empty
        while True:
            sign = -1 if subset.bit_count() % 2 else 1
            out[PackedWord(create, annihilate, occupied | subset, 0)] += sign * weight
            if subset == 0:
                break
            subset = (subset - 1) & empty
    return collect_nonzero(out)


def bracket_words(left, right) -> Dict[PackedWord, complex]:
    """The commutator `[left, right]` of two expressions, with empty checks left unexpanded.

    E.g. [a+_0 a_1, a+_1 a_2] is a+_0 (1 - n_1) a_2 - (-a+_0 n_1 a_2), which `expand_empty_checks`
    turns into a+_0 a_2.  Pairs of words with no orbital in common are skipped: they commute.
    """
    out = defaultdict(int)
    for a, u in left.items():
        active = a.create | a.annihilate
        support = active | a.occupied | a.empty
        for b, v in right.items():
            other = b.create | b.annihilate
            if not ((active & (other | b.occupied | b.empty)) or (other & support)):
                continue
            for first, second, sign in ((a, b, 1), (b, a, -1)):
                result = multiply_words(first, second)
                if result is not None:
                    word, crossing = result
                    out[word] += sign * crossing * u * v
    return collect_nonzero(out)


def adjoint_word(word: PackedWord) -> Tuple[PackedWord, int]:
    """The adjoint of the word as `(word, sign)`; the weight must also be conjugated.

    Reversing the letters swaps create with annihilate and turns the increasing order into a
    decreasing one.  Putting it back costs -1 when the word has k create or annihilate letters
    and k (k - 1) / 2 is odd.  E.g. (a+_0 a_1)^+ = a+_1 a_0 = -a_0 a+_1, which is `-1` times
    the word with create 1 and annihilate 0.
    """
    odd = (word.create | word.annihilate).bit_count()
    sign = -1 if (odd * (odd - 1) // 2) % 2 else 1
    return PackedWord(word.annihilate, word.create, word.occupied, word.empty), sign


def norm_bound_words(canonical) -> float:
    """An upper bound on the spectral norm of a canonical expression (no empty checks).

    A word and its reverse on the same occupied spectators act as a 2x2 block with singular values
    |a| and |b| (weights a and b; a missing reverse has weight 0), so the pair counts max(|a|, |b|).
    A diagonal word counts |weight|.  The pairs are added, so overlapping words can make the sum
    larger than the norm.  E.g. {a+_0 a_1: 3, a+_1 a_0: -4} gives 4 (the exact norm), and
    n_0 - n_1 gives 2 (the exact norm is 1).
    """
    magnitudes = []
    counted = set()
    for word, weight in canonical.items():
        if word.empty:
            raise ValueError("Expand the empty checks (expand_empty_checks) before bounding.")
        if word in counted:
            continue
        reverse = PackedWord(word.annihilate, word.create, word.occupied, 0)
        magnitudes.append(max(abs(weight), abs(canonical.get(reverse, 0))))
        counted.add(reverse)
    return fsum(magnitudes)
