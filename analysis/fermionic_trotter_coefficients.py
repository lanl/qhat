"""
Exact Trotter error coefficients for native fermionic terms (`term_family = "fermionic"`).

Based on: Childs, Su, Tran, Wiebe, Zhu, "A Theory of Trotter Error"
(arXiv:1912.08854v3), Eqs. (145) and (152), as in `trotter_coefficients_fast.py`.

The brackets are taken between the terms themselves (each term is one Trotter factor), with
fermionic signs, never through Pauli strings or dense matrices.  The norm of each bracket is
bounded by `norm_bound_words`, and the triangle inequality is applied to the inner sums, as in the
Pauli estimator.  The ordered terms H_0, H_1, ... are the circuit's sequence, with H_0 the outer
factor of the symmetric (Strang) step.

TODO: Monte Carlo sampling for native terms, and unifying this evaluator with the Pauli estimator
      path, are a future task (see the matching TODO in `encode_ramped_trotter`).  This evaluator
      is exact and is not given the `error_coeff_*` options.
"""

from math import fsum
from typing import NamedTuple, Optional, Tuple

from qhat.common.terms.fermion_words import bracket_words, expand_empty_checks, norm_bound_words
from qhat.common.terms.fermionic_term import FermionicTerm
from qhat.common.terms.identity_term import IdentityTerm


class CoefficientSums(NamedTuple):
    """Raw bracket-norm sums over the ordered terms H_0, H_1, ...; U is `norm_bound_words`.

    pair_sum           = sum_{k<j} U([H_j, H_k])                  (C1 in the Pauli estimator)
    repeated_outer_sum = sum_{k<j} U([H_k, [H_j, H_k]])           (C22)
    later_outer_sum    = sum_{k<j} sum_{i>k} U([H_i, [H_j, H_k]]) (C21; i == j included)

    E.g. n_0 then B_01 gives (1, 1, 4) and the reverse order gives (1, 4, 1).  The two outer sums
    are None when only first order was requested.
    """

    pair_sum: float
    repeated_outer_sum: Optional[float]
    later_outer_sum: Optional[float]


def _ordered_words(ordered_terms):
    """The canonical word map of each non-identity term, in order, after checking the terms.

    Each term must be a Hermitian `FermionicTerm` (one Trotter factor) or an `IdentityTerm`, all of
    one width.  Identity terms commute with everything and are left out.
    """
    widths = set()
    words = []
    for term in ordered_terms:
        if not isinstance(term, (FermionicTerm, IdentityTerm)):
            raise TypeError(f"Native Trotter coefficients need fermionic terms, got {term!r}.")
        if not term.is_hermitian():
            raise ValueError(f"Trotter factor {term!r} is not Hermitian.")
        widths.add(term.num_qubits())
        if len(widths) > 1:
            raise ValueError(f"Terms have different widths: {sorted(widths)}.")
        if not isinstance(term, IdentityTerm):
            words.append(expand_empty_checks(term.to_fermion_expression().words))
    return words


def coefficient_sums(ordered_terms, *, second_order: bool = True) -> CoefficientSums:
    """The exact `CoefficientSums` of the ordered terms (no sampling).

    Each inner bracket [H_j, H_k] is computed once and expanded; if it is exactly zero its outer
    brackets are skipped.  Small nonzero brackets are never dropped, so the result stays an upper
    bound.  With `second_order=False` the double brackets are not computed.
    """
    words = _ordered_words(ordered_terms)
    pairs, repeated, later = [], [], []
    for k, h_k in enumerate(words):
        for h_j in words[k + 1:]:
            inner = expand_empty_checks(bracket_words(h_j, h_k))
            if not inner:
                continue
            pairs.append(norm_bound_words(inner))
            if second_order:
                repeated.append(norm_bound_words(expand_empty_checks(bracket_words(h_k, inner))))
                for h_i in words[k + 1:]:
                    later.append(norm_bound_words(expand_empty_checks(bracket_words(h_i, inner))))
    if not second_order:
        return CoefficientSums(fsum(pairs), None, None)
    return CoefficientSums(fsum(pairs), fsum(repeated), fsum(later))


def fermionic_trotter_error_coefficients(
        ordered_terms, *, second_order: bool = True) -> Tuple[float, Optional[float]]:
    """(C1, C2) in the convention of `trotter_error_estimator_fast`, for native fermionic terms.

    C1 = pair_sum / 2 and C2 = repeated_outer_sum / 24 + later_outer_sum / 12, so one step of
    duration tau has error at most |tau|^2 C1 (first order) or |tau|^3 C2 (Strang, H_0 outside).
    E.g. n_0 then B_01 gives (0.5, 0.375).  C2 is None with `second_order=False`.
    """
    sums = coefficient_sums(ordered_terms, second_order=second_order)
    c1 = sums.pair_sum / 2
    if not second_order:
        return c1, None
    return c1, sums.repeated_outer_sum / 24 + sums.later_outer_sum / 12
