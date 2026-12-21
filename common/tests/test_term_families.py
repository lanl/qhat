"""Tests for `BaseTerm.term_families` and `shared_term_families`.

The bosonic and mixed terms do not exist yet; the stand-ins below show that a family can sit
inside a larger one.
"""

import pytest

from qhat.common.terms.base_term import shared_term_families
from qhat.common.terms.hermitian_monomial_term import HermitianMonomialTerm
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.single_pauli_term import SinglePauliTerm

FERMION = HermitianMonomialTerm(3, (0, 2), -2.3)
PAULI = SinglePauliTerm("ZZI", 0.37)
IDENTITY = IdentityTerm(3, 0.61)


class Stub:
    def __init__(self, families):
        self.term_families = frozenset(families)

    def __str__(self):
        return f"Stub{sorted(self.term_families)}"


BOSON = Stub({"bosonic", "second_quantization"})
FERMION_BOSON = Stub({"second_quantization"})


def test_declared_families():
    assert FERMION.term_families == {"fermionic", "second_quantization"}
    assert PAULI.term_families == {"pauli", "qubit"}
    assert IDENTITY.term_families is None


def test_identity_only_belongs_to_every_family():
    assert shared_term_families([IDENTITY, IDENTITY]) is None


def test_identity_does_not_narrow_the_family():
    assert shared_term_families([IDENTITY, FERMION]) == FERMION.term_families
    assert shared_term_families([PAULI, IDENTITY]) == PAULI.term_families


def test_pure_family_is_kept():
    assert shared_term_families([FERMION, FERMION]) == FERMION.term_families


def test_pauli_and_fermionic_share_nothing_in_either_order():
    for terms in ([PAULI, FERMION], [FERMION, IDENTITY, PAULI]):
        with pytest.raises(ValueError, match="do not share a term family"):
            shared_term_families(terms)


def test_fermionic_and_bosonic_share_the_larger_family():
    assert shared_term_families([FERMION, BOSON]) == {"second_quantization"}


def test_pure_family_can_join_a_mixed_term_and_stays_larger():
    assert shared_term_families([FERMION, FERMION_BOSON]) == {"second_quantization"}
    assert shared_term_families([FERMION_BOSON, BOSON, FERMION]) == {"second_quantization"}


def test_pauli_joins_other_qubit_terms_in_the_qubit_family():
    projector = Stub({"qubit"})   # e.g. a future qubit projector
    assert shared_term_families([PAULI, projector]) == {"qubit"}


def test_fermionic_is_not_a_qubit_term():
    with pytest.raises(ValueError, match="do not share a term family"):
        shared_term_families([FERMION, Stub({"qubit"})])


def test_second_quantization_does_not_join_pauli():
    with pytest.raises(ValueError, match="do not share a term family"):
        shared_term_families([BOSON, PAULI])
