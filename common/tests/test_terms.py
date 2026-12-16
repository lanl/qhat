"""
Tests for the Hamiltonian term types in `common/terms/`.

`TestTermContract` runs against every term type registered in `TERM_EXAMPLES`.  A new term type
should add an entry there (see the `BaseTerm` docstring); `test_every_term_class_is_registered`
fails if it does not.  `TestSinglePauliTerm` and `TestIdentityTerm` hold the tests that are
specific to those types.
"""

import importlib
import inspect
import numbers
import pkgutil

import attrs
import numpy as np
import pytest
from scipy.linalg import expm

from qhat.common import terms as terms_package
from qhat.common.pauli_string import PauliString
from qhat.common.pauli_string_evolution import PauliStringEvolution
from qhat.common.pauli_utils import pauli_string_to_matrix
from qhat.common.terms.base_term import BaseTerm
from qhat.common.terms.fermionic_term import FermionicTerm
from qhat.common.terms.anti_hermitian_binomial_term import AntiHermitianBinomialTerm
from qhat.common.terms.hermitian_binomial_term import HermitianBinomialTerm
from qhat.common.terms.hermitian_monomial_term import HermitianMonomialTerm
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.sign_controlled_fermionic_term import SignControlledFermionicTerm
from qhat.common.terms.single_pauli_term import SinglePauliTerm, pauli_term
from .term_helpers import FakeNonHermitianTerm


# Maps each term class to a function that returns a list of at least two terms that differ from
# each other.  The function is called several times, and separately built terms must compare equal.
# Its keyword arguments are passed on to every constructor (the tests use this to build the terms
# with `with_spectral_data=False`).
TERM_EXAMPLES = {
    SinglePauliTerm: lambda **kw: [
        SinglePauliTerm("XZI", 0.5, **kw),
        SinglePauliTerm("XZI", -0.5, **kw),
        SinglePauliTerm("IYY", 0.5, **kw),
        SinglePauliTerm("IYY", -0.3, **kw),
    ],
    IdentityTerm: lambda **kw: [
        IdentityTerm(3, 0.25, **kw),
        IdentityTerm(3, -0.7, **kw),
        IdentityTerm(2, 0.25, **kw),
    ],
    HermitianMonomialTerm: lambda **kw: [
        HermitianMonomialTerm(4, (0, 2), -1.3, **kw),
        HermitianMonomialTerm(4, (0, 2), 0.45, **kw),
        HermitianMonomialTerm(4, (0, 2), 1.3, **kw),   # cancels the first exactly
        HermitianMonomialTerm(4, (1,), 0.7, **kw),
        HermitianMonomialTerm(3, (1,), 0.7, **kw),
    ],
    HermitianBinomialTerm: lambda **kw: [
        HermitianBinomialTerm(4, (0,), (2,), (1,), 0.8 - 0.6j, **kw),
        HermitianBinomialTerm(4, (0,), (2,), (1,), 0.3 + 0.2j, **kw),
        HermitianBinomialTerm(4, (0,), (2,), (1,), -0.8 + 0.6j, **kw),   # cancels the first
        HermitianBinomialTerm(4, (0,), (2,), (), 0.8 - 0.6j, **kw),
        HermitianBinomialTerm(5, (0,), (2,), (1,), 0.8 - 0.6j, **kw),
    ],
    AntiHermitianBinomialTerm: lambda **kw: [
        AntiHermitianBinomialTerm(4, (0,), (2,), (1,), 0.8 - 0.6j, **kw),
        AntiHermitianBinomialTerm(4, (0,), (2,), (1,), 0.3 + 0.2j, **kw),
        AntiHermitianBinomialTerm(4, (0,), (2,), (1,), -0.8 + 0.6j, **kw),   # cancels the first
        AntiHermitianBinomialTerm(4, (0,), (2,), (), 0.8 - 0.6j, **kw),
        AntiHermitianBinomialTerm(5, (0,), (2,), (1,), 0.8 - 0.6j, **kw),
    ],
    SignControlledFermionicTerm: lambda **kw: [
        SignControlledFermionicTerm(HermitianMonomialTerm(3, (0, 2), -1.3), **kw),
        SignControlledFermionicTerm(HermitianMonomialTerm(3, (0, 2), 1.3), **kw),   # cancels
        SignControlledFermionicTerm(HermitianMonomialTerm(3, (0, 2), 0.45), **kw),
        SignControlledFermionicTerm(HermitianMonomialTerm(3, (0, 2), 0.45), 2, **kw),
        SignControlledFermionicTerm(
            HermitianBinomialTerm(4, (0,), (2,), (1,), 0.8 - 0.6j), **kw),
        SignControlledFermionicTerm(
            HermitianBinomialTerm(4, (0,), (2,), (1,), 0.3 + 0.2j), **kw),
    ],
    # Test-only, so that the contract's checks for non-Hermitian terms run.
    FakeNonHermitianTerm: lambda **kw: [
        FakeNonHermitianTerm("XZI", 0.5j, **kw),
        FakeNonHermitianTerm("XZI", 0.5 + 0.5j, **kw),
        FakeNonHermitianTerm("IYY", 0.5j, **kw),
    ],
}


# Classes whose methods are not implemented yet.  Their contract tests check that the method raises
# NotImplementedError instead.  Remove a class once it supports the method.  The Pauli bridge is
# unsupported for every native term (the plan's decision 3).
NO_PAULI_BRIDGE = (HermitianMonomialTerm, HermitianBinomialTerm, SignControlledFermionicTerm)
NO_EVOLUTION_YET = ()
NO_SIGN_CONTROL_YET = ()
NO_CONTROLLED_EVOLUTION_YET = ()


def _expect_unimplemented(term, call, exempt):
    """If `term` is in `exempt`, check that `call()` raises NotImplementedError and return True."""
    if not isinstance(term, exempt):
        return False
    with pytest.raises(NotImplementedError):
        call()
    return True


def _attribute_names(term):
    if attrs.has(type(term)):
        return [field.name for field in attrs.fields(type(term))]
    return list(vars(term))


def _term_class_keys():
    """(module, qualified name) of every concrete term class defined under `qhat.common.terms`.

    Keyed by name rather than by class, because attrs may leave an unslotted copy of a class
    registered as a subclass until it is garbage collected.
    """
    for module_info in pkgutil.iter_modules(terms_package.__path__):
        importlib.import_module(f"{terms_package.__name__}.{module_info.name}")
    keys, pending = set(), [BaseTerm]
    while pending:
        for subclass in pending.pop().__subclasses__():
            pending.append(subclass)
            if (subclass.__module__.startswith(terms_package.__name__ + ".")
                    and not inspect.isabstract(subclass)):
                keys.add((subclass.__module__, subclass.__qualname__))
    return keys


def test_every_term_class_is_registered():
    registered = {(cls.__module__, cls.__qualname__) for cls in TERM_EXAMPLES}
    missing = _term_class_keys() - registered
    assert not missing, f"Add examples to TERM_EXAMPLES in {__file__} for: {sorted(missing)}"


def test_operator_keys_never_match_across_classes():
    owners = {}
    for cls, make_examples in TERM_EXAMPLES.items():
        for term in make_examples():
            key = term.operator_key()
            assert owners.setdefault(key, cls) is cls, (
                f"{cls.__name__} and {owners[key].__name__} share the combine key {key!r}")


def test_key_ranks_are_distinct_integers():
    owners = {}
    for cls in TERM_EXAMPLES:
        assert isinstance(cls.key_rank, int), f"{cls.__name__}.key_rank must be an integer"
        assert owners.setdefault(cls.key_rank, cls) is cls, (
            f"{cls.__name__} and {owners[cls.key_rank].__name__} share key_rank {cls.key_rank}")


def test_every_term_class_declares_families():
    for cls in TERM_EXAMPLES:
        fams = cls.term_families      # AttributeError here if a class forgot it
        assert fams is None or (isinstance(fams, frozenset) and fams
                                and all(isinstance(f, str) for f in fams)), cls.__name__


def test_fermionic_classes_use_the_reserved_rank_range():
    classes = [cls for cls in TERM_EXAMPLES if issubclass(cls, FermionicTerm)]
    assert classes
    assert all(200 <= cls.key_rank <= 299 for cls in classes)


def test_operator_keys_sort_across_classes():
    terms = [term for make_examples in TERM_EXAMPLES.values() for term in make_examples()]
    keys = sorted(term.operator_key() for term in terms)
    ranks = [key[0] for key in keys]
    assert ranks == sorted(ranks)


class TestTermContract:
    """What every `BaseTerm` must provide, checked for each class in `TERM_EXAMPLES`."""

    @pytest.fixture(params=list(TERM_EXAMPLES), ids=lambda cls: cls.__name__)
    def make_examples(self, request):
        return TERM_EXAMPLES[request.param]

    def test_examples_are_distinct_terms(self, make_examples):
        examples = make_examples()
        assert len(examples) >= 2
        assert all(isinstance(term, BaseTerm) for term in examples)

    def test_equal_when_built_separately(self, make_examples):
        for term, same in zip(make_examples(), make_examples()):
            assert term is not same
            assert term == same
            assert hash(term) == hash(same)

    def test_different_terms_are_not_equal(self, make_examples):
        examples = make_examples()
        for i, term in enumerate(examples):
            for other in examples[i + 1:]:
                assert term != other

    def test_not_equal_to_other_types(self, make_examples):
        for term in make_examples():
            assert term != object()
            assert term != str(term)
            assert term != None  # noqa: E711

    def test_usable_in_sets_and_dicts(self, make_examples):
        examples = make_examples()
        assert len(set(examples + make_examples())) == len(examples)
        lookup = {term: i for i, term in enumerate(examples)}
        assert [lookup[term] for term in make_examples()] == list(range(len(examples)))

    def test_attributes_cannot_be_reassigned(self, make_examples):
        for term in make_examples():
            names = _attribute_names(term)
            assert names
            for name in names:
                with pytest.raises(AttributeError):
                    setattr(term, name, getattr(term, name))
            with pytest.raises(AttributeError):
                term.some_new_attribute = 1

    def test_interface(self, make_examples):
        for term in make_examples():
            num_qubits = term.num_qubits()
            assert isinstance(num_qubits, int) and num_qubits >= 1
            assert isinstance(str(term), str) and str(term)
            assert isinstance(repr(term), str) and repr(term)
            assert isinstance(term.is_hermitian(), bool)

    def test_to_pauli_strings(self, make_examples):
        for term in make_examples():
            if _expect_unimplemented(term, term.to_pauli_strings, NO_PAULI_BRIDGE):
                continue
            if not term.is_hermitian():
                with pytest.raises(ValueError):
                    term.to_pauli_strings()
                continue
            pauli_strings = term.to_pauli_strings()
            assert pauli_strings
            for pauli, coefficient in pauli_strings.items():
                assert isinstance(pauli, PauliString) and pauli.num_qubits == term.num_qubits()
                assert isinstance(coefficient, numbers.Real)

    def test_to_dense_matrix_shape(self, make_examples):
        for term in make_examples():
            matrix = term.to_dense_matrix()
            dimension = 2 ** term.num_qubits()
            assert matrix.shape == (dimension, dimension)

    def test_hermitian_flag_matches_matrix(self, make_examples):
        # Only a one-way check: a term that says it is Hermitian must have a Hermitian matrix.
        for term in make_examples():
            if not term.is_hermitian():
                continue
            matrix = term.to_dense_matrix()
            np.testing.assert_allclose(matrix, matrix.conj().T, atol=1e-12)

    # Evolution operators and sign-controlled terms need a Hermitian term (see `BaseTerm`), so
    # the tests below check them for the Hermitian examples and check that the others raise.

    def test_sign_controlled(self, make_examples):
        for term in make_examples():
            if _expect_unimplemented(term, term.sign_controlled, NO_SIGN_CONTROL_YET):
                continue
            if not term.is_hermitian():
                with pytest.raises(ValueError):
                    term.sign_controlled()
                continue
            signed = term.sign_controlled()
            assert isinstance(signed, BaseTerm)
            assert signed.num_qubits() == term.num_qubits() + 1
            assert signed.is_hermitian()

    def test_evolution_operator(self, make_examples):
        for term in make_examples():
            if _expect_unimplemented(
                    term, lambda: term.generate_evolution_operator(0.3, 1.1), NO_EVOLUTION_YET):
                continue
            if not term.is_hermitian():
                with pytest.raises(ValueError):
                    term.generate_evolution_operator(0.3, 1.1)
                continue
            n = term.num_qubits()
            op = term.generate_evolution_operator(0.3, 1.1)
            registers = {register.name: register for register in op.signature}
            assert registers["q"].total_bits() == n
            assert "ctrl" not in registers
            assert hasattr(op, "control_phase")
            unitary = op.tensor_contract()
            assert unitary.shape == (2**n, 2**n)
            np.testing.assert_allclose(unitary @ unitary.conj().T, np.eye(2**n), atol=1e-10)

    def test_adjoint_evolution_operator(self, make_examples):
        for term in make_examples():
            if _expect_unimplemented(
                    term, lambda: term.generate_evolution_operator(0.3, 1.1, is_adjoint=True),
                    NO_EVOLUTION_YET):
                continue
            if not term.is_hermitian():
                with pytest.raises(ValueError):
                    term.generate_evolution_operator(0.3, 1.1, is_adjoint=True)
                continue
            unitary = term.generate_evolution_operator(0.3, 1.1).tensor_contract()
            adjoint = term.generate_evolution_operator(0.3, 1.1, is_adjoint=True).tensor_contract()
            np.testing.assert_allclose(adjoint, unitary.conj().T, atol=1e-10)

    def test_spectral_data_matches_dense_eigenvalues(self, make_examples):
        for term in make_examples():
            matrix = term.to_dense_matrix()
            if not term.is_hermitian():
                np.testing.assert_allclose(
                    term.spectral_norm(), np.linalg.svd(matrix, compute_uv=False)[0], atol=1e-12)
                continue
            eigenvalues = np.linalg.eigvalsh(matrix)
            lo, hi = eigenvalues[0], eigenvalues[-1]
            np.testing.assert_allclose(term.spectral_norm(), max(abs(lo), abs(hi)), atol=1e-12)
            np.testing.assert_allclose(term.spectral_midpoint(), (hi + lo) / 2, atol=1e-12)
            np.testing.assert_allclose(term.spectral_half_width(), (hi - lo) / 2, atol=1e-12)
            assert term.spectral_data_is_exact()

    def test_spectral_data_relations(self, make_examples):
        for term in make_examples():
            if not term.is_hermitian():
                continue
            norm, midpoint, half_width = (
                term.spectral_norm(), term.spectral_midpoint(), term.spectral_half_width())
            assert half_width >= 0
            assert half_width <= norm
            assert norm == pytest.approx(abs(midpoint) + half_width, abs=1e-14)

    def test_spectral_midpoint_and_half_width_undefined_if_not_hermitian(self, make_examples):
        # Stored or not, the midpoint and half-width of a non-Hermitian term must raise.
        for kwargs in ({}, {"with_spectral_data": False}):
            for term in make_examples(**kwargs):
                if term.is_hermitian():
                    continue
                with pytest.raises(ValueError, match="not Hermitian"):
                    term.spectral_midpoint()
                with pytest.raises(ValueError, match="not Hermitian"):
                    term.spectral_half_width()

    def test_skipping_spectral_data_changes_nothing_observable(self, make_examples):
        with_data = make_examples()
        without_data = make_examples(with_spectral_data=False)
        for full, lazy in zip(with_data, without_data):
            assert full == lazy
            assert hash(full) == hash(lazy)
            assert repr(full) == repr(lazy)
            assert full._stored_spectral_data() is not None
            assert lazy._stored_spectral_data() is None
            assert lazy.spectral_norm() == full.spectral_norm()
            assert lazy.spectral_data_is_exact() == full.spectral_data_is_exact()
            if full.is_hermitian():
                assert lazy.spectral_midpoint() == full.spectral_midpoint()
                assert lazy.spectral_half_width() == full.spectral_half_width()
            else:
                with pytest.raises(ValueError, match="not Hermitian"):
                    lazy.spectral_midpoint()
                with pytest.raises(ValueError, match="not Hermitian"):
                    lazy.spectral_half_width()
            # Computing on demand does not cache the result on the term.
            assert lazy._stored_spectral_data() is None

    def test_operator_key_is_hashable_and_equal_for_equal_terms(self, make_examples):
        for term, same in zip(make_examples(), make_examples()):
            key = term.operator_key()
            hash(key)
            assert key == same.operator_key()

    def test_combine_with(self, make_examples):
        examples = make_examples()
        for i, term in enumerate(examples):
            key = term.operator_key()
            for other in examples[i + 1:]:
                if other.operator_key() != key:
                    continue
                combined = term.combine_with(other)
                if isinstance(combined, IdentityTerm) and not isinstance(term, IdentityTerm):
                    # Exact cancellation of a term that cannot hold zero.
                    assert combined.coefficient == 0.0
                    assert combined.num_qubits() == term.num_qubits()
                else:
                    assert combined.operator_key() == key
                np.testing.assert_allclose(
                    combined.to_dense_matrix(),
                    term.to_dense_matrix() + other.to_dense_matrix(), atol=1e-12)

    def test_examples_include_like_terms(self, make_examples):
        keys = [term.operator_key() for term in make_examples()]
        assert len(keys) > len(set(keys)), "Add a pair of like terms to the examples."

    def test_controlled_evolution_operator(self, make_examples):
        for term in make_examples():
            if _expect_unimplemented(
                    term, lambda: term.generate_evolution_operator(0.3, 1.1, ctrl_values=(1,)),
                    NO_CONTROLLED_EVOLUTION_YET):
                continue
            if not term.is_hermitian():
                with pytest.raises(ValueError):
                    term.generate_evolution_operator(0.3, 1.1, ctrl_values=(1,))
                continue
            n = term.num_qubits()
            op = term.generate_evolution_operator(0.3, 1.1, ctrl_values=(1,))
            registers = {register.name: register for register in op.signature}
            assert registers["q"].total_bits() == n
            assert registers["ctrl"].total_bits() == 1
            assert op.tensor_contract().shape == (2 ** (n + 1), 2 ** (n + 1))


class TestSinglePauliTerm:
    def test_input_formats_give_equal_terms(self):
        dense = SinglePauliTerm("XZI", 0.5)
        from_object = SinglePauliTerm(PauliString.from_dense("XZI"), 0.5)
        sparse = SinglePauliTerm(((0, "X"), (1, "Z")), 0.5, num_qubits=3)
        reordered = SinglePauliTerm(((1, "Z"), (0, "X")), 0.5, num_qubits=3)
        assert dense == from_object == sparse == reordered
        assert len({hash(term) for term in (dense, from_object, sparse, reordered)}) == 1

    def test_sparse_requires_num_qubits(self):
        with pytest.raises(ValueError, match="num_qubits is required"):
            SinglePauliTerm(((0, "X"),), 0.5)

    @pytest.mark.parametrize("identity, kwargs", [
        ("III", {}),
        (PauliString.from_dense("III"), {}),
        ((), {"num_qubits": 3}),
        ({}, {"num_qubits": 3}),
    ], ids=["dense", "PauliString", "sparse", "sparse dict"])
    def test_identity_is_rejected(self, identity, kwargs):
        with pytest.raises(ValueError, match="IdentityTerm"):
            SinglePauliTerm(identity, 2.0, **kwargs)

    def test_operator_key_and_combine_with(self):
        term = SinglePauliTerm("XZI", 0.5)
        like = SinglePauliTerm(((0, "X"), (1, "Z")), -0.25, num_qubits=3)
        assert term.operator_key() == like.operator_key()
        assert term.operator_key() != SinglePauliTerm("XZY", 0.5).operator_key()
        assert term.operator_key() != SinglePauliTerm("XZ", 0.5).operator_key()
        assert term.combine_with(like) == SinglePauliTerm("XZI", 0.25)
        assert term.combine_with(term) == SinglePauliTerm("XZI", 1.0)

    def test_operator_keys_sort_lexicographically_ignoring_coefficients(self):
        strings = ["ZII", "XZI", "IXY", "XXX", "YII", "IIZ"]
        terms = [SinglePauliTerm(s, 0.5 + i) for i, s in enumerate(strings)]
        ordered = sorted(terms, key=lambda term: term.operator_key())
        assert [term.dense_string() for term in ordered] == sorted(strings)

    def test_combine_with_can_give_zero_coefficient(self):
        combined = SinglePauliTerm("XZI", 0.5).combine_with(SinglePauliTerm("XZI", -0.5))
        assert combined == SinglePauliTerm("XZI", 0.0)

    def test_combine_with_rejects_unlike_terms(self):
        term = SinglePauliTerm("XZI", 0.5)
        with pytest.raises(ValueError, match="not like terms"):
            term.combine_with(SinglePauliTerm("IZI", 0.5))
        with pytest.raises(ValueError, match="not like terms"):
            term.combine_with(IdentityTerm(3, 0.5))

    def test_operator_key_differs_from_identity_term(self):
        assert SinglePauliTerm("XZI", 0.5).operator_key() != IdentityTerm(3, 0.5).operator_key()

    @pytest.mark.parametrize("raw, expected", [
        (2, 2.0),
        (np.float64(0.37), 0.37),
        (np.complex128(0.37 + 1e-19j), 0.37),
        (np.array(0.5), 0.5),
    ])
    def test_coefficient_is_stored_as_float(self, raw, expected):
        term = SinglePauliTerm("XZ", raw)
        assert type(term.coefficient) is float
        assert term.coefficient == expected

    @pytest.mark.parametrize("raw, error, match", [
        (0.25j, ValueError, "must be real"),
        (float("nan"), ValueError, "must be finite"),
        (float("inf"), ValueError, "must be finite"),
        (True, TypeError, "real number"),
        ("0.5", TypeError, "real number"),
    ])
    def test_invalid_coefficient_is_rejected(self, raw, error, match):
        with pytest.raises(error, match=match):
            SinglePauliTerm("XZ", raw)

    def test_equality_depends_on_pauli_string_and_coefficient(self):
        term = SinglePauliTerm("XZ", 0.5)
        assert term == SinglePauliTerm("XZ", 0.5)
        assert term != SinglePauliTerm("XZ", 0.25)
        assert term != SinglePauliTerm("ZX", 0.5)
        assert term != ("XZ", 0.5)

    def test_accessors(self):
        term = SinglePauliTerm("XIZ", -0.25)
        assert term.num_qubits() == 3
        assert term.dense_string() == "XIZ"
        assert term.to_pauli_strings() == {PauliString.from_dense("XIZ"): -0.25}
        assert repr(term) == "SinglePauliTerm(XIZ, -0.25)"
        assert "XIZ" in str(term)

    def test_is_hermitian(self):
        assert SinglePauliTerm("XIZ", -0.25).is_hermitian()

    def test_to_dense_matrix(self):
        # A multi-qubit string with a mix of operators and a coefficient that is neither 1 nor
        # symmetric, so a wrong qubit order or a missing/misplaced coefficient shows up.
        term = SinglePauliTerm("XZYI", -0.7)
        np.testing.assert_allclose(
            term.to_dense_matrix(), -0.7 * pauli_string_to_matrix("XZYI"), atol=1e-12)

    @pytest.mark.parametrize("string, coefficient, midpoint, half_width", [
        ("XZY", 0.7, 0.0, 0.7),
        ("XZY", -0.7, 0.0, 0.7),
        ("IIZ", -0.25, 0.0, 0.25),
        ("XZY", 0.0, 0.0, 0.0),
    ])
    def test_spectral_data(self, string, coefficient, midpoint, half_width):
        # The midpoint is always 0, because the identity (the only Pauli string with a nonzero
        # midpoint) is not a SinglePauliTerm; see TestIdentityTerm.
        term = SinglePauliTerm(string, coefficient)
        assert term.spectral_norm() == abs(coefficient)
        assert term.spectral_midpoint() == midpoint
        assert term.spectral_half_width() == half_width
        assert term.spectral_data_is_exact()

    def test_spectral_data_skipped_for_sparse_input(self):
        term = SinglePauliTerm(((0, "X"),), -0.5, num_qubits=2, with_spectral_data=False)
        assert term.spectral_norm() == 0.5
        assert term == SinglePauliTerm("XI", -0.5)

    def test_sign_controlled(self):
        assert SinglePauliTerm("XIZ", -0.25).sign_controlled() == SinglePauliTerm("ZXIZ", 0.25)

    def test_evolution_operator_arguments(self):
        term = SinglePauliTerm("XIZ", -0.25)
        op = term.generate_evolution_operator(
            0.3, 1.1, is_adjoint=True, ctrl_values=(1,), controlled_rotation_method="ancilla")
        assert op == PauliStringEvolution(
            "XIZ", -0.25, 0.3, 1.1, is_adjoint=True, ctrl_values=(1,),
            controlled_rotation_method="ancilla")

    def test_evolution_operator_matrix(self):
        term = SinglePauliTerm("XZ", -0.25)
        unitary = term.generate_evolution_operator(0.3, 1.1).tensor_contract()
        expected = expm(-1j * -0.25 * 0.3 / 1.1 * pauli_string_to_matrix("XZ"))
        np.testing.assert_allclose(unitary, expected, atol=1e-12)


class TestPauliTermFactory:
    @pytest.mark.parametrize("identity, kwargs", [
        ("III", {}),
        (PauliString.from_dense("III"), {}),
        ((), {"num_qubits": 3}),
        ({}, {"num_qubits": 3}),
    ], ids=["dense", "PauliString", "sparse", "sparse dict"])
    def test_identity_gives_identity_term(self, identity, kwargs):
        assert pauli_term(identity, 2.0, **kwargs) == IdentityTerm(3, 2.0)

    @pytest.mark.parametrize("string, kwargs", [
        ("XZI", {}),
        (PauliString.from_dense("XZI"), {}),
        (((0, "X"), (1, "Z")), {"num_qubits": 3}),
        ({0: "X", 1: "Z"}, {"num_qubits": 3}),
    ], ids=["dense", "PauliString", "sparse", "sparse dict"])
    def test_non_identity_gives_single_pauli_term(self, string, kwargs):
        term = pauli_term(string, 0.5, **kwargs)
        assert type(term) is SinglePauliTerm
        assert term == SinglePauliTerm("XZI", 0.5)

    def test_sparse_requires_num_qubits(self):
        with pytest.raises(ValueError, match="num_qubits is required"):
            pauli_term((), 0.5)

    @pytest.mark.parametrize("string", ["III", "XZI"])
    def test_with_spectral_data_is_passed_through(self, string):
        assert pauli_term(string, 0.5)._stored_spectral_data() is not None
        lazy = pauli_term(string, 0.5, with_spectral_data=False)
        assert lazy._stored_spectral_data() is None
        assert lazy == pauli_term(string, 0.5)


class TestIdentityTerm:
    @pytest.mark.parametrize("coefficient", [0.7, -0.7, 0.0])
    def test_spectral_data(self, coefficient):
        term = IdentityTerm(3, coefficient)
        assert term.spectral_norm() == abs(coefficient)
        assert term.spectral_midpoint() == coefficient
        assert term.spectral_half_width() == 0.0
        assert term.spectral_data_is_exact()

    def test_spectral_data_skipped(self):
        term = IdentityTerm(2, -0.5, with_spectral_data=False)
        assert term.spectral_norm() == 0.5
        assert term.spectral_midpoint() == -0.5
        assert term == IdentityTerm(2, -0.5)

    def test_accessors(self):
        term = IdentityTerm(3, -0.25)
        assert term.num_qubits() == 3
        assert term.is_hermitian()
        assert term.to_pauli_strings() == {PauliString.from_dense("III"): -0.25}
        assert repr(term) == "IdentityTerm(3, -0.25)"
        assert str(term).split() == ["-2.500e-01", "III"]

    def test_equality_depends_on_num_qubits_and_coefficient(self):
        term = IdentityTerm(3, 0.5)
        assert term == IdentityTerm(3, 0.5)
        assert term != IdentityTerm(3, 0.25)
        assert term != IdentityTerm(2, 0.5)
        assert term != SinglePauliTerm("XZI", 0.5)

    def test_to_dense_matrix(self):
        np.testing.assert_allclose(
            IdentityTerm(2, -0.7).to_dense_matrix(), -0.7 * np.eye(4), atol=1e-12)

    def test_sign_controlled(self):
        assert IdentityTerm(3, -0.25).sign_controlled() == SinglePauliTerm("ZIII", 0.25)

    def test_evolution_operator_arguments(self):
        term = IdentityTerm(3, -0.25)
        op = term.generate_evolution_operator(
            0.3, 1.1, is_adjoint=True, ctrl_values=(1,), controlled_rotation_method="ancilla",
            omit_control_phase=True)
        assert op == PauliStringEvolution(
            "III", -0.25, 0.3, 1.1, is_adjoint=True, ctrl_values=(1,),
            controlled_rotation_method="ancilla", omit_control_phase=True)
        op = term.generate_evolution_operator(
            0.3, 1.1, ctrl_values=(1, 0), multi_control_method="direct")
        assert op == PauliStringEvolution(
            "III", -0.25, 0.3, 1.1, ctrl_values=(1, 0), multi_control_method="direct")

    def test_evolution_operator_is_only_a_global_phase(self):
        cbloq = IdentityTerm(3, -0.25).generate_evolution_operator(0.3, 1.1).decompose_bloq()
        assert [type(binst.bloq).__name__ for binst in cbloq.bloq_instances] == ["GlobalPhase"]

    def test_controlled_evolution_operator_adds_no_gates_if_control_phase_is_omitted(self):
        op = IdentityTerm(3, -0.25).generate_evolution_operator(
            0.3, 1.1, ctrl_values=(1,), controlled_rotation_method="ancilla",
            omit_control_phase=True)
        assert not list(op.decompose_bloq().bloq_instances)

    def test_evolution_operator_matrix(self):
        unitary = IdentityTerm(2, -0.25).generate_evolution_operator(0.3, 1.1).tensor_contract()
        expected = np.exp(-1j * -0.25 * 0.3 / 1.1) * np.eye(4)
        np.testing.assert_allclose(unitary, expected, atol=1e-12)

    def test_operator_key_and_combine_with(self):
        term = IdentityTerm(3, 0.5)
        assert term.operator_key() == IdentityTerm(3, -0.1).operator_key()
        assert term.operator_key() != IdentityTerm(2, 0.5).operator_key()
        assert term.combine_with(IdentityTerm(3, -0.25)) == IdentityTerm(3, 0.25)
        assert term.combine_with(IdentityTerm(3, -0.5)) == IdentityTerm(3, 0.0)

    def test_operator_key_sorts_before_pauli_terms(self):
        terms = [SinglePauliTerm("IIZ", 1.0), IdentityTerm(3, 1.0), SinglePauliTerm("XII", 1.0)]
        ordered = sorted(terms, key=lambda term: term.operator_key())
        assert ordered[0] == IdentityTerm(3, 1.0)

    def test_combine_with_rejects_unlike_terms(self):
        term = IdentityTerm(3, 0.5)
        with pytest.raises(ValueError, match="not like terms"):
            term.combine_with(IdentityTerm(2, 0.5))
        with pytest.raises(ValueError, match="not like terms"):
            term.combine_with(SinglePauliTerm("XZI", 0.5))

    @pytest.mark.parametrize("num_qubits", [0, -1])
    def test_num_qubits_must_be_positive(self, num_qubits):
        with pytest.raises(ValueError, match="positive integer"):
            IdentityTerm(num_qubits, 0.5)

    @pytest.mark.parametrize("num_qubits", [True, 2.0, "2", None])
    def test_num_qubits_must_be_an_integer(self, num_qubits):
        with pytest.raises(TypeError, match="must be an integer"):
            IdentityTerm(num_qubits, 0.5)

    def test_numpy_integer_num_qubits_is_stored_as_int(self):
        assert type(IdentityTerm(np.int64(3), 0.5).num_qubits()) is int

    @pytest.mark.parametrize("raw, error, match", [
        (0.25j, ValueError, "must be real"),
        (float("nan"), ValueError, "must be finite"),
        (True, TypeError, "real number"),
        ("0.5", TypeError, "real number"),
    ])
    def test_invalid_coefficient_is_rejected(self, raw, error, match):
        with pytest.raises(error, match=match):
            IdentityTerm(3, raw)
