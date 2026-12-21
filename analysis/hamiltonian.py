import h5py
import json
import logging
import math
import numpy as np
from collections.abc import Mapping
from pathlib import Path
from typing import Any

from openfermion import (
    FermionOperator,
    InteractionOperator,
    QubitOperator,
    bravyi_kitaev,
    jordan_wigner,
)
from openfermion.chem.molecular_data import spinorb_from_spatial

from pyscf import ao2mo, tools

from qhat.analysis.config_types import HamiltonianConfiguration
from qhat.analysis.utils import value
from qhat.common.bosons_binary import BosonicBinaryEncoding
from qhat.common.hermiticity import (
    DEFAULT_RTOL,
    check_hermitian_one_body,
    check_hermitian_two_body,
    real_pauli_coefficients,
    real_pauli_file_coefficients,
    require_real_scalar,
)
from qhat.common.MixedFermionBosonOperator import MixedFermionBosonOperator
from qhat.common.terms.base_term import BaseTerm, shared_term_families
from qhat.common.terms.fermion_encoding import BK, JW, as_encoding
from qhat.common.terms.fermionic_term import FermionicTerm
from qhat.common.terms.hermitian_binomial_term import hermitian_binomial_term
from qhat.common.terms.hermitian_monomial_term import monomial_term
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.single_pauli_term import pauli_term

logger = logging.getLogger(__name__)

# -------------------------------------------------------------------------------------------------

def boson_to_qubit_operator(bosonic_operator, Nmax):
    qubit_op = QubitOperator()
    qubits_per_mode = int(np.ceil(np.log2(Nmax + 1)))

fermionic_mapping = {
    "JW" : jordan_wigner,
    "BK" : bravyi_kitaev,
}
bosonic_mapping = {
    "binary" : BosonicBinaryEncoding,
    #"unary"  : BosonicUnaryEncoding,
}

# -------------------------------------------------------------------------------------------------

def _validate_fermionic_tensors(constant, one_body, two_body):
    """Check second-quantization tensors; return (real constant, number of spin orbitals)."""
    if len(one_body.shape) != 2 or one_body.shape[0] != one_body.shape[1]:
        raise ValueError(f"One-body tensor must be square, got shape {one_body.shape}.")
    num_orbitals = one_body.shape[0]
    if tuple(two_body.shape) != (num_orbitals,) * 4:
        raise ValueError(
            f"Two-body tensor must have shape {(num_orbitals,) * 4}, got {two_body.shape}.")
    constant = require_real_scalar("constant energy term", constant)
    check_hermitian_one_body("one-body tensor", one_body)
    check_hermitian_two_body("two-body tensor", two_body)
    return constant, num_orbitals

def _pauli_terms_from_qubit_operator(qubit_operator, num_qubits):
    # The qubit mappings return complex coefficients (with round-off imaginary parts) when the
    # integrals are complex, even for a Hermitian Hamiltonian; make them real here.
    pauli_strings = real_pauli_coefficients(qubit_operator.terms)
    return [pauli_term(ps, c, num_qubits) for ps, c in pauli_strings.items()]


def _fermionic_terms_to_qubit_operator(terms):
    """Map native fermionic `terms` to one combined OpenFermion `QubitOperator`.

    This is deliberately a private, spectrum-bound-only conversion.  Native fermionic terms do
    not implement the public `to_pauli_strings()` bridge: making that bridge generally available
    would also enable Pauli-only algorithms such as qDRIFT, whose native-term support remains a
    separate design question.

    All non-identity terms must be `FermionicTerm` instances of one encoding; the Hamiltonian
    constructor already enforces that invariant.  A weighted word
        w n_occupied a+_create[0] ... a_annihilate[-1] ... a_annihilate[0]
    is written in OpenFermion's `(orbital, action)` convention, where action 1 creates and 0
    annihilates.  Mapping the *sum* once is important: it lets like Pauli strings from distinct
    native terms cancel before the Pauli interval is formed.
    """
    if not terms:
        raise ValueError("The fermionic Pauli-bound conversion needs at least one term.")
    num_qubits = terms[0].num_qubits()
    fermion_operator = FermionOperator()
    encoding = None
    for term in terms:
        if isinstance(term, IdentityTerm):
            fermion_operator += FermionOperator((), term.coefficient)
            continue
        if not isinstance(term, FermionicTerm):
            raise TypeError(
                "The fermionic Pauli-bound conversion requires only fermionic terms and the "
                f"identity, got {type(term).__name__}.")
        if encoding is None:
            encoding = term.encoding
        elif encoding != term.encoding:
            # This is normally unreachable because `_combine_like_terms` already checks it, but
            # keep this helper independently safe.
            raise ValueError("Fermionic Pauli-bound conversion needs one common encoding.")
        for word in term._weighted_words():
            operators = (
                tuple(operator for p in word.occupied for operator in ((p, 1), (p, 0)))
                + tuple((p, 1) for p in word.create)
                + tuple((p, 0) for p in reversed(word.annihilate))
            )
            fermion_operator += FermionOperator(operators, word.weight)

    if encoding is None:
        raise ValueError("The fermionic Pauli-bound conversion needs at least one fermionic term.")
    if encoding == JW:
        qubit_operator = jordan_wigner(fermion_operator)
    elif encoding == BK:
        # `bravyi_kitaev` otherwise infers its width from the highest occupied orbital.  That is
        # not necessarily this Hamiltonian's register width, and a BK encoding depends on the
        # width even when high orbitals have zero coefficients.
        qubit_operator = bravyi_kitaev(fermion_operator, n_qubits=num_qubits)
    elif encoding.mapping is not None:
        qubit_operator = encoding.mapping(fermion_operator)
    else:
        raise NotImplementedError(
            f"The fermion encoding {encoding.name!r} cannot convert terms to Pauli strings.")
    if not isinstance(qubit_operator, QubitOperator):
        raise TypeError(
            f"Fermion encoding {encoding.name!r} returned {type(qubit_operator).__name__}, "
            "not an OpenFermion QubitOperator.")
    return qubit_operator

# -------------------------------------------------------------------------------------------------

TERM_FAMILIES = ("pauli", "fermionic")

def _sorting_sign(labels, descending=False):
    """The sign of the permutation that sorts `labels` (ascending, or descending), e.g. (3, 0) -> -1."""
    sign = 1
    for i, x in enumerate(labels):
        for y in labels[i + 1:]:
            if (x < y) if descending else (x > y):
                sign = -sign
    return sign

def _directed_word(coefficient, creators, annihilators):
    """
    Reduce `coefficient * a+_c0 a+_c1 ... a_a0 a_a1 ...` (as written) to canonical directed form.

    Returns `(weight, occupied, create, annihilate)`, or None if the word is zero (a repeated
    creator or annihilator).  A label that is both created and annihilated becomes a spectator
    (`occupied`).  The tuples are ascending, as in `WeightedWord`: the word is written with `create`
    ascending and `annihilate` descending, so swapping the tuples gives the reverse.  E.g. a+_0 a+_2 a_2 a_1 is `(1, (2,), (0,), (1,))` and a+_2 a+_0 a_2 a_1
    is `(-1, (2,), (0,), (1,))`.
    """
    if len(set(creators)) < len(creators) or len(set(annihilators)) < len(annihilators):
        return None
    letters = [(p, True) for p in creators] + [(p, False) for p in annihilators]
    occupied = []
    for label in sorted(set(creators) & set(annihilators)):
        i = letters.index((label, True))
        j = letters.index((label, False))
        # Move the annihilator next to its creator, then a+_p a_p is n_p, which commutes with the rest
        if (j - i - 1) % 2:
            coefficient = -coefficient
        del letters[j], letters[i]
        occupied.append(label)
    create = tuple(p for p, is_create in letters if is_create)
    annihilate = tuple(p for p, is_create in letters if not is_create)
    coefficient *= _sorting_sign(create) * _sorting_sign(annihilate, descending=True)
    return coefficient, tuple(sorted(occupied)), tuple(sorted(create)), tuple(sorted(annihilate))

def _collect_directed_words(one_body, two_body):
    """
    The nonzero entries of the tensors reduced to directed words and summed per direction.

    Returns a dict from `(occupied, create, annihilate)` to a pair `(forward, backward)`, where the
    key has the smaller active tuple as `create` and `forward` and `backward` are the summed
    weights of that word and its reverse.  Entries are read once, in written order
    (`one_body[p,q]` is a+_p a_q, `two_body[p,q,r,s]` is a+_p a+_q a_r a_s); the dict keeps the
    order of first appearance.
    """
    collected = {}
    def add(weight, creators, annihilators):
        word = _directed_word(weight, creators, annihilators)
        if word is None:
            return
        weight, occupied, create, annihilate = word
        if annihilate < create:
            key, slot = (occupied, annihilate, create), 1
        else:
            key, slot = (occupied, create, annihilate), 0
        pair = list(collected.get(key, (0, 0)))
        pair[slot] += weight
        collected[key] = tuple(pair)
    for p, q in np.argwhere(one_body != 0):
        add(complex(one_body[p, q]), (int(p),), (int(q),))
    for p, q, r, s in np.argwhere(two_body != 0):
        add(complex(two_body[p, q, r, s]), (int(p), int(q)), (int(r), int(s)))
    return collected

def _fermionic_terms(constant, one_body, two_body, rtol=DEFAULT_RTOL, encoding="JW"):
    """
    Native fermionic terms for validated tensors: the constant, then one term per direction pair.

    A transfer and its reverse must have conjugate weights (a Hermitian input), and one binomial
    with g = (forward + conj(backward)) / 2 stands for both.  A diagonal weight (a spectator
    product) must be real.  Both checks, and the dropping of a net weight of zero, use `rtol`
    times the largest collected weight.  Raises ValueError naming the orbitals otherwise.  Every
    term gets `encoding` ("JW", "BK" or a mapping function; see `FermionEncoding`).
    """
    num_qubits = one_body.shape[0]
    collected = _collect_directed_words(one_body, two_body)
    scale = max((abs(w) for pair in collected.values() for w in pair), default=0.0)
    terms = list(monomial_term(num_qubits, (), constant))
    for (occupied, create, annihilate), (forward, backward) in collected.items():
        if not create:
            if abs(forward.imag) > rtol * scale:
                raise ValueError(
                    f"Diagonal weight {forward} on orbitals {occupied} is not real, so the "
                    f"Hamiltonian is not Hermitian.")
            weight = forward.real
            if abs(weight) > rtol * scale:
                terms.extend(monomial_term(num_qubits, occupied, weight, encoding))
            continue
        if abs(backward - forward.conjugate()) > rtol * scale:
            raise ValueError(
                f"Transfer create {create}, annihilate {annihilate}, occupied {occupied} has "
                f"weight {forward} but its reverse has {backward}, not the conjugate, so the "
                f"Hamiltonian is not Hermitian.")
        amplitude = (forward + backward.conjugate()) / 2
        if abs(amplitude) > rtol * scale:
            terms.extend(hermitian_binomial_term(
                num_qubits, create, annihilate, occupied, amplitude, encoding))
    return terms

# -------------------------------------------------------------------------------------------------

def _combine_like_terms(terms, num_qubits):
    """
    Validate `terms`, combine like terms, and return the result as a tuple.

    Raises TypeError if a term is not a `BaseTerm`, and ValueError if there are no terms, a term
    has the wrong number of qubits, the terms share no term family (`shared_term_families`),
    the fermionic terms use more than one encoding,
    everything cancels, or only the identity remains.  Every term is checked before any are
    combined, even if two would later cancel.

    Like terms (equal `operator_key()`) are summed with `combine_with`, and the sum takes the place
    of the first of them.  A sum is dropped if its spectral norm is at most `DEFAULT_RTOL` times
    the largest norm among the terms that went into it, so +P and -P cancel up to round-off.  A
    non-identity term whose `combine_with` returns an `IdentityTerm` (exact cancellation) leaves its
    group empty, still at its first position with its largest norm; the next like term restarts the
    sum, so A, -A, A gives A.  An empty group at the end is dropped.  The `IdentityTerm`, if any,
    goes first.  See `Hamiltonian.__init__` for the user-facing rules.
    """
    terms = list(terms)
    if not terms:
        raise ValueError("A Hamiltonian must have at least one term.")
    for term in terms:
        # All terms must actually be terms
        if not isinstance(term, BaseTerm):
            raise TypeError("All terms in the Hamiltonian must derive from BaseTerm.")
        # Ensure the number of qubits matches
        # -- They don't _actually_ need to match, because each term could use a subset of the
        #    qubits.  But to simplify the logic, we're just going to require that the number of
        #    qubits match and the consistency check and stitching together of terms is trivial.
        if term.num_qubits() != num_qubits:
            raise ValueError(f"Mismatch in number of qubits.  Term {term} has "
                             f"{term.num_qubits()} qubits but should have {num_qubits}.")
    # All terms must share a family, even a term that later cancels
    shared_term_families(terms)
    # The native terms of one register must share one encoding
    encodings = {term.encoding for term in terms if isinstance(term, FermionicTerm)}
    if len(encodings) > 1:
        raise ValueError(f"Fermionic terms in one Hamiltonian must share a fermion encoding, "
                         f"got {sorted(str(e) for e in encodings)}.")
    # Group like terms.  `groups` is a dict (insertion-ordered, so a group stays where its first
    # term was): operator key -> (combined term so far or None if it cancelled exactly, largest
    # spectral norm among its inputs).
    groups = {}
    for term in terms:
        key = term.operator_key()
        norm = term.spectral_norm()
        if key in groups:
            combined, max_norm = groups[key]
            max_norm = max(max_norm, norm)
            if combined is None:
                groups[key] = (term, max_norm)
            else:
                result = combined.combine_with(term)
                # A non-identity key that combines to an identity is an exact cancellation
                cancelled = isinstance(result, IdentityTerm) and not isinstance(term, IdentityTerm)
                groups[key] = (None if cancelled else result, max_norm)
        else:
            groups[key] = (term, norm)
    # Drop groups that cancelled.  The tolerance is relative to the largest input, so exact
    # cancellation (up to round-off) is dropped but a small real remainder is kept, as in
    # 1e6 - 1e6 + 1.
    kept = [combined for combined, max_norm in groups.values()
            if combined is not None and combined.spectral_norm() > DEFAULT_RTOL * max_norm]
    # The identity commutes with everything, so move it to the front.
    identities = [term for term in kept if isinstance(term, IdentityTerm)]
    others = [term for term in kept if not isinstance(term, IdentityTerm)]
    if not kept:
        raise ValueError("All terms of the Hamiltonian cancel, leaving no terms.")
    if not others:
        raise ValueError("The Hamiltonian is just the identity; it has no other terms.")
    return tuple(identities + others)

# -------------------------------------------------------------------------------------------------

class Hamiltonian:
    """
    The Hamiltonian operator

    A Hamiltonian is represented as a sum of terms.  Each term may itself be non-Hermitian, but the
    overall Hamiltonian is assumed to be Hermitian.  However a detailed hermiticity check would be
    expensive, so the constraint is not guaranteed by this class -- only by the calling sites that
    build a Hamiltonian instance.  The `from_*` classmethods check their inputs; code that calls
    the constructor directly is responsible for passing terms whose sum is Hermitian.  Some methods
    (such as `compute_spectrum_bounds`) additionally need every individual term to be Hermitian and
    raise ValueError otherwise.
    """
    def __init__(self, terms, num_qubits, core_operator=None):
        """
        Construct a Hamiltonian from a collection of terms and a number of qubits (optionally also
        a core operator).

        The Hamiltonian is assumed to be the sum of the terms.  While addition of operators is
        commutative, the order does matter because some methods will transform the terms into
        time-evolution operators that multiply together, and time-evolution operators are not
        commutative under multiplication.
        """
        self._terms = _combine_like_terms(terms, num_qubits)
        self._num_qubits = num_qubits
        self._core_operator = core_operator
    def num_qubits(self):
        """
        The number of qubits that this Hamiltonian operates on.
        """
        return self._num_qubits
    def terms(self):
        """
        Returns the terms in the Hamiltonian as a tuple, in order.
        """
        return self._terms
    def core_operator(self):
        """
        Returns the core operator, which may be needed by downstream algorithms (such as block
        encodings from pyLIQTR).
        """
        # TODO: Do we really need to store the core_operator, or can it be constructed on demand?
        if self._core_operator is None:
            raise ValueError(
                "This Hamiltonian was not generated with a core operator, so requesting the core "
                "operator is an invalid operation.")
        return self._core_operator
    def to_pauli_strings(self):
        # TODO: This is a temporary bridge method to be removed once Pauli-based analyses
        #       (eigenvalue bounds, nested-commutator bounds, etc) are updated to use the term
        #       interface.
        #    -- Currently we require that each individual term's to_pauli_strings verify that the
        #       term is Hermitian, which ultimately guarantees that the Hamiltonian is Hermitian
        #       but is overly restrictive.  However, since this is a temporary bridge method we
        #       ignore that.  I hope to resolve all usage of to_pauli_strings and remove this
        #       bridge method before we ever add a non-Hermitian term type.
        # -- Summing coefficients per string here is a conversion to Pauli strings, not
        #    deduplication; the terms are already combined in `__init__`.
        pauli_strings = {}
        for term in self._terms:
            term_dict = term.to_pauli_strings()
            for pstr, coeff in term_dict.items():
                pauli_strings[pstr] = pauli_strings.get(pstr, 0) + coeff
        return pauli_strings
    def to_dense_matrix(self):
        """
        The sum of the terms as a dense 2^n x 2^n complex matrix, n = `num_qubits()`.

        The matrix takes 4^n entries of memory and nothing here checks the size, so the caller is
        responsible for only asking for it when it fits.
        """
        dimension = 2 ** self._num_qubits
        matrix = np.zeros((dimension, dimension), dtype=np.complex128)
        for term in self._terms:
            matrix += term.to_dense_matrix()
        return matrix

    # TODO: Add a sparse / matrix-free counterpart of to_dense_matrix, for analyses of systems too
    #       large for a dense matrix.  The design (a sparse operator object, or `@` on the term or
    #       Hamiltonian itself) is an open question; see the TODO above `BaseTerm.to_dense_matrix`
    #       in common/terms/base_term.py.  The caller, which knows how large a system it can
    #       handle and what it needs, should choose between the dense and matrix-free versions;
    #       the Hamiltonian should not decide for it.

    @staticmethod
    def _termwise_spectrum_bounds(terms):
        """The midpoint/half-width interval and diagnostic data for already-combined `terms`."""
        # The midpoint and half-width are defined only for Hermitian terms, and the interval
        # arithmetic assumes Hermitian terms, which Trotterization requires of every term anyway.
        for term in terms:
            if not term.is_hermitian():
                raise ValueError(
                    f"Cannot bound the spectrum because term {term!r} is not Hermitian.")
        identity_coefficient = 0.0
        non_identity_terms = []
        for term in terms:
            if isinstance(term, IdentityTerm):
                identity_coefficient = term.coefficient
            else:
                non_identity_terms.append(term)
        K = math.fsum(term.spectral_norm() for term in non_identity_terms)
        M = math.fsum(term.spectral_midpoint() for term in non_identity_terms)
        W = math.fsum(term.spectral_half_width() for term in non_identity_terms)
        return (identity_coefficient + M - W, identity_coefficient + M + W,
                len(non_identity_terms), identity_coefficient, K)

    @staticmethod
    def _log_termwise_spectrum_bounds(label, bounds):
        """Log one termwise spectrum interval and its looser norm interval at verbose level."""
        lo, hi, num_terms, identity_coefficient, K = bounds
        logger.verbose(f"-- {label} number of terms after combining like terms = {num_terms}")
        logger.verbose(f"-- {label} identity coefficient = {identity_coefficient}")
        # The norm interval always contains this one, so it is only logged.
        logger.verbose(
            f"-- {label} norm bounds = "
            f"[{identity_coefficient - K}, {identity_coefficient + K}]")
        logger.verbose(f"-- {label} midpoint/half-width bounds = [{lo}, {hi}]")

    @staticmethod
    def _intersect_spectrum_bounds(left, right):
        """Return the intersection of two certified intervals, rejecting an inconsistent pair."""
        left_lo, left_hi = left
        right_lo, right_hi = right
        for name, lo, hi in (("left", left_lo, left_hi), ("right", right_lo, right_hi)):
            if not np.isfinite(lo) or not np.isfinite(hi) or lo > hi:
                raise ValueError(f"The {name} spectrum bounds are not a finite interval: [{lo}, {hi}].")
        lo, hi = max(left_lo, right_lo), min(left_hi, right_hi)
        if lo <= hi:
            return lo, hi

        # `fsum` makes a numerical disagreement very unlikely, but neither this code nor the
        # OpenFermion transform uses directed rounding.  Treat a few ulps as a rounding guard:
        # intersect the correspondingly outward-expanded intervals, and make the event visible.
        scale = max(1.0, abs(left_lo), abs(left_hi), abs(right_lo), abs(right_hi))
        guard = 32 * np.finfo(float).eps * scale
        if lo - hi <= guard:
            logger.warning(
                "Fermionic and Pauli-string spectrum bounds miss by %g, within the numerical "
                "guard %g; returning their outward-guarded intersection.", lo - hi, guard)
            return lo - guard, hi + guard

        # Correct bounds for one Hamiltonian must overlap.  Do not silently return a union or a
        # midpoint: either would hide a conversion/bounding bug and could cease to be a bound.
        raise ValueError(
            "The fermionic and Pauli-string spectrum bounds do not overlap: "
            f"[{left_lo}, {left_hi}] and [{right_lo}, {right_hi}].")

    def compute_spectrum_bounds(self):
        """
        An interval (lo, hi) guaranteed to contain every eigenvalue of the Hamiltonian.

        Write H = c I + sum_j H_j, where c is the coefficient of the identity term (0 if there is
        none) and each H_j is a Hermitian term.  With K = sum_j |H_j|, M = sum_j midpoint_j and
        W = sum_j half_width_j (spectral norm, midpoint and half-width of each term), every
        eigenvalue lies in both
            [c - K, c + K]   and   [c + M - W, c + M + W].
        The second interval is never wider than the first, and equals it when every term has a
        symmetric spectrum (such as a Pauli string), so the second is the termwise interval.

        For a Pauli Hamiltonian that interval is returned directly.  For a native fermionic
        Hamiltonian, the method also maps the *combined sum* of its fermionic terms to Pauli
        strings, combines like strings, computes the Pauli interval, and returns the intersection
        of the two certified intervals.  The native terms themselves are not changed.

        The constructor has already combined like terms, so +P and -P have cancelled and do not
        both add to K.  Raises ValueError if any term is not Hermitian, or if the two purported
        bounds of a native fermionic Hamiltonian do not overlap.
        """
        native_bounds = self._termwise_spectrum_bounds(self._terms)
        is_native_fermionic = (
            any(isinstance(term, FermionicTerm) for term in self._terms)
            and all(isinstance(term, (FermionicTerm, IdentityTerm)) for term in self._terms)
        )
        if not is_native_fermionic:
            self._log_termwise_spectrum_bounds("Pauli-string", native_bounds)
            return native_bounds[:2]

        self._log_termwise_spectrum_bounds("fermionic-operator", native_bounds)
        fermionic_bounds = native_bounds[:2]
        logger.info(f"-- fermionic-operator eigenenergy bounds = {fermionic_bounds}")

        qubit_operator = _fermionic_terms_to_qubit_operator(self._terms)
        pauli_hamiltonian = Hamiltonian.from_pauli_strings(
            real_pauli_coefficients(qubit_operator.terms), self._num_qubits)
        pauli_bounds_data = self._termwise_spectrum_bounds(pauli_hamiltonian.terms())
        self._log_termwise_spectrum_bounds("converted Pauli-string", pauli_bounds_data)
        pauli_bounds = pauli_bounds_data[:2]
        logger.info(f"-- converted Pauli-string eigenenergy bounds = {pauli_bounds}")

        intersection = self._intersect_spectrum_bounds(fermionic_bounds, pauli_bounds)
        logger.info(f"-- intersected eigenenergy bounds = {intersection}")
        return intersection

    def compute_initial_energy_bounds(
            self,
            config_hamiltonian: HamiltonianConfiguration):
        logger.info("Computing initial energy bounds.")
        Elo0, Ehi0 = self.compute_spectrum_bounds()
        logger.verbose(f"-- computed bounds = [{Elo0}, {Ehi0})")
        EloU = value(config_hamiltonian.lower_bound, float('-inf'))
        EhiU = value(config_hamiltonian.upper_bound, float('inf'))
        Elo1 = max(Elo0, EloU)
        Ehi1 = min(Ehi0, EhiU)
        logger.verbose(f"-- limited bounds = [{Elo1}, {Ehi1})")
        if config_hamiltonian.exact_energy_lower_bound:
            assert config_hamiltonian.lower_bound is not None
            Elo1 = config_hamiltonian.lower_bound
        if config_hamiltonian.exact_energy_upper_bound:
            assert config_hamiltonian.upper_bound is not None
            Ehi1 = config_hamiltonian.upper_bound
        Elo1 = require_real_scalar("lower energy bound", Elo1)
        Ehi1 = require_real_scalar("upper energy bound", Ehi1)
        logger.verbose(f"-- initial bounds = [{Elo1}, {Ehi1})")
        return (Elo1, Ehi1)
    @classmethod
    def from_pauli_strings(cls, pauli_strings, num_qubits):
        if isinstance(pauli_strings, dict):
            return cls.from_pauli_strings(pauli_strings.items(), num_qubits)
        # from here we assume that pauli_strings is a collection of (pauli string, coefficient)
        return cls([pauli_term(ps, c, num_qubits) for ps, c in pauli_strings], num_qubits)
    @classmethod
    def from_fermionic_second_quantization(
            cls, constant, one_body, two_body, fermion_mapping, *, term_family="pauli"):
        """
        Construct a Hamiltonian from fermionic second-quantization tensors in the OpenFermion
        convention.  `fermion_mapping` is a name in `fermionic_mapping` or a callable that maps an
        InteractionOperator to a QubitOperator.

        `term_family` is "pauli" (the default: map to Pauli strings with `fermion_mapping`) or
        "fermionic" (native terms: one `IdentityTerm` for the constant, then monomials and Hermitian
        binomials, in order of first appearance in the tensors).  Native terms use the
        occupation basis; `fermion_mapping` ("JW", "BK" or a callable) becomes the terms'
        `encoding`, which their matrices and circuits use (a callable has neither; see
        `FermionEncoding`).  Either way the validated InteractionOperator is kept as the core
        operator.
        """
        if term_family not in TERM_FAMILIES:
            raise ValueError(
                f"term_family must be one of {TERM_FAMILIES}, got {term_family!r}.")
        constant, _ = _validate_fermionic_tensors(constant, one_body, two_body)
        if term_family == "fermionic":
            if isinstance(fermion_mapping, str) and fermion_mapping not in fermionic_mapping:
                raise ValueError(f"Unknown fermion mapping {fermion_mapping!r}; "
                                 f"expected one of {tuple(fermionic_mapping)}.")
        elif isinstance(fermion_mapping, str):
            fermion_mapping = fermionic_mapping[fermion_mapping]
        operator = InteractionOperator(constant, one_body, two_body)
        if term_family == "fermionic":
            terms = _fermionic_terms(constant, np.asarray(one_body), np.asarray(two_body),
                                     encoding=as_encoding(fermion_mapping))
        else:
            terms = _pauli_terms_from_qubit_operator(fermion_mapping(operator), operator.n_qubits)
        return cls(terms, operator.n_qubits, core_operator=operator)
    @classmethod
    def from_fermion_boson_second_quantization(
            cls, constant, one_body, two_body, boson_number_coefficient, interaction,
            fermion_mapping, boson_mapping, max_bosons_per_state):
        """
        Construct a Hamiltonian from mixed fermion-boson second-quantization tensors.  The
        fermionic tensors are in the OpenFermion convention, and `interaction` has shape
        (Nf, Nf, Nb).  `fermion_mapping` is a name in `fermionic_mapping` or a callable;
        `boson_mapping` is a name in `bosonic_mapping` (which uses `max_bosons_per_state`) or an
        encoding object.
        """
        constant, num_orbitals = _validate_fermionic_tensors(constant, one_body, two_body)
        if (len(interaction.shape) != 3
                or tuple(interaction.shape[:2]) != (num_orbitals, num_orbitals)
                or interaction.shape[2] == 0):
            raise ValueError(
                f"Fermion-boson interaction tensor must have shape ({num_orbitals}, "
                f"{num_orbitals}, Nb) with Nb > 0, got {interaction.shape}.")
        boson_number_coefficient = require_real_scalar(
            "bosonic number coefficient", boson_number_coefficient)
        for n in range(interaction.shape[2]):
            check_hermitian_one_body(
                f"fermion-boson interaction tensor [:,:,{n}]", interaction[:, :, n])
        if isinstance(fermion_mapping, str):
            fermion_mapping = fermionic_mapping[fermion_mapping]
        if isinstance(boson_mapping, str):
            if max_bosons_per_state is None:
                raise ValueError("Maximum bosons per state is required for a bosonic mapping.")
            boson_mapping = bosonic_mapping[boson_mapping](max_bosons_per_state)
        operator = MixedFermionBosonOperator(
            constant, one_body, two_body, boson_number_coefficient, interaction)
        operator.set_fermionic_encoding(fermion_mapping)
        operator.set_bosonic_encoding(boson_mapping)
        terms = _pauli_terms_from_qubit_operator(
            operator.generate_qubit_operator(), operator.num_qubits())
        return cls(terms, operator.num_qubits(), core_operator=operator)

# -------------------------------------------------------------------------------------------------

def _convert_to_openfermion(f1in, f2in, integral_convention):
    if integral_convention == "openfermion":
        # no conversion needed
        return (f1in, f2in)
    elif integral_convention == "chemist_spatial" or integral_convention == "chemist_spin":
        # absorb factor of 0.5 and reorder indices chemist -> physicist
        f2trans = 0.5 * f2in.transpose(0, 2, 3, 1)
        # transform from spatial to spin orbitals, if needed
        if integral_convention == "chemist_spatial":
            f1, f2 = spinorb_from_spatial(f1in, f2trans)
        else:
            f1, f2 = (f1in, f2trans)
        return (f1, f2)
    else:
        raise ValueError(f"Invalid integral_convention '{integral_convention}'")

# -------------------------------------------------------------------------------------------------

def _term_family_setting(config_hamiltonian):
    """The user's `term_family`, or "pauli" when unset.  An unknown value is an error, so the
    mixed fermion-boson branch cannot ignore it."""
    term_family = config_hamiltonian.term_family
    if term_family is None:
        return "pauli"
    if term_family not in TERM_FAMILIES:
        raise ValueError(f"term_family must be one of {TERM_FAMILIES}, got {term_family!r}.")
    return term_family

def _construct_second_quantization(config_hamiltonian, f0, f1, f2, bs, fb, integral_convention="openfermion"):
    f1, f2 = _convert_to_openfermion(f1, f2, integral_convention)
    fermion_mapping = config_hamiltonian.fermion_to_qubit_transform
    term_family = _term_family_setting(config_hamiltonian)
    if bs is None and fb is None:
        # pure-fermion case
        H = Hamiltonian.from_fermionic_second_quantization(
            f0, f1, f2, fermion_mapping, term_family=term_family)
        logger.info(f"Fermionic second-quantization Hamiltonian uses term family \"{term_family}\" "
                    f"and {H.num_qubits()} qubits.")
        if term_family == "pauli":
            logger.info(f"Mapped fermionic operators to qubit operators using {fermion_mapping} method.")
        else:
            logger.info(f"Native fermionic terms use the {as_encoding(fermion_mapping)} "
                        f"encoding for matrices and circuits.")
        return H
    else:
        # mixed fermion-boson case (currently no pure-boson case)
        if term_family == "fermionic":
            raise ValueError(
                "term_family=\"fermionic\" is not supported for mixed fermion-boson input. "
                "Use term_family=\"pauli\", or remove the bosonic terms.")
        if bs is None or fb is None:
            raise ValueError(
                    "Second-quantization Hamiltonians with bosons must provide both the "
                    "bosonic scalar term and the fermion-boson interaction term.")
        if config_hamiltonian.max_bosons_per_state is None:
            raise ValueError(
                "Hamiltonian includes bosons but user did not specify maximum bosons per state.")
        boson_mapping = config_hamiltonian.boson_to_qubit_transform
        max_bosons = config_hamiltonian.max_bosons_per_state
        H = Hamiltonian.from_fermion_boson_second_quantization(
                f0, f1, f2, bs, fb, fermion_mapping, boson_mapping, max_bosons)
        logger.info(
            f"Mixed fermionic-bosonic second-quantization Hamiltonian uses {H.num_qubits()} qubits.")
        logger.info(f"Mapped fermionic operators to qubit operators using {fermion_mapping} method.")
        logger.info(f"Mapped bosonic operators to qubit operators using {boson_mapping} method "
                    f"with {max_bosons} maximum bosons per state.")
        return H

# -------------------------------------------------------------------------------------------------

def load_hdf5(config_hamiltonian: HamiltonianConfiguration):
    filename = config_hamiltonian.filename
    integral = config_hamiltonian.integral_convention
    logger.info(f"Loading second-quantization Hamiltonian from HDF5 file \"{filename}\".")
    logger.info(f"Using integral_convention field '{integral}'")
    data = h5py.File(filename)
    f0 = 0      # Currently don't support constant terms in HDF5
    dset1 = _get_any_of(data, ["one_body_integrals", "1e"])
    dset2 = _get_any_of(data, ["two_body_integrals", "2e"])
    # convert HDF5 datasets to numpy arrays
    f1 = np.array(dset1, dtype='float64')
    f2 = np.array(dset2, dtype='float64')
    bs = None   # Currently don't support bosons in HDF5
    fb = None   # Currently don't support bosons in HDF5
    return _construct_second_quantization(config_hamiltonian, f0, f1, f2, bs, fb, integral)

# -------------------------------------------------------------------------------------------------

_no_argument = object()

def _get_any_of(data: Mapping[str, np.ndarray], keys: list[str], as_scalar: bool = False, default: Any = _no_argument) -> Any:
    """Return data[k] for any k in keys for which that value is defined.
    Raise KeyError on failure unless a default value is provided.  If
    as_scalar is True, extract a scalar from a 0-D array."""

    # Try each key in turn.
    for k in keys:
        try:
            v = data[k]
            return v[()] if as_scalar else v
        except KeyError:
            pass

    # No keys were found.  Return None if the value is optional, otherwise
    # a KeyError.
    if default is not _no_argument:
        return default
    raise KeyError(f"failed to find any of the keys {keys}")

# -------------------------------------------------------------------------------------------------

def load_numpy(config_hamiltonian: HamiltonianConfiguration):
    filename = config_hamiltonian.filename
    integral = config_hamiltonian.integral_convention
    logger.info(f"Loading second-quantization Hamiltonian from file \"{filename}\".")
    logger.info(f"Using integral_convention field '{integral}'")
    data = np.load(filename)
    f0 = _get_any_of(data, ["constant", "ecore"], as_scalar=True, default=0.0)
    f1 = _get_any_of(data, ["one_body", "h1e"])
    f2 = _get_any_of(data, ["two_body", "eri"])
    bs = _get_any_of(data, ["bosonic_scalar"], default=None)
    fb = _get_any_of(data, ["fb_interaction"], default=None)
    return _construct_second_quantization(config_hamiltonian, f0, f1, f2, bs, fb, integral)

# -------------------------------------------------------------------------------------------------

def load_fci(config_hamiltonian: HamiltonianConfiguration):
    filename = config_hamiltonian.filename
    logger.info(f"Loading second-quantization Hamiltonian from file \"{filename}\".")
    logger.info(f"Ignoring integral_convention field and using chemist_spatial.")
    data = tools.fcidump.read(filename)

    n = data['NORB']
    f0 = data['ECORE']

    # check that f1 has correct shape
    f1 = data['H1']
    if f1.shape != (n, n):
        raise ValueError(f"Incorrect f1 shape {f1.shape}. "
                         f"f1 shape should be ({n}, {n}).")

    # reader returns a packed f2 - unpack it here
    f2packed = data['H2']
    f2 = ao2mo.restore('s1', f2packed, n)

    # check that f2 has correct shape
    if f2.shape != (n, n, n, n):
        raise ValueError(f"Incorrect f2 shape {f2.shape}. "
                         f"f2 shape should be ({n}, {n}, {n}, {n}).")

    return _construct_second_quantization(config_hamiltonian, f0, f1, f2, None, None, "chemist_spatial")

# -------------------------------------------------------------------------------------------------

def load_hamlib_hdf5(config_hamiltonian: HamiltonianConfiguration):
    """
    Load Pauli string Hamiltonian from HamLib HDF5 file format.

    HamLib format stores operators as UTF-8 strings in the OpenFermion QubitOperator format:
    (coefficient+0j) [pauli_string] +

    Example: (1.5+0j) [X0 Z3] +\n(-0.5+0j) [Y1 Y2] +
    """
    filename = config_hamiltonian.filename
    logger.info(f"Loading HamLib HDF5 Hamiltonian from file \"{filename}\".")

    # Determine the HDF5 key/path - user can specify it or we'll try to find it
    hdf5_key = getattr(config_hamiltonian, 'hdf5_key', None)

    with h5py.File(filename, 'r') as f:
        # If no key specified, try to auto-detect
        if hdf5_key is None:
            # Get all dataset keys
            all_keys = []
            def collect_keys(name, obj):
                if isinstance(obj, h5py.Dataset):
                    all_keys.append(name)
            f.visititems(collect_keys)

            if len(all_keys) == 0:
                raise ValueError(f"No datasets found in HDF5 file \"{filename}\".")
            elif len(all_keys) == 1:
                hdf5_key = all_keys[0]
                logger.info(f"Auto-detected HDF5 key: \"{hdf5_key}\"")
            else:
                raise ValueError(
                    f"Multiple datasets found in HDF5 file. Please specify hdf5_key. "
                    f"Available keys: {all_keys}")

        # Load the dataset
        dataset = f[hdf5_key]

        # Read metadata if available (HamLib v1.1+)
        metadata = dict(dataset.attrs.items()) if hasattr(dataset, 'attrs') else {}
        if metadata:
            logger.info(f"HamLib metadata: {metadata}")

        # Read the Pauli string data as UTF-8
        hamlib_string = dataset[()].decode("utf-8")

    # Parse the HamLib format
    # Format: (coefficient+0j) [pauli_ops] +\n
    numq = 0
    pauli_dict = {}

    # Split into individual terms (separated by ' +\n')
    terms = hamlib_string.strip().split(' +\n')

    for term_str in terms:
        term_str = term_str.strip()
        if not term_str:
            continue

        # Find the coefficient part (between parentheses)
        paren_end = term_str.find(')')
        if paren_end == -1:
            raise ValueError(f"Invalid HamLib format: missing ')' in term: {term_str}")

        coef_str = term_str[1:paren_end]  # Extract content between ( )
        coefficient = complex(coef_str)

        # Find the Pauli string part (between brackets)
        bracket_start = term_str.find('[', paren_end)
        bracket_end = term_str.find(']', bracket_start)

        if bracket_start == -1 or bracket_end == -1:
            raise ValueError(f"Invalid HamLib format: missing brackets in term: {term_str}")

        pauli_str = term_str[bracket_start+1:bracket_end].strip()

        # Parse the sparse Pauli string (reusing existing logic)
        pauli_tokens = pauli_str.split() if pauli_str else []
        sparse_pauli = tuple()

        for token in pauli_tokens:
            op = token[0]  # Pauli operator: X, Y, or Z
            idx = int(token[1:])  # Qubit index
            numq = max(numq, idx + 1)
            sparse_pauli = (*sparse_pauli, (idx, op))

        pauli_dict[sparse_pauli] = coefficient

    pauli_dict = real_pauli_file_coefficients(pauli_dict)

    logger.info(f"Loaded {len(pauli_dict)} Pauli terms on {numq} qubits.")

    return Hamiltonian.from_pauli_strings(pauli_dict, numq)

# -------------------------------------------------------------------------------------------------

def load_pauli(config_hamiltonian: HamiltonianConfiguration):
    filename = config_hamiltonian.filename
    logger.info(f"Loading Pauli string Hamiltonian from file \"{filename}\".")
    extension = Path(filename).suffix[1:]  # Remove leading dot.

    # Check for HamLib HDF5 format
    if extension in ["h5", "hdf5"]:
        return load_hamlib_hdf5(config_hamiltonian)
    elif extension in ["txt", "dat"]:
        fmt = None
        numq = 0
        pauli_dict = dict()
        with open(filename, 'r') as file:
            for line in file:
                line = line.strip()
                if not line or line[0] == "#":
                    continue
                idx = line.find(' ')
                coef_str = line[:idx].strip()
                pauli = line[idx+1:].strip()
                if pauli[0] == '[':
                    if fmt is not None and fmt != "sparse":
                        raise ValueError("Inconsistent Pauli string file format.")
                    fmt = "sparse"
                    coefficient = complex(coef_str[1:-1])
                    if pauli[-1] == '+':
                        pauli = pauli[:pauli.rfind(']')+1]
                    pauli = pauli[1:-1]
                    pauli_tokens = pauli.split()
                    sparse_pauli = tuple()
                    for token in pauli_tokens:
                        op = token[0]
                        idx = int(token[1:])
                        numq = max(numq, idx+1)
                        sparse_pauli = (*sparse_pauli, (idx, op))
                    pauli_dict[sparse_pauli] = coefficient
                else:
                    if fmt is not None and fmt != "dense":
                        raise ValueError("Inconsistent Pauli string file format.")
                    fmt = "dense"
                    coefficient = complex(coef_str)
                    if numq != 0 and len(pauli) != numq:
                        raise ValueError("Inconsistent dense Pauli string length.")
                    numq = len(pauli)
                    pauli_dict[pauli] = coefficient
        pauli_dict = real_pauli_file_coefficients(pauli_dict)
        return Hamiltonian.from_pauli_strings(pauli_dict, numq)
    elif extension == "json":
        with open(filename, 'r') as file:
            data = json.load(file)

        # Validate structure
        if "n_qubits" not in data:
            raise ValueError("JSON Pauli file must contain 'n_qubits' field.")
        if "terms" not in data:
            raise ValueError("JSON Pauli file must contain 'terms' field.")

        numq = data["n_qubits"]
        pauli_dict = dict()

        for term in data["terms"]:
            if "ops" not in term or "coeff" not in term:
                raise ValueError("Each term must have 'ops' and 'coeff' fields.")

            # Convert ops list to sparse tuple format
            # ops is list of [index, operator] pairs
            sparse_pauli = tuple((idx, op) for idx, op in term["ops"])
            coefficient = term["coeff"]

            # Convert to complex for validation
            if isinstance(coefficient, (int, float)):
                coefficient = complex(coefficient)
            elif isinstance(coefficient, complex):
                pass
            else:
                raise ValueError(f"Coefficient must be numeric, got {type(coefficient)}.")

            pauli_dict[sparse_pauli] = coefficient

        pauli_dict = real_pauli_file_coefficients(pauli_dict)

        return Hamiltonian.from_pauli_strings(pauli_dict, numq)
    else:
        raise ValueError(
            f"Invalid file extension for loading a Pauli string file: \"{extension}\".")

# -------------------------------------------------------------------------------------------------

# TODO: Scott and I have both spent time chasing down the types of different things for a variety
#       of reasons.  If we can get this code to the point where it always returns the same type
#       regardless of the options passed in, then we should annotate the return type.  If it turns
#       out multiple different Python types can be returned from this function because of reliance
#       on duck typing, then any annotation would at best be a comment listing the different types,
#       and that may or may not be as useful.
#           `-> tuple[???,???]`
def get_physical_hamiltonian(config_hamiltonian: HamiltonianConfiguration):

    logger.info("Beginning `get_physical_hamiltonian()` function.")

    if config_hamiltonian.source == "numpy":
        return load_numpy(config_hamiltonian)
    elif config_hamiltonian.source == "hdf5":
        return load_hdf5(config_hamiltonian)
    elif config_hamiltonian.source == "pauli":
        return load_pauli(config_hamiltonian)
    elif config_hamiltonian.source == "fci":
        return load_fci(config_hamiltonian)
    else:
        raise ValueError(f"Invalid Hamiltonian source \"{config_hamiltonian.source}\".")
