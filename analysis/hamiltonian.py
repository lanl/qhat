import h5py
import json
import logging
import numpy as np
from collections.abc import Mapping
from pathlib import Path
from typing import Any

from openfermion import (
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
from qhat.common.terms.base_term import BaseTerm
from qhat.common.terms.single_pauli_term import SinglePauliTerm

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
    return [SinglePauliTerm(ps, c, num_qubits) for ps, c in pauli_strings.items()]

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
        self._terms = list(terms)
        self._num_qubits = num_qubits
        self._core_operator = core_operator
        self._energy_shift_total = 0.0
        if not self._terms:
            raise ValueError("A Hamiltonian must have at least one term.")
        for term in self._terms:
            # All terms must actually be terms
            if not isinstance(term, BaseTerm):
                raise TypeError("All terms in the Hamiltonian must derive from BaseTerm.")
            # Ensure the number of qubits matches
            # -- They don't _actually_ need to match, because each term could use a subset of the
            #    qubits.  But to simplify the logic, we're just going to require that the number of
            #    qubits match and the consistency check and stitching together of terms is trivial.
            if term.num_qubits() != self._num_qubits:
                raise ValueError(f"Mismatch in number of qubits.  Term {term} has "
                                 f"{term.num_qubits()} qubits but should have {self._num_qubits}.")
    def num_qubits(self):
        """
        The number of qubits that this Hamiltonian operates on.
        """
        return self._num_qubits
    def terms(self):
        """
        Returns an ordered container of the terms in the Hamiltonian.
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
        # -- Summing coefficients per string here is also a form of term combining; see the
        #    "Combining like terms" note in `BaseTerm`.
        pauli_strings = {}
        for term in self._terms:
            term_dict = term.to_pauli_strings()
            for pstr, coeff in term_dict.items():
                pauli_strings[pstr] = pauli_strings.get(pstr, 0) + coeff
        return pauli_strings
    def shift_energy(self, dE):
        """
        Shifts the energy spectrum of the Hamiltonian by shifting the identity term.
        """
        dE = require_real_scalar("energy shift", dE)
        # Track the cumulative shift for analysis corrections
        self._energy_shift_total += dE
        # Update the identity term
        # TODO: This suggests that an identity term type would be useful, especially if we restrict
        #       all other term types to prevent them from being identity.
        # TODO: See also the "Combining like terms" note in `BaseTerm`, which lists the places
        #       that combine terms or special-case the identity.
        # TODO: Does this block suggest that terms need a way to check if we can add two of them
        #       together into a single term?  For example, two Pauli terms can be combined if they
        #       represent the same Pauli string.  Two diagonal operators can probably be trivially
        #       added together.  Not sure if this is a good idea or not, or what the interface
        #       would look like.
        for i, term in enumerate(self._terms):
            if isinstance(term, SinglePauliTerm) and term.pauli_string.to_sparse() == ():
                new_coefficient = term.coefficient + dE
                # Shifting to centre the spectrum cancels the identity coefficient; drop the term
                # when only round-off remains (but never leave the Hamiltonian with no terms).
                cancelled = (abs(new_coefficient)
                             <= DEFAULT_RTOL * max(abs(term.coefficient), abs(dE)))
                if cancelled and len(self._terms) > 1:
                    del self._terms[i]
                else:
                    self._terms[i] = SinglePauliTerm(term.pauli_string, new_coefficient)
                break
        else:
            if dE != 0.0:
                self._terms.insert(0, SinglePauliTerm((), dE, self._num_qubits))
        # TODO: If we can reconstruct the core operator on demand, then we don't need to update it
        #       here, preventing inconsistencies and eliminating the need to worry if it somehow
        #       was set to an invalid value.
        #    -- From Pauli strings, I don't see an easy way to reconstruct the core operator.
        #       However, right now the only two types of core operator are InteractionOperator and
        #       MixedFermionBosonOperator, and it's possible that the second-quantization terms may
        #       store sufficient information to reconstruct those core operators.  If that happens,
        #       then we could decide whether it's better to drop the core operator and reconstruct
        #       it on demand or to keep it in the class.
        if isinstance(self._core_operator, InteractionOperator):
            t0 = self._core_operator.constant + dE
            t1 = self._core_operator.one_body_tensor
            t2 = self._core_operator.two_body_tensor
            self._core_operator = InteractionOperator(t0, t1, t2)
        elif isinstance(self._core_operator, MixedFermionBosonOperator):
            self._core_operator.energy_shift(dE)
        elif self._core_operator is not None:
            raise TypeError(
                "Unable to apply an energy shift a Hamiltonian with core_operator of type "
                f"\"{type(self._core_operator)}\".")
    def total_energy_shift(self) -> float:
        """
        Get the cumulative energy shift applied to this Hamiltonian.

        This is used by analysis functions to correct eigenvalues and errors
        for meaningful comparisons between exact and approximate representations.

        Returns:
            The total energy shift applied via energy_shift() calls
        """
        return self._energy_shift_total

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

    def compute_spectrum_bounds(self):
        """
        An interval (lo, hi) guaranteed to contain every eigenvalue of the Hamiltonian.

        Write H = c I + sum_j H_j, where c collects every identity term and each H_j is a Hermitian
        term.  With K = sum_j |H_j|, M = sum_j midpoint_j and W = sum_j half_width_j (spectral norm,
        midpoint and half-width of each term), every eigenvalue lies in both
            [c - K, c + K]   and   [c + M - W, c + M + W].
        The second interval is never wider than the first, and equals it when every term has a
        symmetric spectrum (such as a Pauli string), so the second is the one returned.  The first
        is only logged, for comparison.  The identity coefficient c is not changed by the midpoint
        shift: the shift is only used inside this computation.

        Like terms are combined before summing, so +P and -P cancel instead of both adding to K.
        Raises ValueError if any term is not Hermitian.
        """
        # The midpoint and half-width are defined only for Hermitian terms, and the interval
        # arithmetic assumes Hermitian terms, which Trotterization requires of every term anyway.
        for term in self._terms:
            if not term.is_hermitian():
                raise ValueError(
                    f"Cannot bound the spectrum because term {term!r} is not Hermitian.")
        # TODO: The identity is currently an ordinary SinglePauliTerm with the empty string, so it
        #       is recognized by type.  It is separated because its norm |c| is replaced by 0 in
        #       the shifted-interval arithmetic: only c is added, with no width.
        identity_coefficient = 0.0
        terms = []
        index_by_key = {}
        for term in self._terms:
            if isinstance(term, SinglePauliTerm) and term.pauli_string.to_sparse() == ():
                identity_coefficient += term.coefficient
                continue
            # Combine like terms, so that e.g. +P and -P cancel instead of both adding to K.
            # TODO: This is one of several places that combine terms, and the general design is
            #       not done yet.  See the "Combining like terms" note in `BaseTerm`.  In
            #       particular, a Hamiltonian from `from_pauli_strings` has already been combined,
            #       so this repeats that work (cheaply, once per analysis).
            key = term.like_term_key()
            if key is None:
                terms.append(term)
                continue
            key = (type(term), key)
            if key in index_by_key:
                i = index_by_key[key]
                terms[i] = terms[i].combined_with(term)
            else:
                index_by_key[key] = len(terms)
                terms.append(term)
        K = sum(term.spectral_norm() for term in terms)
        M = sum(term.spectral_midpoint() for term in terms)
        W = sum(term.spectral_half_width() for term in terms)
        logger.verbose(f"-- number of terms after combining like terms = {len(terms)}")
        logger.verbose(f"-- energy shift = {identity_coefficient}")
        # The norm interval always contains this one, so it is only logged.
        logger.verbose(f"-- norm bounds = [{identity_coefficient - K}, {identity_coefficient + K}]")
        lo = identity_coefficient + M - W
        hi = identity_coefficient + M + W
        logger.verbose(f"-- midpoint/half-width bounds = [{lo}, {hi}]")
        return lo, hi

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
        pauli_terms = [SinglePauliTerm(ps, c, num_qubits) for ps, c in pauli_strings]
        # Different terms can have the same Pauli string (see above).  This washes out once
        # SinglePauliTerm canonicalizes to PauliString, so combine coefficients on that key.
        # TODO: One of several places that combine terms; see the "Combining like terms" note in
        #       `BaseTerm`.  `compute_spectrum_bounds` combines again, by design for now.
        combined = {}
        for term in pauli_terms:
            combined[term.pauli_string] = combined.get(term.pauli_string, 0.0) + term.coefficient
        return cls((SinglePauliTerm(ps, c) for ps, c in combined.items()), num_qubits)
    @classmethod
    def from_fermionic_second_quantization(cls, constant, one_body, two_body, fermion_mapping):
        """
        Construct a Hamiltonian from fermionic second-quantization tensors in the OpenFermion
        convention.  `fermion_mapping` is a name in `fermionic_mapping` or a callable that maps an
        InteractionOperator to a QubitOperator.
        """
        constant, _ = _validate_fermionic_tensors(constant, one_body, two_body)
        if isinstance(fermion_mapping, str):
            fermion_mapping = fermionic_mapping[fermion_mapping]
        operator = InteractionOperator(constant, one_body, two_body)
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

def _construct_second_quantization(config_hamiltonian, f0, f1, f2, bs, fb, integral_convention="openfermion"):
    f1, f2 = _convert_to_openfermion(f1, f2, integral_convention)
    fermion_mapping = config_hamiltonian.fermion_to_qubit_transform
    if bs is None and fb is None:
        # pure-fermion case
        H = Hamiltonian.from_fermionic_second_quantization(f0, f1, f2, fermion_mapping)
        logger.info(f"Fermionic second-quantization Hamiltonian uses {H.num_qubits()} qubits.")
        logger.info(f"Mapped fermionic operators to qubit operators using {fermion_mapping} method.")
        return H
    else:
        # mixed fermion-boson case (currently no pure-boson case)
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
