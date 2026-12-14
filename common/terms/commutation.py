"""Whether two Hamiltonian terms commute, dispatched on the pair of term types.

Contract of `commutes(a, b)`: True means the terms PROVABLY commute; False means "not known to
commute" (they may or may not).  It is symmetric: `commutes(a, b) == commutes(b, a)`.  Callers
that need a safe answer (e.g. grouping terms for ordering) can therefore treat False as "do not
assume they commute".

Adding a term type: write a function `(a, b) -> bool` for each pair of types you can decide and
register it with `register_commutes`, once per unordered pair.  A pair with no function raises a
`TypeError` naming both types, rather than guessing.  E.g.

    @register_commutes(SinglePauliTerm, SinglePauliTerm)
    def _commutes_single_pauli(a, b): ...
"""

from typing import Callable, Dict, Tuple

from qhat.common.terms.base_term import BaseTerm
from qhat.common.terms.anti_hermitian_binomial_term import AntiHermitianBinomialTerm
from qhat.common.terms.fermion_expression import commutator
from qhat.common.terms.fermionic_term import FermionicTerm
from qhat.common.terms.hermitian_binomial_term import HermitianBinomialTerm
from qhat.common.terms.hermitian_monomial_term import HermitianMonomialTerm
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.single_pauli_term import SinglePauliTerm

CommutesFunction = Callable[[BaseTerm, BaseTerm], bool]

# One entry per registered (type_a, type_b); the function takes its arguments in that order.
_REGISTRY: Dict[Tuple[type, type], CommutesFunction] = {}


def register_commutes(type_a: type, type_b: type):
    """Decorator registering `function(a, b)` for terms of `type_a` and `type_b`.

    Register each unordered pair once; it is found with the arguments in either order.  Raises
    ValueError if the pair is already registered (in either order).
    """
    def decorator(function: CommutesFunction) -> CommutesFunction:
        if (type_a, type_b) in _REGISTRY or (type_b, type_a) in _REGISTRY:
            raise ValueError(
                f"A commutes function is already registered for "
                f"({type_a.__name__}, {type_b.__name__}).")
        _REGISTRY[(type_a, type_b)] = function
        return function
    return decorator


def commutes_function(type_a: type, type_b: type) -> CommutesFunction:
    """Return the function `f(a, b) -> bool` for terms of types `type_a` and `type_b`.

    It works for `a` of `type_a` and `b` of `type_b`, whichever order the pair was registered in.
    Resolve it once per type pair to avoid the lookup inside a loop over many term pairs.  It does
    not special-case the identity; `commutes` does.  Raises TypeError if the pair has no function.
    """
    function = _REGISTRY.get((type_a, type_b))
    if function is not None:
        return function
    function = _REGISTRY.get((type_b, type_a))
    if function is not None:
        # Same-type pairs never get here, so swapping the arguments is always meaningful.
        return lambda a, b: function(b, a)
    raise TypeError(
        f"No commutes function is registered for the term types {type_a.__name__} and "
        f"{type_b.__name__}.")


def commutes(a: BaseTerm, b: BaseTerm) -> bool:
    """True if terms `a` and `b` provably commute; False if not known to commute (see module)."""
    if isinstance(a, IdentityTerm) or isinstance(b, IdentityTerm):
        return True
    return commutes_function(type(a), type(b))(a, b)


@register_commutes(SinglePauliTerm, SinglePauliTerm)
def _commutes_single_pauli(a: SinglePauliTerm, b: SinglePauliTerm) -> bool:
    """Two Pauli strings commute if an even number of qubits hold different non-identity letters.

    Qubit q anticommutes when a has X-part and b has Z-part there, xor the reverse; Y has both.
    E.g. "XZ" and "ZX" differ on two qubits, so they commute; "XI" and "ZI" differ on one.
    """
    if a.pauli_string.num_qubits != b.pauli_string.num_qubits:
        raise ValueError(
            f"Cannot compare Pauli terms on {a.pauli_string.num_qubits} and "
            f"{b.pauli_string.num_qubits} qubits.")
    return ((a._x_mask & b._z_mask) ^ (a._z_mask & b._x_mask)).bit_count() & 1 == 0


def _active_and_support_masks(term: FermionicTerm) -> Tuple[int, int]:
    """Bit masks (orbitals a term moves particles on, every orbital it touches).

    E.g. B_01 with spectator 2 gives (0b011, 0b111); a density n_0 n_2 gives (0, 0b101).
    """
    active = support = 0
    for word in term.to_fermion_expression().words:
        word_active = word.create | word.annihilate
        active |= word_active
        support |= word_active | word.occupied | word.empty
    return active, support


def _commutes_fermionic(a: FermionicTerm, b: FermionicTerm) -> bool:
    """Native terms commute if neither moves particles on an orbital the other touches, else if
    their exact bracket is zero.

    The first case includes any two densities.  E.g. n_0 and B_12 commute by the first rule;
    B_01 and B_12 do not, and B(1) and B(i) on the same orbitals give a nonzero diagonal.  The
    bracket is exact (see `FermionExpression.is_zero`), so a rounding residue counts as "not
    known to commute".  It never goes through Pauli strings.
    """
    if a.num_qubits() != b.num_qubits():
        raise ValueError(
            f"Cannot compare fermionic terms on {a.num_qubits()} and {b.num_qubits()} qubits.")
    active_a, support_a = _active_and_support_masks(a)
    active_b, support_b = _active_and_support_masks(b)
    if not (active_a & support_b or active_b & support_a):
        return True
    return commutator(a, b).is_zero()


# One function serves every unordered pair of the three native kinds, same-type pairs included.
_NATIVE_KINDS = (HermitianMonomialTerm, HermitianBinomialTerm, AntiHermitianBinomialTerm)
for _index, _type_a in enumerate(_NATIVE_KINDS):
    for _type_b in _NATIVE_KINDS[_index:]:
        register_commutes(_type_a, _type_b)(_commutes_fermionic)
