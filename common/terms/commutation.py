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
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.single_pauli_term import SinglePauliTerm
from qhat.common.terms.first_quantized_terms import CoulombTerm, OneBodySinePotential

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


@register_commutes(OneBodySinePotential, OneBodySinePotential)
def _commutes_sine_potentials(a, b) -> bool:
    return True


@register_commutes(OneBodySinePotential, CoulombTerm)
def _commutes_sine_and_coulomb(a, b) -> bool:
    return True


@register_commutes(CoulombTerm, CoulombTerm)
def _commutes_coulomb_potentials(a, b) -> bool:
    """First-quantized potentials are diagonal in the position basis."""
    return True
