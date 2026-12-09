import secrets

import networkx as nx
import numpy as np

from qhat.common.terms.base_term import BaseTerm
from qhat.common.terms.commutation import commutes_function
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.single_pauli_term import SinglePauliTerm


def chromatic_number_greedy(G, strategy="largest_first", interchange=False):
    coloring = nx.greedy_color(G, strategy=strategy, interchange = interchange)
    return max(coloring.values())+1


def chromatic_number_and_coloring_gurobi(G: nx.Graph, time_limit=None, verbose=False):
    """
    Returns (c, coloring) where:
      - c is the chromatic number
      - coloring is a dict: node -> color in {0, ..., c-1}
    """
    # Bounds to speed up the search
    lb = len(nx.approximation.max_clique(G))  # ω(G) lower bound
    greedy = nx.algorithms.coloring.greedy_color(G, strategy="largest_first")
    ub = max(greedy.values()) + 1   # greedy upper bound

    # One global Gurobi environment for params
    env = gp.Env(empty=True)
    if not verbose:
        env.setParam("OutputFlag", 0)
    if time_limit is not None:
        env.setParam("TimeLimit", time_limit)
    env.start()

    def solve_with_K(K: int):
        """Solve model with K available colors. Returns (feasible, coloring_dict_or_None)."""
        m = gp.Model(env=env)
        V = list(G.nodes())

        x = m.addVars(V, range(K), vtype=GRB.BINARY, name="x")  # node-color assignment
        y = m.addVars(range(K), vtype=GRB.BINARY, name="y")     # color used

        # Each node gets exactly one color
        for v in V:
            m.addConstr(gp.quicksum(x[v, k] for k in range(K)) == 1, name=f"onecolor[{v}]")

        # Adjacent nodes cannot share a color
        for u, v in G.edges():
            for k in range(K):
                m.addConstr(x[u, k] + x[v, k] <= 1, name=f"edge[{u},{v},{k}]")

        # Link: if node v uses color k => that color is marked used
        for v in V:
            for k in range(K):
                m.addConstr(x[v, k] <= y[k], name=f"link[{v},{k}]")

        # Symmetry breaking: use colors in order (helps a lot)
        for k in range(K - 1):
            m.addConstr(y[k] >= y[k + 1], name=f"sym[{k}]")

        # Objective: minimize number of used colors within these K
        m.setObjective(gp.quicksum(y[k] for k in range(K)), GRB.MINIMIZE)

        m.optimize()

        if m.Status != GRB.OPTIMAL:
            return False, None

        # Extract chosen color per node
        raw_color = {}
        for v in V:
            chosen = None
            for k in range(K):
                if x[v, k].X > 0.5:
                    chosen = k
                    break
            if chosen is None:
                # Shouldn't happen if optimal, but be safe
                return False, None
            raw_color[v] = chosen

        # Compress colors to 0..c-1 in case some low-probability gap occurs
        # (with symmetry breaking it usually won't, but this guarantees the spec)
        used = sorted(set(raw_color.values()))
        remap = {old: new for new, old in enumerate(used)}
        coloring = {v: remap[k] for v, k in raw_color.items()}

        return True, coloring

    # Binary search on K to find the minimum feasible K
    best_coloring = None
    lo, hi = lb, ub
    while lo <= hi:
        mid = (lo + hi) // 2
        feasible, coloring = solve_with_K(mid)
        if feasible:
            best_coloring = coloring
            hi = mid - 1
        else:
            lo = mid + 1

    if best_coloring is None:
        raise RuntimeError("No coloring found (unexpected).")

    c = max(best_coloring.values()) + 1 if best_coloring else 0
    return c, best_coloring


# Term ordering.  The order of the terms is a choice of the Trotter encoding, not a property of the
# Hamiltonian.  The keys below use only the term interface, so they work for any term type:
# `spectral_norm()` is the size of the term (for a Pauli string, |coefficient|), and
# `operator_key()` is a total order on operators that works across term types.


def _key_ordered(sort_key, reverse=False):
    """Make an ordering function that sorts terms by `sort_key(term)`.

    Python's sort is stable even with `reverse=True` (ties keep their input order), which is why
    descending is not done as a reversed ascending sort.
    """

    def order(terms):
        return sorted(terms, key=sort_key, reverse=reverse)

    return order


def _keep_input_order(terms):
    return list(terms)


def _commutation_graph(terms):
    """Graph on term indices 0..N-1 with an edge i-j when terms i and j are not known to commute.

    Nodes are added in input order first, so the coloring below does not depend on edge order.
    The commutes function is resolved once per distinct pair of term types, not per pair of
    terms, and a missing one raises TypeError for any pair that occurs (even a single one).
    Identity terms must already be removed.  E.g. [XI, ZI, IZ] gives the single edge 0-1.
    """
    graph = nx.Graph()
    graph.add_nodes_from(range(len(terms)))
    types = [type(term) for term in terms]
    distinct_types = set(types)
    edges = []

    if len(distinct_types) == 1:
        if len(terms) >= 2:
            commutes_pair = commutes_function(types[0], types[0])
            for i, term_i in enumerate(terms):
                for j in range(i + 1, len(terms)):
                    if not commutes_pair(term_i, terms[j]):
                        edges.append((i, j))
    else:
        functions = {}  # (type_i, type_j) -> commutes function, filled on first use
        for i, term_i in enumerate(terms):
            type_i = types[i]
            for j in range(i + 1, len(terms)):
                type_pair = (type_i, types[j])
                commutes_pair = functions.get(type_pair)
                if commutes_pair is None:
                    commutes_pair = functions[type_pair] = commutes_function(*type_pair)
                if not commutes_pair(term_i, terms[j]):
                    edges.append((i, j))

    graph.add_edges_from(edges)
    return graph


def _group_evolve_greedy(terms):
    """Order terms in groups of mutually commuting terms, found by greedy graph coloring.

    Colors the graph from `_commutation_graph` with `nx.greedy_color` (default strategy), then
    emits color 0 first, then color 1, and so on.  Within a color the terms come in the order
    greedy_color colored them: most non-commuting partners first, ties in input order.
    E.g. XI, ZI, IZ gives XI, IZ, ZI.
    """
    if not terms:
        return []
    coloring = nx.greedy_color(_commutation_graph(terms))
    groups = [[] for _ in range(max(coloring.values()) + 1)]
    for index, color in coloring.items():
        groups[color].append(terms[index])
    return [term for group in groups for term in group]


def _group_evolve_xyz(terms):
    """Order single Pauli strings as all X-type, then all Y-type, then all Z-type.

    The type of a term is the one kind of non-identity letter in its string (XX is X-type).  A term
    that is not a SinglePauliTerm raises TypeError, and a string with different kinds of letters
    (e.g. XY) raises ValueError.  Within each group the input order is kept.  E.g. the dense
    strings IZ, XI, IX, YI give XI, IX, YI, IZ.
    """
    groups = {"X": [], "Y": [], "Z": []}
    for term in terms:
        if not isinstance(term, SinglePauliTerm):
            raise TypeError(
                f"group_evolve_xyz only works for single Pauli strings (SinglePauliTerm), "
                f"not for {type(term).__name__}.")
        letters = {letter for _, letter in term.pauli_string.to_sparse()}
        if len(letters) != 1:
            raise ValueError(
                f"group_evolve_xyz can only be used when every Pauli string has exactly one "
                f"kind of non-identity letter, but {term.pauli_string} has letters "
                f"{sorted(letters)}.")
        groups[letters.pop()].append(term)
    return groups["X"] + groups["Y"] + groups["Z"]


def _random_order(terms, seed):
    """Return the terms in a uniformly random order drawn from `numpy.random.default_rng(seed)`.

    The same seed and input order give the same result; `seed=None` draws fresh entropy.
    """
    order = np.random.default_rng(seed).permutation(len(terms))
    return [terms[i] for i in order]


def fresh_ordering_seed():
    """Return a new random non-negative integer seed for the "random" ordering.

    A caller can log it so that the ordering can be reproduced later with
    `reorder_terms(terms, "random", seed=seed)`.
    """
    return secrets.randbits(63)


def _check_seed(seed):
    """Raise TypeError unless `seed` is None or an int (not a bool), ValueError if negative."""
    if seed is None:
        return
    if isinstance(seed, bool) or not isinstance(seed, (int, np.integer)):
        raise TypeError(f"The ordering seed must be None or a non-negative integer, not {seed!r}.")
    if seed < 0:
        raise ValueError(f"The ordering seed must be non-negative, not {seed!r}.")


# Ordering method name -> function taking a list of non-identity terms and returning them ordered.
# To add a method that needs nothing else, add an entry here.  A method that uses a random seed
# goes in `_SEEDED_TERM_ORDERING_METHODS` instead, as a function of (terms, seed).
# `None` is the "keep input order" method.  "magnitude" is the same as "magnitude_descending".
_TERM_ORDERING_METHODS = {
    None: _keep_input_order,
    "magnitude_descending": _key_ordered(lambda term: term.spectral_norm(), reverse=True),
    "magnitude_ascending": _key_ordered(lambda term: term.spectral_norm()),
    "magnitude": _key_ordered(lambda term: term.spectral_norm(), reverse=True),
    "lexicographical": _key_ordered(lambda term: term.operator_key()),
    "group_evolve_greedy": _group_evolve_greedy,
    "group_evolve_xyz": _group_evolve_xyz,
}

_SEEDED_TERM_ORDERING_METHODS = {
    "random": _random_order,
}


def reorder_terms(terms, ordering_method, seed=None):
    """Return a new list of the same term objects, ordered by `ordering_method`.

    Identity terms are split off first and appended at the end in their input order, for every
    method (Trotterization pulls the identity out anyway).  The rest are ordered by the method;
    ties keep their input order.  The input is not changed.

    Methods: None (input order), "magnitude_descending" (largest spectral norm first),
    "magnitude_ascending", "magnitude" (same as "magnitude_descending"), "lexicographical"
    (by `operator_key()`), "group_evolve_greedy" (groups of mutually commuting terms, see
    `_group_evolve_greedy`), and "group_evolve_xyz" (single Pauli strings only: X-type, then
    Y-type, then Z-type; see `_group_evolve_xyz`), and "random" (uniformly random order, see
    `_random_order`).  E.g. terms 0.3 XI, -1.2 ZZ, 0.7 IZ with "magnitude" give ZZ, IZ,
    XI.

    `seed` is only used by "random": the same seed and input order reproduce the same order, and
    `seed=None` draws fresh entropy (see `fresh_ordering_seed` for a seed worth logging).

    Raises ValueError for an unknown method, and ValueError if `seed` is given with a method that
    does not use one (this is checked before the seed itself).  For "random", `seed` must be None
    or a non-negative integer: TypeError for anything else (a bool is rejected), ValueError if
    negative.  Raises TypeError if an element is not a `BaseTerm`.
    A method can also reject the given terms: group_evolve_xyz raises TypeError for a term that
    is not a `SinglePauliTerm` and ValueError for a string with more than one kind of
    non-identity letter; group_evolve_greedy raises TypeError if no commutes function is
    registered for a pair of term types present, and ValueError for terms with different numbers
    of qubits.
    """
    if ordering_method not in _TERM_ORDERING_METHODS \
            and ordering_method not in _SEEDED_TERM_ORDERING_METHODS:
        supported = ", ".join(
            repr(name) for name in [*_TERM_ORDERING_METHODS, *_SEEDED_TERM_ORDERING_METHODS])
        raise ValueError(
            f"The Trotter ordering method {ordering_method!r} is not currently supported; "
            f"supported methods are {supported}.")

    if seed is not None and ordering_method not in _SEEDED_TERM_ORDERING_METHODS:
        raise ValueError(
            f"The seed is only used by the \"random\" ordering method, not by "
            f"{ordering_method!r}; use seed=None.")
    _check_seed(seed)

    terms = list(terms)
    for term in terms:
        if not isinstance(term, BaseTerm):
            raise TypeError(f"Can only order Hamiltonian terms (BaseTerm), not {term!r}.")

    identity_terms = [term for term in terms if isinstance(term, IdentityTerm)]
    other_terms = [term for term in terms if not isinstance(term, IdentityTerm)]
    if ordering_method in _SEEDED_TERM_ORDERING_METHODS:
        ordered = _SEEDED_TERM_ORDERING_METHODS[ordering_method](other_terms, seed)
    else:
        ordered = _TERM_ORDERING_METHODS[ordering_method](other_terms)
    return ordered + identity_terms
