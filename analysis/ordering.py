import networkx as nx
from collections import defaultdict

from qhat.common.terms.base_term import BaseTerm
from qhat.common.terms.commutation import commutes_function
from qhat.common.terms.identity_term import IdentityTerm
from qhat.common.terms.single_pauli_term import SinglePauliTerm, pauli_term

# TODO: These functions work on dense Pauli strings (e.g. "XIIYZ") rather than Hamiltonian terms;
#       working on the terms directly would be cleaner, and would let terms that aren't single
#       Pauli strings be reordered too.


def reorder_paulis(pauli_strings, ordering_method):
    """
    Reorder Pauli-string terms for Trotterized time evolution.

    The input is expected to be a mapping from dense Pauli strings to coefficients, for example {"XII": 0.5, "ZZI": -1.2}.
    The returned dictionary contains the same Pauli terms and coefficients, but inserted in the order selected by ordering_method.

    If ordering_method is None, the original input order is preserved.
    """
    pauli_string_list = list(pauli_strings.items())

    # Nothing to reorder; return an empty mapping so callers can still use .items().
    if not pauli_string_list:
        return {}

    # TODO: not a very thorough validation and it's a bit ugly
    if not isinstance(pauli_string_list[0][0], str):
        raise Exception("This method currently only accepts pauli strings written in 'string' format (e.g. XIIYZIX)")

    if ordering_method == None:
        return dict(pauli_string_list)
    elif ordering_method == "magnitude":
        return magnitude(pauli_string_list)
    elif ordering_method == "lexicographical":
        return lexicographical(pauli_string_list)
    elif ordering_method == "group_evolve_xyz":
        return group_evolve_xyz(pauli_string_list)
    elif ordering_method == "group_evolve_greedy":
        return group_evolve_greedy(pauli_string_list)
    else:
        raise Exception(f"The Trotter ordering method {ordering_method} is not currently supported.")


def magnitude(terms):
    """
    Sort by descending spectral norm of the term, which for a Pauli string is |coeff|
    """

    # TODO: These (dense string, coefficient) pairs are rebuilt as terms only to ask for the
    #       norm.  Once ordering works on terms directly, use the term's spectral_norm() without
    #       the round trip.
    def key(t):
        pauli_string, coeff = t
        return pauli_term(pauli_string, coeff).spectral_norm()

    return dict(sorted(terms, key=key, reverse=True))


def lexicographical(terms):
    """
    Sort lexicographically by the term's `operator_key()`: by Pauli string in dense format (e.g.
    XIIYIZ) with I < X < Y < Z, and the identity first.
    """

    # TODO: As in `magnitude`, build the terms once ordering works on terms directly.
    def key(t):
        pauli_string, coeff = t
        return pauli_term(pauli_string, coeff).operator_key()

    return dict(sorted(terms, key=key))


def group_evolve_xyz(terms):
    Xs = []
    Ys = []
    Zs = []
    for term in terms:
        pauli_string = term[0]
        pauli_types = set(pauli_string)  # throw out duplicates to see which pauli types exist (I, X, Y, Z)
        pauli_types.discard("I") # throw out the identity I if it exists in the string
        if len(pauli_types) > 1:
            raise Exception(f"Cannot use this method, group_evolve_xyz can only be used if every pauli term has at most one non-identity pauli type, but this Hamiltonian has the string {pauli_string}")

        if len(pauli_types) == 0:
            Xs.append(term)
            continue
        else:
            pauli_type = list(pauli_types)[0]  # extract the one pauli type

        if pauli_type == "X":
            Xs.append(term)
        elif pauli_type == "Y":
            Ys.append(term)
        elif pauli_type == "Z":
            Zs.append(term)
        else:
            raise Exception(f"Unsupported Pauli type: {pauli_type}. The only allowable Pauli types are I, X, Y, Z.")
        
    return dict(Xs + Ys + Zs)

def group_evolve_greedy(pauli_string_list):
    G = create_commutativity_graph(pauli_string_list, pauli_string_format = "explicit")
    coloring = nx.greedy_color(G)

    pauli_string_groups = defaultdict(list)
    num_groups = max(coloring.values())+1
    for index, color in coloring.items():
        pauli_string_groups[color].append(pauli_string_list[index])

    pauli_string_list_reordered = []
    for i in range(num_groups):
        pauli_string_list_reordered += pauli_string_groups[i]

    return dict(pauli_string_list_reordered)



def is_pauli_commuting(P1, P2, pauli_string_format = "dict"):
    if pauli_string_format == "dict":
        anti_count = True #entrywise, how many pauli matrices anticommute
        for i in (P1.keys() & P2.keys()): #identity commutes with everything
            if P1[i] != P2[i]:
                anti_count = not anti_count
    elif pauli_string_format == "explicit":
        if len(P1) != len(P2):
            raise Exception("Lengths of pauli strings (including identities) must be the same!")
        anti_count = True
        for i in range(len(P1)):
            if P1[i] != "I" and P2[i] != "I" and P1[i] != P2[i]:
                anti_count = not anti_count
            
    return anti_count

def create_commutativity_graph(pauli_strings, pauli_string_format = "dict"):
    G = nx.Graph()


    for i in range(len(pauli_strings)):
        G.add_node(i, pauli=pauli_strings[i])

    edges = []
    for i in range(len(pauli_strings)):
        for j in range(i+1, len(pauli_strings)):
            P1 = pauli_strings[i][0] #the [1] extracts the actual string, discards the coeff
            P2 = pauli_strings[j][0]

            if not is_pauli_commuting(P1, P2, pauli_string_format):
                edges.append((i,j))
    
    G.add_edges_from(edges)

    return G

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
    """Graph on the term indices 0..N-1 with an edge i-j when terms i and j are not known to commute.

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
    greedy_color colored them: most non-commuting partners first, ties in input order (this is
    what the old `group_evolve_greedy` did).  E.g. XI, ZI, IZ gives XI, IZ, ZI.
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

    The type of a term is its one non-identity letter; a string with two different letters (e.g.
    XY) raises ValueError.  Within each group the input order is kept.  E.g. the dense strings
    IZ, XI, IX, YI give XI, IX, YI, IZ.
    """
    groups = {"X": [], "Y": [], "Z": []}
    for term in terms:
        if not isinstance(term, SinglePauliTerm):
            raise TypeError(
                f"group_evolve_xyz only works for single Pauli strings (SinglePauliTerm), "
                f"not for {type(term).__name__}.")
        letters = {letter for _, letter in term.pauli_string.to_sparse()}
        if len(letters) > 1:
            raise ValueError(
                f"group_evolve_xyz can only be used when every Pauli string has at most one "
                f"non-identity letter, but {term.pauli_string} has letters {sorted(letters)}.")
        # A SinglePauliTerm is never the identity (identity terms are split off first), so there
        # is always exactly one letter here.
        groups[letters.pop()].append(term)
    return groups["X"] + groups["Y"] + groups["Z"]


# Ordering method name -> function taking a list of non-identity terms and returning them ordered.
# To add a method, add an entry here.
# `None` is the "keep input order" method.  "magnitude" is an alias of "magnitude_descending", kept
# for backwards compatibility.
_TERM_ORDERING_METHODS = {
    None: _keep_input_order,
    "magnitude_descending": _key_ordered(lambda term: term.spectral_norm(), reverse=True),
    "magnitude_ascending": _key_ordered(lambda term: term.spectral_norm()),
    "magnitude": _key_ordered(lambda term: term.spectral_norm(), reverse=True),
    "lexicographical": _key_ordered(lambda term: term.operator_key()),
    "group_evolve_greedy": _group_evolve_greedy,
    "group_evolve_xyz": _group_evolve_xyz,
}


def reorder_terms(terms, ordering_method):
    """Return a new list of the same term objects, ordered by `ordering_method`.

    Identity terms are split off first and appended at the end in their input order, for every
    method (Trotterization pulls the identity out anyway).  The rest are ordered by the method;
    ties keep their input order.  The input is not changed.

    Methods: None (input order), "magnitude_descending" (largest spectral norm first),
    "magnitude_ascending", "magnitude" (alias of "magnitude_descending"), and "lexicographical"
    (by `operator_key()`), "group_evolve_greedy" (groups of mutually commuting terms, see
    `_group_evolve_greedy`), and "group_evolve_xyz" (single Pauli strings only: X-type, then
    Y-type, then Z-type; see `_group_evolve_xyz`).  E.g. terms 0.3 XI, -1.2 ZZ, 0.7 IZ with
    "magnitude" give ZZ, IZ, XI.

    Raises ValueError for an unknown method and TypeError if an element is not a `BaseTerm`.
    """
    if ordering_method not in _TERM_ORDERING_METHODS:
        supported = ", ".join(repr(name) for name in _TERM_ORDERING_METHODS)
        raise ValueError(
            f"The Trotter ordering method {ordering_method!r} is not currently supported; "
            f"supported methods are {supported}.")

    terms = list(terms)
    for term in terms:
        if not isinstance(term, BaseTerm):
            raise TypeError(f"Can only order Hamiltonian terms (BaseTerm), not {term!r}.")

    identity_terms = [term for term in terms if isinstance(term, IdentityTerm)]
    other_terms = [term for term in terms if not isinstance(term, IdentityTerm)]
    return _TERM_ORDERING_METHODS[ordering_method](other_terms) + identity_terms
