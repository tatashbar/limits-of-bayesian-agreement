"""Check a finite model from the raw definition of the paper (Section 3).

A model is a list of states. Each state is a tuple (B, masses, reports):
B in {0, 1} is the outcome, masses[i] > 0 is the mass of the state under the
prior of agent i (not yet normalized), and reports[i] is the report X_i.

check_model verifies, in the arithmetic of the numbers given (exact for
Fraction or SymPy numbers, to a tolerance for floats or mpmath numbers):
  * every mass is positive;
  * the pairwise cap: on every state, max_i masses[i] <= L * min_j masses[j];
  * every agent has the same total mass (so that one common factor normalizes
    all priors);
  * calibration: for every agent i and every report value x, the sum of
    masses[i] * (B - x) over the states with X_i = x is zero;
  * the guarantee: on every state, max over arrows (i, j) of X_i - X_j is at
    least the target gap.
It returns the normalized model and the smallest directed difference found.
"""


def _is_zero(x, tol):
    if tol is None:
        try:
            import sympy
            if isinstance(x, sympy.Basic):
                return sympy.simplify(x) == 0
        except ImportError:
            pass
        return x == 0
    return abs(x) <= tol


def _nonneg(x, tol):
    if tol is None:
        try:
            import sympy
            if isinstance(x, sympy.Basic):
                return bool(sympy.simplify(x) >= 0)
        except ImportError:
            pass
        return x >= 0
    return x >= -tol


def check_model(states, edges, L, gap, tol=None, same_report=None):
    """Raise AssertionError if a condition fails; return (normalized, gap_found).

    tol=None means exact arithmetic. same_report(x, y) decides whether two
    reports are the same signal (default: equality, or |x-y| <= tol).
    """
    if same_report is None:
        if tol is None:
            same_report = lambda x, y: _is_zero(x - y, None)
        else:
            same_report = lambda x, y: abs(x - y) <= tol
    n = len(states[0][1])
    assert all(len(m) == n and len(X) == n for _, m, X in states)
    for B, m, X in states:
        assert B in (0, 1)
        for v in m:
            assert _nonneg(v, None if tol is None else 0) and not _is_zero(v, tol), 'mass must be positive'
        for i in range(n):
            for j in range(n):
                assert _nonneg(L * m[j] - m[i], tol), 'pairwise cap violated'
        for x in X:
            assert _nonneg(x, tol) and _nonneg(1 - x, tol), 'report outside [0,1]'
    totals = [sum(m[i] for _, m, _ in states) for i in range(n)]
    for i in range(1, n):
        assert _is_zero(totals[i] - totals[0], tol), 'personal totals differ'
    for i in range(n):
        values = []
        for _, _, X in states:
            if not any(same_report(X[i], v) for v in values):
                values.append(X[i])
        for x in values:
            pool = [(B, m[i]) for B, m, X in states if same_report(X[i], x)]
            assert _is_zero(sum(mi * (B - x) for B, mi in pool), tol), ('calibration fails', i, x)
    found = None
    for B, m, X in states:
        best = max(X[i] - X[j] for i, j in edges)
        assert _nonneg(best - gap, tol), 'guarantee fails on a state'
        found = best if found is None else min(found, best)
    T = totals[0]
    normalized = [(B, [v / T for v in m], list(X)) for B, m, X in states]
    return normalized, found


def write_csv(path, states):
    import csv
    n = len(states[0][1])
    with open(path, 'w', newline='', encoding='utf-8') as f:
        out = csv.writer(f)
        out.writerow(['B'] + ['P' + str(i) for i in range(n)] + ['X' + str(i) for i in range(n)])
        for B, m, X in states:
            out.writerow([B] + [str(v) for v in m] + [str(x) for x in X])
