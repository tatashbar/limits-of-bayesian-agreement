"""Exact checks for the directed triangle (Theorem 6.1, Proposition 6.2, Table 3).

SymPy arithmetic in Q(sqrt 2). For L in {3, 4, 10, 100} (all above 1 + sqrt 2):
  * the identities of Step 1 of the proof: 0 < h < 1/(2L+1) < p, w < 1/2,
    J p^2 = 1 - w, and that the cleared price polynomial
    L t + J t (w - t) - (1 - w) is <= 0 on [0, w] with its only zero at t = p;
  * the twelve-state model of Step 3 (Table 3), from the raw definition:
    positive masses, pairwise cap, equal totals, calibration, gap 1 - p - h
    on every state.
For L in {1, 2, 12/5} (at most 1 + sqrt 2) the two-state chain model of
Proposition 6.2 and the inequality J w <= L used in its proof.
Finally the incidence step of the necessity argument (Step 4): among the
twelve (role, label) requirements, no nonempty proper subset is closed under
the implications "a wrong occurrence forces the listed correct occurrences,
and a correct occurrence forces a wrong occurrence of the same role and
label"; this enumerates all 4095 nonempty subsets.
Writes results/triangle_L4.csv (the twelve states at L = 4, 20 digits).
"""
import sympy as sp
from itertools import combinations
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from model_check import check_model, write_csv

RESULTS = Path(__file__).resolve().parent.parent / 'results'
RESULTS.mkdir(exist_ok=True)
EDGES = [(0, 1), (1, 2), (2, 0)]
t = sp.Symbol('t')


def q(x):
    return x / (1 - x)


def triangle(L):
    L = sp.nsimplify(L)
    J = 2 * L**2 - L - 1
    p = (sp.sqrt(2) * L - 1) / J
    h = p - L / J
    w = p + h
    d = 1 - w
    assert sp.simplify(J * p**2 - d) == 0
    assert 0 < h < 1 / (2 * L + 1) < p and w < sp.Rational(1, 2)
    poly = sp.expand(L * t + J * t * (w - t) - d)
    # concave quadratic with value 0 at t = p and zero derivative there
    assert sp.simplify(poly.subs(t, p)) == 0 and sp.simplify(sp.diff(poly, t).subs(t, p)) == 0
    assert sp.Poly(poly, t).LC() < 0
    rho = sp.nsimplify(sp.simplify(L * q(h)))
    states = []
    for i in range(3):
        j = (i + 1) % 3
        l = (i + 2) % 3
        # (outcome, label of the wrong role, base mass)
        for B, lab, mass in [(0, p, sp.Integer(1)), (1, p, sp.Integer(1)), (0, h, rho), (1, h, rho)]:
            other = w - lab                       # partner label
            X = [None] * 3
            if B == 0:                            # high role H_i wrong
                X[i] = 1 - lab; X[j] = other; X[l] = p
                wrong = i
            else:                                 # low role Q_j wrong
                X[i] = 1 - other; X[j] = lab; X[l] = 1 - p
                wrong = j
            m = [L * mass] * 3
            m[wrong] = mass
            states.append((B, m, [sp.simplify(x) for x in X]))
    normalized, g = check_model(states, EDGES, L, d)
    assert sp.simplify(g - d) == 0 and len(states) == 12
    return normalized, d


for L in [3, 4, 10, 100]:
    model, d = triangle(L)
    print('triangle L=%s: 12 states verified, gap = %s = %.12f' % (L, sp.nsimplify(d), float(d)))
    if L == 4:
        assert sp.simplify(d - (33 - 8 * sp.sqrt(2)) / 27) == 0
        rows = [(B, [sp.N(v, 20) for v in m], [sp.N(x, 20) for x in X]) for B, m, X in model]
        write_csv(RESULTS / 'triangle_L4.csv', rows)

# Proposition 6.2: L <= 1 + sqrt 2, two-state chain model with gap L/(1+L).
for L in [sp.Integer(1), sp.Integer(2), sp.Rational(12, 5)]:
    hi, lo = L / (1 + L), 1 / (1 + L)
    w = 1 / (1 + L)
    J = 2 * L**2 - L - 1
    assert J * w <= L
    st = [(1, [hi, hi, lo], [hi, sp.Integer(1), lo]), (0, [lo, lo, hi], [hi, sp.Integer(0), lo])]
    _, g = check_model(st, EDGES, L, hi)
    assert g == hi
    print('triangle L=%s: two-state model, gap %s' % (L, hi))
assert 1 + sp.sqrt(2) > sp.Rational(12, 5)

# Step 4: incidence closure of the twelve requirements.
rows = []
for i in range(3):
    j = (i + 1) % 3
    l = (i + 2) % 3
    for a, b in [('p', 'h'), ('h', 'p')]:
        rows.append((('H', i, a), [('Q', j, b), ('Q', l, 'p')]))
        rows.append((('Q', j, a), [('H', i, b), ('H', l, 'p')]))
assert len({r[0] for r in rows}) == 12
closed = []
count = 0
for size in range(1, 13):
    for sub in combinations(rows, size):
        count += 1
        wrong = {key for key, _ in sub}
        needed = {key for _, keys in sub for key in keys}
        if needed <= wrong:
            closed.append(size)
assert closed == [12]
print('triangle incidence: %d nonempty subsets, only the full set of 12 is closed' % count)
