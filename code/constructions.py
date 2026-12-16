"""Exact checks of the elementary constructions of the paper.

Rational arithmetic (fractions.Fraction). Each model is built from the
construction in the paper and checked from the raw definition by
model_check.check_model: positive masses, the pairwise cap L, equal personal
totals, calibration of every report, and the guaranteed gap on every state.

  * Table 1 (Introduction): the chain 1 -> 2 -> 3 with a fair event.
  * Lemma 3.5: the benchmarks for non-stars (fair event for a chain, a
    reversal and disjoint arrows; blind priors on one arrow).
  * Proposition 3.4: the star model with a leaves, for values of (a, L) with
    L*sqrt(a) rational, against the closed form (L sqrt a - 1)/(L sqrt a + 1).
  * Proposition 5.3 and Theorem 5.4: the endpoint model of the directed cycle
    (one state per role, 2n states), checked against the cycle and against
    the complete directed graph, for n = 4..9 and several caps.
    Also Step 4 of Theorem 5.4: the mass equations of the cycle have a unique
    solution for n = 4..9 (exact linear solve).
Writes results/chain_example.csv and results/constructions.csv.
"""
from fractions import Fraction as Q
from pathlib import Path
import csv

import sympy
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from model_check import check_model, write_csv

RESULTS = Path(__file__).resolve().parent.parent / 'results'
RESULTS.mkdir(exist_ok=True)
rows = []


def record(name, n, L, gap, states, note=''):
    rows.append([name, n, str(L), str(gap), len(states), note])


# Table 1: chain 1 -> 2 -> 3 (indices 0, 1, 2), fair event, agent 2 informed.
half = Q(1, 2)
chain = [(0, [half, half, half], [half, Q(0), half]),
         (1, [half, half, half], [half, Q(1), half])]
_, g = check_model(chain, [(0, 1), (1, 2)], 1, half)
assert g == half
# Neither single comparison holds on both states.
assert min(X[0] - X[1] for _, _, X in chain) < half and min(X[1] - X[2] for _, _, X in chain) < half
write_csv(RESULTS / 'chain_example.csv', chain)
record('chain example (Table 1)', 3, 1, g, chain)

# Lemma 3.5: benchmarks for non-stars.
for L in [Q(1), Q(2), Q(5, 2), Q(4), Q(100)]:
    fair = [(0, [half] * 4, [half, Q(0), half, half]), (1, [half] * 4, [half, Q(1), half, half])]
    check_model(fair, [(0, 1), (1, 2)], L, half)            # chain
    check_model(fair, [(0, 1), (1, 0)], L, half)            # reversal
    disj = [(0, [half] * 4, [Q(0), half, half, Q(0)]), (1, [half] * 4, [Q(1), half, half, Q(1)])]
    check_model(disj, [(0, 1), (2, 3)], L, half)            # disjoint arrows
    hi, lo = L / (1 + L), 1 / (1 + L)
    blind = [(1, [hi, lo, hi], [hi, lo, hi]), (0, [lo, hi, lo], [hi, lo, hi])]
    _, g = check_model(blind, [(0, 1)], L, (L - 1) / (L + 1))
    assert g == (L - 1) / (L + 1)
    record('blind priors on one arrow', 3, L, g, blind)


# Proposition 3.4: stars. Choose (a, L) with s = L sqrt(a) rational.
def star(a, s):
    L = s / Q(round(a ** 0.5))
    assert L * L * a == s * s and L >= 1
    mu = s / (1 + s)
    # Center is agent 0; leaves 1..a. State 0 is the failure, state j the
    # success type j. Masses relative to the center prior P.
    base = [1 - mu] + [mu / a] * a
    if a > 1:
        c = (1 - L * (1 - mu) - mu / (a * L)) / ((a - 1) * mu / a)
        assert 1 / L <= c <= 1
    else:
        c = None
    states = []
    for st in range(a + 1):
        B = 0 if st == 0 else 1
        masses = [base[st]]
        X = [mu]
        for j in range(1, a + 1):
            if st == 0:
                masses.append(L * base[st]); X.append(1 - mu)
            elif st == j:
                masses.append(base[st] / L); X.append(1 - mu)
            else:
                masses.append(c * base[st]); X.append(Q(1))
        states.append((B, masses, X))
    edges = [(0, j) for j in range(1, a + 1)]
    value = (s - 1) / (s + 1)
    _, g = check_model(states, edges, L, value)
    assert g == value and len(states) == a + 1
    # reversed star: complement the event and the reports
    rev = [(1 - B, m, [1 - x for x in X]) for B, m, X in states]
    check_model(rev, [(j, 0) for j in range(1, a + 1)], L, value)
    record('star, a=%d' % a, a + 1, L, g, states)


for a, s in [(1, Q(1)), (1, Q(3)), (4, Q(2)), (4, Q(3)), (4, Q(7)), (9, Q(3)), (9, Q(10)), (16, Q(4)), (16, Q(41))]:
    star(a, s)


# Proposition 5.3 / Theorem 5.4: endpoint model of the directed cycle.
def cycle_model(n, L):
    k0 = n - 2
    w = 1 / (1 + L * k0)
    pi = Q(1, 2 * n)               # left Perron vector (uniform)
    D = Q(1, 1 + k0)               # common deficit, in units of L - 1
    p = 2 * pi                     # wrong base mass of each agent
    # partner states of agent i have base mass 2*pi; deficit p + 2*pi*u = D
    u = (D - p) / (2 * pi)
    assert 0 <= u <= 1
    dens_partner = L - (L - 1) * u
    states = []
    for i in range(n):
        # H_i wrong on a failure, partner i+1 certain, omitted lows at w
        j = (i + 1) % n
        X = [w] * n; X[i] = 1 - w; X[j] = Q(0)
        m = [L * pi] * n; m[i] = pi; m[j] = dens_partner * pi
        states.append((0, m, X))
        # Q_i wrong on a success, partner i-1 certain, omitted highs at 1-w
        j = (i - 1) % n
        X = [1 - w] * n; X[i] = w; X[j] = Q(1)
        m = [L * pi] * n; m[i] = pi; m[j] = dens_partner * pi
        states.append((1, m, X))
    return states, 1 - w


for n in range(4, 10):
    for L in [Q(1), Q(3, 2), Q(3), Q(4), Q(100)]:
        states, value = cycle_model(n, L)
        assert value == L * (n - 2) / (1 + L * (n - 2))
        cyc = [(i, (i + 1) % n) for i in range(n)]
        comp = [(i, j) for i in range(n) for j in range(n) if i != j]
        _, g1 = check_model(states, cyc, L, value)
        _, g2 = check_model(states, comp, L, value)
        assert g1 == value and g2 == value and len(states) == 2 * n
        record('directed cycle', n, L, g1, states, 'also valid for the complete graph')
    # Step 4 of Theorem 5.4: the masses f_i, s_i with k0 f_i = S - s_i - s_(i+1),
    # k0 s_i = F - f_i - f_(i-1) and F = S = 1 have the unique solution f = s = 1/n.
    k0 = n - 2
    f = sympy.symbols('f0:%d' % n)
    s = sympy.symbols('s0:%d' % n)
    eqs = [k0 * f[i] - (1 - s[i] - s[(i + 1) % n]) for i in range(n)]
    eqs += [k0 * s[i] - (1 - f[i] - f[(i - 1) % n]) for i in range(n)]
    eqs += [sum(f) - 1, sum(s) - 1]
    sol = sympy.linsolve(eqs, list(f) + list(s))
    assert sol == sympy.FiniteSet(tuple([sympy.Rational(1, n)] * (2 * n)))

# Section 8 (Interpretation): inversion for the five-agent cycle, d = 9/10 gives L = 3.
d = Q(9, 10)
assert d / (3 * (1 - d)) == 3
assert Q(3, 4) == Q(3, 1 + 3)      # common-prior value (L = 1) for n = 5

with open(RESULTS / 'constructions.csv', 'w', newline='', encoding='utf-8') as f:
    out = csv.writer(f)
    out.writerow(['construction', 'agents', 'L', 'gap (exact)', 'states', 'note'])
    out.writerows(rows)
print('constructions.py: %d models checked exactly; all conditions hold.' % len(rows))
