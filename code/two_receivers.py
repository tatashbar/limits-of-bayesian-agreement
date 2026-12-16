"""Two reciprocal receivers (Theorem 6.3, Lemmas 6.4 and 6.6, Tables 4 and 5).

Graph: receivers 0 and 1 point to each other; each of the N = n - 2 outside
senders 2..n-1 points to one receiver (the first N1 to receiver 0, the other
N2 = N - N1 to receiver 1). For each (N, L, N1) the program
  * evaluates the switch condition (12) in closed form and compares it with
    the sign of the cleared price polynomial at kappa = sqrt(N);
  * when (12) holds, finds kappa in (sqrt N, N] with peak value one by
    bisection, builds the N + 4g states of the proof (one failure per outside
    sender and the four states of Table 4 per used receiver, Lemma 6.6), adjusts the
    certainty densities, and checks the model from the raw definition:
    positive masses, pairwise cap, equal totals, calibration of every report
    and the guaranteed gap 1 - w on every state.
Arithmetic: mpmath with 60 significant digits; all checks use the tolerance
1e-40. This is a high-precision numerical check, not an exact one.
Writes results/two_receivers_n4.csv and results/two_receivers_n5.csv (the
examples of Table 5 at L = 100) and results/two_receivers.csv (summary).
"""
from mpmath import mp, mpf, sqrt
from pathlib import Path
import csv
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from model_check import check_model, write_csv

mp.dps = 60
TOL = mpf(10) ** -40
RESULTS = Path(__file__).resolve().parent.parent / 'results'
RESULTS.mkdir(exist_ok=True)


def switch(N, L):
    k = sqrt(N)
    sig = 1 / (2 * k + 1 / L)
    return (k + 1 / L) ** 2 * (1 - sig ** 2) < N


def peak(kappa, N, L):
    """Maximum over [0, w] of the cleared form of (6.3) minus its target."""
    w = 1 / (1 + L * kappa)
    sig = L * w / (2 - w)                 # sigma = L q(w/2)
    zp = N * sig ** 2 / (1 - sig ** 2)    # price of receiver highs
    zm = N / kappa                        # price of receiver lows
    J = L * L * (N + zp) - L * zm - 1
    tt = w if J <= 0 else min(w, (w + L * zm / J) / 2)
    return L * zm * tt + J * tt * (w - tt) - (1 - w), w, sig, zp, zm, tt


def parameters(N, L):
    lo, hi = sqrt(N), mpf(N)
    if peak(lo, N, L)[0] <= TOL:
        return None
    assert peak(hi, N, L)[0] < 0
    for _ in range(400):
        mid = (lo + hi) / 2
        if peak(mid, N, L)[0] > 0:
            lo = mid
        else:
            hi = mid
    kappa = hi
    val, w, sig, zp, zm, p = peak(kappa, N, L)
    assert abs(val) < TOL and w / 2 < p < w
    h = w - p
    rho = L * h / (1 - h)
    y = sig * rho / (1 - sig ** 2)
    return kappa, w, sig, p, h, rho, y


def model(N, L, N1):
    par = parameters(N, L)
    if par is None:
        return None
    kappa, w, sig, p, h, rho, y = par
    n = N + 2
    edges = [(0, 1), (1, 0)]
    rows = []                              # (B, base mass, wrong agent, reports)
    for i in range(2, n):
        j = 0 if i < 2 + N1 else 1
        l = 1 - j
        edges.append((i, j))
        X = [mpf(0)] * n
        X[j] = h; X[l] = w; X[i] = 1 - p
        rows.append((0, mpf(1), i, X))
    for j, M in [(0, N1), (1, N - N1)]:
        if M == 0:
            continue
        l = 1 - j
        X = [1 - p] * n; X[j] = h; X[l] = 1 - w / 2
        rows.append((1, M * rho, j, X))
        X = [1 - p] * n; X[j] = mpf(1); X[l] = w
        rows.append((1, M / kappa, l, X))
        X = [mpf(0)] * n; X[j] = w / 2; X[l] = 1 - w / 2
        rows.append((0, M * y, l, X))
        X = [1 - p] * n; X[j] = w / 2; X[l] = 1 - w / 2
        rows.append((1, M * sig * y, j, X))
    D = N * (1 / kappa + y)                # common deficit in units of L - 1
    masses = []
    for i in range(n):
        W = sum(b for B, b, u, X in rows if u == i)
        V = sum(b for B, b, u, X in rows if u != i and X[i] == B)   # correct certainty
        assert W - TOL <= D <= W + V + TOL
        adj = (D - W) / V if V else 0
        masses.append([b * (1 if u == i else (L - (L - 1) * adj if X[i] == B else L))
                       for B, b, u, X in rows])
    states = [(B, [masses[i][s] for i in range(n)], X) for s, (B, b, u, X) in enumerate(rows)]
    norm, g = check_model(states, edges, L, 1 - w, tol=TOL)
    g_used = 1 if N1 in (0, N) else 2
    assert len(states) == N + 4 * g_used
    return norm, 1 - w, kappa, len(states)


summary = []
count = 0
for N in range(2, 21):
    for L in [20, 50, 100, 500, 1000]:
        L = mpf(L)
        sw = switch(N, L)
        par = parameters(N, L)
        assert (par is not None) == sw, (N, L)
        for N1 in range(N + 1):
            res = model(N, L, N1)
            if res is None:
                continue
            count += 1
            norm, gap, kappa, size = res
            summary.append([N + 2, int(L), N1, N - N1, mp.nstr(gap, 15), size, 2 * (N + 2)])
            if L == 100 and (N, N1) in [(2, 1), (3, 1)]:
                write_csv(RESULTS / ('two_receivers_n%d.csv' % (N + 2)),
                          [(B, [mp.nstr(v, 25) for v in m], [mp.nstr(x, 25) for x in X]) for B, m, X in norm])
                print('n=%d L=100 split %d+%d: gap %s on %d states' % (N + 2, N1, N - N1, mp.nstr(gap, 12), size))
with open(RESULTS / 'two_receivers.csv', 'w', newline='', encoding='utf-8') as f:
    out = csv.writer(f)
    out.writerow(['agents', 'L', 'senders to receiver 0', 'senders to receiver 1', 'gap', 'states', '2n'])
    out.writerows(summary)
print('two_receivers.py: switch condition agrees with the polynomial test on all cases; '
      '%d models with the switch condition built and checked (tolerance 1e-40).' % count)
