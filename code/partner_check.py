"""Exact check of the two partner inequalities of Section 7.2 on a rational grid.

Step 2 of Lemma 7.7 (demand and supply) bounds the credit of the partner of a
selected wrong agent, per unit of base mass:

  * low partner on a failure (high start at label t, partner label h <= w - t):
        L * theta_Q(h) * q(h)  <=  beta_d * (theta_H(t) - k_d),
  * high partner on a success (low start at label t, partner label h <= w - t):
        L * theta_H(h) * q(h)  <=  alpha_d * (theta_Q(t) - k_d),

where w = 1/(1 + L k_d), q(t) = t/(1-t), theta(t) = (1-t)/(L t),
theta_H = min(theta, eta k_d), theta_Q = min(theta, zeta_d k_d), and
  s = 2: eta = 2,   zeta_d = (1-w)^(-2), alpha_d = max(2/k_d, 1/((zeta_d-1) k_d)), beta_d = 1/k_d;
  s = 3: eta = 3/2, zeta_d = 2,         alpha_d = 3/(2 k_d),                       beta_d = 2/k_d.
The program also checks alpha_d beta_d <= L, and that alpha_d beta_d > 1 only if
s = 2 and L > 2 k_d (both used in the proof of Lemma 7.8).

Everything is in rational arithmetic (fractions.Fraction): rational L and k_d,
so w and zeta_d are rational, and labels t = w i/M, h = w j/M with i, j >= 1,
i + j <= M. This checks the inequalities at finitely many points; the paper
proves them. A least slack of zero is expected: both sides equal one when the
starting label is clipped and the partner credit reaches its maximum. Writes
results/partner_check.csv (one line per (s, L, k_d) with the smallest slack of
each inequality).
"""
from fractions import Fraction as Q
from pathlib import Path
import csv

RESULTS = Path(__file__).resolve().parent.parent / 'results'
RESULTS.mkdir(exist_ok=True)

M = 60
L_VALUES = [Q(1), Q(11, 10), Q(6, 5), Q(3, 2), Q(2), Q(3), Q(9), Q(20), Q(100), Q(10000)]
K_VALUES = [Q(9, 2), Q(5), Q(8), Q(20), Q(100)]      # k_d >= sqrt(19) = 4.358...


def q(t):
    return t / (1 - t)


def constants(s, L, k):
    w = 1 / (1 + L * k)
    if s == 2:
        eta, zeta = Q(2), 1 / (1 - w) ** 2
        alpha, beta = max(2 / k, 1 / ((zeta - 1) * k)), 1 / k
    else:
        eta, zeta = Q(3, 2), Q(2)
        alpha, beta = 3 / (2 * k), 2 / k
    return w, eta, zeta, alpha, beta


rows = []
points = 0
for s in (2, 3):
    for L in L_VALUES:
        for k in K_VALUES:
            assert k * k >= 19
            w, eta, zeta, alpha, beta = constants(s, L, k)
            assert zeta > 1
            assert alpha * beta <= L
            if alpha * beta > 1:
                assert s == 2 and L > 2 * k

            def theta(t):
                return (1 - t) / (L * t)

            def theta_h(t):
                return min(theta(t), eta * k)

            def theta_q(t):
                return min(theta(t), zeta * k)

            assert theta(w) == k
            slack_low = slack_high = None
            for i in range(1, M):
                t = w * i / M
                for j in range(1, M - i + 1):
                    h = w * j / M
                    low = beta * (theta_h(t) - k) - L * theta_q(h) * q(h)
                    high = alpha * (theta_q(t) - k) - L * theta_h(h) * q(h)
                    assert low >= 0, (s, L, k, t, h, 'low partner')
                    assert high >= 0, (s, L, k, t, h, 'high partner')
                    slack_low = low if slack_low is None else min(slack_low, low)
                    slack_high = high if slack_high is None else min(slack_high, high)
                    points += 1
            rows.append([s, str(L), str(k), '%.6g' % float(alpha * beta),
                         '%.6g' % float(slack_low), '%.6g' % float(slack_high)])

with open(RESULTS / 'partner_check.csv', 'w', newline='', encoding='utf-8') as f:
    out = csv.writer(f)
    out.writerow(['s', 'L', 'k_d', 'alpha_d*beta_d', 'least slack, low partner', 'least slack, high partner'])
    out.writerows(rows)
print('partner_check.py: %d cases, %d label pairs each side; both partner inequalities hold exactly.'
      % (len(rows), points))
