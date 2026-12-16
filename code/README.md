# Programs for "The Limits of Bayesian Agreement"

Python 3.11.0 with SymPy 1.14.0 and mpmath 1.3.0. Each program can be run from any folder
(`python code/<name>.py`; isolated mode, `python -I code/<name>.py`, also works): it finds the other programs
and the folder `results/` from its own location. Assertions must be enabled (do not use `python -O`): the
programs stop if a checked statement fails. All models are built from the constructions of the paper; no data
are read and nothing is random. Run times are wall times of one run on a desktop computer.

Sections, theorems, lemmas, equations and tables are those of the paper (results are numbered within sections).

Every model is checked by `model_check.py` from the definition of the paper (Definition 3.1): positive masses,
the pairwise cap L on every state, equal personal totals, calibration of every report value of every agent, and
the guaranteed gap on every state.

## The programs

- `model_check.py`. The checker used by the other programs (exact for fractions and SymPy numbers, with a
  tolerance for floating point).
- `constructions.py` (5 s). Outputs `results/constructions.csv` and `results/chain_example.csv`. In rational
  arithmetic: the chain of Table 1; the benchmarks of Lemma 3.5 for L in {1, 2, 5/2, 4, 100}; the star models
  of Proposition 3.4 for nine pairs (a, L) with L sqrt(a) rational, with gap equal to the closed form, a+1
  states, and their reversals; the endpoint model of the directed cycle (Proposition 5.3, Theorem 5.4) for
  n = 4..9 and L in {1, 3/2, 3, 4, 100}, with 2n states, checked against the cycle and the complete graph
  (45 models in all); and an exact solution of the mass equations of Step 4 of Theorem 5.4 for n = 4..9,
  which have the unique solution 1/n.
- `triangle.py` (32 s). Output `results/triangle_L4.csv`. In exact arithmetic in Q(sqrt 2): for L in
  {3, 4, 10, 100}, the identities of Step 1 of Theorem 6.1, the shape of the quadratic (11), and the
  twelve-state model of Table 3; for L in {1, 2, 12/5}, the two-state model of Proposition 6.2; the incidence
  step of Theorem 6.1 (Step 4), by enumerating all 4,095 nonempty sets of the twelve pairs of role and label.
- `two_receivers.py` (163 s). Outputs `results/two_receivers.csv`, `results/two_receivers_n4.csv` and
  `results/two_receivers_n5.csv`. In 60-digit floating point (tolerance 1e-40): for N = 2..20 outside senders,
  L in {20, 50, 100, 500, 1000} and every split, the closed form (12) against the sign test of Lemma 6.4; when
  (12) holds, kappa by bisection and the N+4g states of Lemma 6.6 (Table 4), checked as a model (937 models).
- `partner_check.py` (26 s). Output `results/partner_check.csv`. In rational arithmetic: the two partner
  inequalities of Step 2 of Lemma 7.7 (Section 7.2), with the clipped functions theta_H, theta_Q and the
  constants alpha_d, beta_d of the paper, for s = 2 and s = 3, ten values of L from 1 to 10^4, five values of
  k_d from 9/2 to 100, and all 1,770 label pairs t = w i/60, h = w j/60 with i, j >= 1 and i + j <= 60; also
  alpha_d beta_d <= L, and alpha_d beta_d > 1 only if s = 2 and L > 2 k_d (Lemma 7.8). A least slack of zero
  occurs where both sides equal one.
- `reproduce_all.py` (about 4 min). Outputs `results/table5.csv` and `results/run_log.txt`. Runs the four
  programs above, rebuilds Table 5 from the three saved models and saves the printed output.

## Notes

- Vertex indices in the csv files start at 0. In `triangle_L4.csv` the arrows are 0 -> 1 -> 2 -> 0. In
  `two_receivers_n4.csv` and `two_receivers_n5.csv` the receivers are 0 and 1 (arrows 0 -> 1 and 1 -> 0), the
  arrows of the outside senders are 2 -> 0 and 3 -> 1, and in the five-agent file also 4 -> 1. Each row is a
  state: `B` is the outcome, `Pi` the normalized mass of the state under the prior of agent i, and `Xi` the
  report of agent i. To check a report x of agent i, sum `Pi*(B - x)` over the rows with `Xi = x`; the sum is
  zero. The decimal files are rounded (20 or 25 digits); the exact values are given by the formulas of the
  paper.
- The two-receiver checks are numerical: kappa is found by bisection and every identity holds to 1e-40.
- The programs check instances of the constructions; the statements of the paper rest on its proofs.
