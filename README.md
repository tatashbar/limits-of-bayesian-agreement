# The Limits of Bayesian Agreement: Directed disagreement, heterogeneous priors, and the number of states

Tohid Atashbar. Version 1.0, 16 December 2026. Not yet peer reviewed.
DOI: https://doi.org/10.5281/zenodo.25265570 (all versions). Version 1.0: https://doi.org/10.5281/zenodo.25265571

## What this is

A paper (`paper/limits_of_bayesian_agreement.pdf`, with its LaTeX source), the programs behind its exact and
numerical checks (`code/`), and their saved outputs (`results/`).

## Summary

Each agent of a panel reports a posterior probability of the same binary event. A directed graph lists the
admissible comparisons, and a public guarantee says that in every state some comparison along an arrow shows a
difference of at least d; the comparison that holds may change from state to state. The ratio of any two
personal priors on any event is bounded by a constant L. The paper finds the largest guarantee over priors and
information structures and the least number of states of a model attaining it.

- **A finite test.** For a graph that is not a star, a guarantee d is feasible exactly when zero lies in the
  convex hull of a compact set of columns, each describing two states on one comparison. The optimum is
  attained, on at most 2(r+s)+3n-3 states, where r and s count senders and receivers among n agents. The
  value is algebraic for algebraic L, and the least number of states is decidable.
- **Benchmarks.** Stars have value (L sqrt(a) - 1)/(L sqrt(a) + 1). The directed cycle and the complete graph
  both have value L(n-2)/(1+L(n-2)) for n >= 4, and the cycle needs exactly 2n states. For the complete graph
  with a common prior (L = 1), the value (n-2)/(n-1) and a model on 2n states are due to Cichomski and
  Osękowski (2024, ALEA 21, 369-383, Theorem 1.3); the paper adds L > 1, the one-way cycle and its exact
  number of states.
- **Small panels.** The directed triangle needs twelve states when L > 1 + sqrt(2) (two states when
  L <= 1 + sqrt(2)). For two receivers that point to each other, an explicit condition decides whether the
  least number of states is N + 4g (N other senders, g = 1 or 2 receivers needed to reach all of them) or at
  most n; a five-agent graph needs eleven states at L = 100.
- **Large panels.** For every n >= 22 and every L, the largest least number of states over graphs with n agents
  is exactly 2n. The least threshold for this statement lies between 6 and 22.

Limits. A binary outcome and a cap on all likelihood ratios; other notions of heterogeneous priors, or a fixed
tuple of priors, define different problems. The number of states measures the size of the joint model, not the
signals of any agent or any communication. The general bound 2(r+s)+3n-3 is not sharp, the threshold 22 is not
optimized, and whether 4n states always suffice is open. The decidability result gives no efficient algorithm.
The programs check finitely many instances; the checks for the triangle, the elementary constructions and the
partner inequalities of the large-panel proof are exact, those for two reciprocal receivers are in 60-digit
floating point. The paper has a section on its limits, and its last section lists which statements are proved
and which are checked by computation.

## How to run

Python 3.11.0 with SymPy 1.14.0 and mpmath 1.3.0 (`requirements.txt`). From any folder:

    python code/reproduce_all.py

This runs the four checking programs and writes every output into `results/`; it takes about four minutes.
`code/README.md` gives the output files, the run time and the statement of the paper that each program
supports. To rebuild the paper: `pdflatex limits_of_bayesian_agreement.tex`, three times, in `paper/`; the
reference list is written out in the source, so no bibliography program is needed.

## How this work was carried out

The modeling work in this paper was carried out by the author with the use of two AI systems, Astra 6.3 (OpenAI)
and Claude Fable 5.2 (Anthropic), under the author's direction and step-by-step guidance; see the section of
that name in the paper. The author has read the statements of the results and followed the overall structure of
the proofs, but has not checked every argument line by line. The line-by-line verification was delegated to a
second AI system, Claude Fable 5.2, which checked the arguments separately and corrected them where needed. The
author is responsible for the content and for any errors.

The views expressed are those of the author and do not necessarily represent the views of the IMF, its Executive
Board, or IMF management.

## Licence

Paper, saved outputs and text: CC BY 4.0. Programs: MIT License. See `LICENSE`.

> This repository is part of my **experiments** with [my AI Studio](https://github.com/tatashbar/Economic-Modeling-Studio), using different AI models ([summary of all repositories](https://github.com/tatashbar/tatashbar/blob/main/REPOSITORIES.md)). I choose each problem, suggest how to attack it, and guide the work step by step. I follow the main reasoning, and accept it, reject it, or suggest another way. I usually do not read every line of the texts or the code, except in specific cases. So if you ask me later about a specific line, I will most probably need to go back and read it to refresh my memory. Any errors are mine. The results are not yet peer reviewed.
