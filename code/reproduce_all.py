"""Run every program of the package and rebuild Table 5 from the saved models.

Runs constructions.py, triangle.py, two_receivers.py and partner_check.py in turn (each stops
on a failed check), then reads the three example models written to results/
(triangle_L4.csv, two_receivers_n4.csv, two_receivers_n5.csv), checks each
again from the decimal values (calibration of every report pool, pairwise cap,
normalization, guaranteed gap; tolerance 1e-15 relative), and writes the rows
of Table 5 to results/table5.csv. The printed output of all programs is saved
in results/run_log.txt.
"""
from pathlib import Path
from subprocess import run, PIPE, STDOUT
from csv import DictReader, writer
from mpmath import mp, mpf
import sys
import time

CODE = Path(__file__).resolve().parent
RESULTS = CODE.parent / 'results'
RESULTS.mkdir(exist_ok=True)
log = []


def say(text):
    print(text, flush=True)
    log.append(text)


for name in ['constructions.py', 'triangle.py', 'two_receivers.py', 'partner_check.py']:
    start = time.time()
    proc = run([sys.executable, '-I', str(CODE / name)], stdout=PIPE, stderr=STDOUT, text=True)
    say('---- %s (%.0f s) ----' % (name, time.time() - start))
    say(proc.stdout.rstrip())
    if proc.returncode:
        (RESULTS / 'run_log.txt').write_text('\n'.join(log) + '\n', encoding='utf-8')
        raise SystemExit('%s failed' % name)

mp.dps = 30
TOL = mpf(10) ** -15


def table_row(path, name, n, L, edges):
    with open(RESULTS / path, encoding='utf-8') as f:
        data = [{k: mpf(v) for k, v in row.items()} for row in DictReader(f)]
    for i in range(n):
        P, X = 'P%d' % i, 'X%d' % i
        assert abs(sum(a[P] for a in data) - 1) < TOL
        values = []
        for a in data:
            if not any(abs(a[X] - v) < TOL for v in values):
                values.append(a[X])
        for x in values:
            pool = [a for a in data if abs(a[X] - x) < TOL]
            assert abs(sum(a[P] * (a['B'] - x) for a in pool)) <= TOL * sum(a[P] for a in pool)
    for a in data:
        ps = [a['P%d' % i] for i in range(n)]
        assert min(ps) > 0 and max(ps) <= L * min(ps) * (1 + TOL)
    gap = min(max(a['X%d' % i] - a['X%d' % j] for i, j in edges) for a in data)
    return [name, L, '%.6f' % float(gap), 2 * n, len(data)]


rows = [table_row('triangle_L4.csv', 'directed triangle', 3, 4, [(0, 1), (1, 2), (2, 0)]),
        table_row('two_receivers_n4.csv', 'reciprocal receivers, split 1+1', 4, 100,
                  [(0, 1), (1, 0), (2, 0), (3, 1)]),
        table_row('two_receivers_n5.csv', 'reciprocal receivers, split 1+2', 5, 100,
                  [(0, 1), (1, 0), (2, 0), (3, 1), (4, 1)])]
with open(RESULTS / 'table5.csv', 'w', newline='', encoding='utf-8') as f:
    out = writer(f)
    out.writerow(['comparisons', 'L', 'gap', '2n', 'states'])
    out.writerows(rows)
say('---- Table 5 (rebuilt from the saved models) ----')
for r in rows:
    say(', '.join(str(v) for v in r))
(RESULTS / 'run_log.txt').write_text('\n'.join(log) + '\n', encoding='utf-8')
say('All checks passed.')
