"""Check the recorded small-target table; optionally recompute the t=400 fractions."""
import argparse
import csv
import json
from fractions import Fraction
from math import lcm
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from exact_density import estimates, state_counts
from interval_algorithms import hyper_density

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('--t400', action='store_true', help='also run the expensive t=400 calculation')
args = p.parse_args()

with (ROOT / 'data/exact_densities_1_30.csv').open() as f:
    rows = list(csv.DictReader(f))
assert len(rows) == 30
for row in rows:
    t = int(row['t'])
    n, _, values = estimates(t)
    d = values[-1]
    assert d == Fraction(int(row['numerator']), int(row['denominator'])), t
    assert n == int(row['state_count']), t
    assert d*lcm(*range(1,t+1)) == int(row['L_t_times_d_t']), t
    assert f'{float(d):.6f}' == row['decimal_6dp'], t
print('All recorded t=1,...,30 fractions and state counts agree.', flush=True)

record = json.loads((ROOT / 'data/t400_exact.json').read_text())
with (ROOT / 'data/extended_densities.csv').open() as f:
    last = next(r for r in csv.DictReader(f) if r['t'] == '400')
assert f'{float(Fraction(record["d_t"])):.9f}' == last['d_t']
assert f'{float(Fraction(record["odd_d_t_unconditional"])):.9f}' == last['odd_d_t_unconditional']
print('Recorded t=400 fractions agree with displayed rounded values.', flush=True)
if args.t400:
    t, k = record['t'], record['k']
    st,L = state_counts(t,t//k)
    assert len(st) == record['prefix_state_count']
    print('t=400 prefix state count agrees; computing exact hypergraph density...', flush=True)
    d,o = hyper_density(t,k=k,st=st,L=L)
    assert d == Fraction(record['d_t'])
    assert o == Fraction(record['odd_d_t_unconditional'])
    print('Both t=400 fractions agree with the recorded values.', flush=True)
