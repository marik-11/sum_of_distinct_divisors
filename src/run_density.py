"""Command-line interface for exact interval density algorithms."""
import argparse
from fractions import Fraction
from exact_density import state_counts
from interval_algorithms import split_density, cover_density, graph_density, hyper_density


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('t', type=int)
    p.add_argument('--a', type=int, help='lower endpoint (default: t)')
    p.add_argument('--method', choices=['full', 'split', 'coverage', 'graph', 'hyper'], default='full')
    p.add_argument('--k', type=int, default=4, help='hypergraph cutoff divisor')
    args = p.parse_args()
    t, a = args.t, args.a if args.a is not None else args.t
    if not 1 <= a <= t:
        p.error('requires 1 <= a <= t')
    if args.method == 'full':
        st, L = state_counts(t)
        need = ((1 << (t + 1)) - 1) ^ ((1 << a) - 1)
        d = Fraction(sum(w for B, w in st.items() if B & need == need), L)
        odd = Fraction(1, 2) if t == 1 else Fraction(sum(w for B,w in st.items() if B & need == need and not B & 4), L)
    elif args.method == 'hyper':
        if args.k < 2 or t < args.k * args.k:
            p.error('hyper requires 2 <= k <= floor(sqrt(t))')
        d, odd = hyper_density(t, a, args.k)
    else:
        cutoff = {'split': 4, 'coverage': 4, 'graph': 9}[args.method]
        if t < cutoff:
            p.error(f'{args.method} requires t >= {cutoff} for both parity results')
        fn = {'split': split_density, 'coverage': cover_density, 'graph': graph_density}[args.method]
        if args.method in ('coverage', 'graph'):
            limit = t // (2 if args.method == 'coverage' else 3)
            st, L = state_counts(t, limit)
            d, odd = fn(t,a,False,st,L), fn(t,a,True,st,L)
        else:
            d, odd = fn(t,a,False), fn(t,a,True)
    print(f't={t} a={a} method={args.method}')
    print(f'density={d} (~{float(d):.12f})')
    print(f'odd_density={odd} (~{float(odd):.12f})')


if __name__ == '__main__':
    main()
