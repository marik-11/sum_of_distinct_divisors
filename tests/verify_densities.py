"""Run all appendix comparisons on exact rational fractions."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
from exact_density import Fraction, isqrt, state_counts, estimates, brute
from interval_algorithms import split_density, cover_density, graph_density, hyper_density

for t in range(1,13):
    N, aa, values = estimates(t)
    assert all(v == brute(t,a) for a,v in zip(aa,values)), t
print('Appendix A: brute-force checks passed', flush=True)

for t in range(1,31):
    N,aa,vals=estimates(t)
    assert [split_density(t,a) for a in aa]==vals,t
for t in range(4,31):
    st,L=state_counts(t)
    for a in (3,(t+1)//2,t):
        need=((1<<(t+1))-1)^((1<<a)-1)
        w=sum(w for B,w in st.items()
              if not B&4 and B&need==need)
        assert split_density(t,a,True)==Fraction(w,L)

print('Appendix C: residual-antichain checks passed', flush=True)

for t in range(9,41):
    st,L=state_counts(t)
    st2,L2=state_counts(t,t//2)
    st3,L3=state_counts(t,t//3)
    for a in (range(1,t+1) if t<=15 else range(t-4,t+1)):
        need=((1<<(t+1))-1)^((1<<a)-1)
        for odd in (False,True):
            v=Fraction(sum(w for B,w in st.items()
              if B&need==need and (not odd or not B&4)),L)
            assert cover_density(t,a,odd,st2,L2)==v
            assert graph_density(t,a,odd,st3,L3)==v

print('Appendix D: coverage and graph checks passed', flush=True)

for t in range(16,31):
    st,L=state_counts(t,t//4)
    full,Lf=state_counts(t)
    for a in range(t-4,t+1):
        d,o=hyper_density(t,a,4,st,L)
        need=((1<<(t+1))-1)^((1<<a)-1)
        assert d==Fraction(sum(w for B,w in full.items() if B&need==need),Lf)
        assert o==Fraction(sum(w for B,w in full.items() if B&need==need and not B&4),Lf)
# Further checks over all admissible cutoffs.
for t in range(4,41):
    full,Lf=state_counts(t)
    for k in range(2,isqrt(t)+1):
        st,L=state_counts(t,t//k)
        for a in range(max(1,t-4),t+1):
            d,o=hyper_density(t,a,k,st,L)
            need=((1<<(t+1))-1)^((1<<a)-1)
            assert d==Fraction(sum(w for B,w in full.items() if B&need==need),Lf)
            assert o==Fraction(sum(w for B,w in full.items()
                                   if B&need==need and not B&4),Lf)

print('Appendix E: hypergraph checks passed', flush=True)
