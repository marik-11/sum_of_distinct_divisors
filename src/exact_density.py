"""Appendix A: exact finite-state recursion and brute-force baseline."""
from fractions import Fraction
from math import isqrt, lcm
import sys

def primes_upto(t):
    s=bytearray(b'\x01')*(t+1)
    s[:2]=b'\x00\x00'
    for p in range(2,isqrt(t)+1):
        if s[p]:
            s[p*p::p]=b'\x00'*((t-p*p)//p+1)
    return [p for p in range(2,t+1) if s[p]]

def state_counts(t, limit=None):
    mask=(1<<(t+1))-1
    states={3:1}
    denominator=1
    for p in primes_upto(t if limit is None else limit):
        powers=[1]
        while powers[-1]*p<=t:
            powers.append(powers[-1]*p)
        c=len(powers)-1
        weights=[(p-1)*p**(c-e-1) for e in range(c)]+[1]
        denominator*=p**c
        new={}
        for B,w in states.items():
            cur=B
            new[cur]=new.get(cur,0)+w*weights[0]
            for e in range(1,c+1):
                shifts=B
                v=0
                while shifts:
                    bit=shifts&-shifts
                    k=(bit.bit_length()-1)*powers[e]
                    if k>t:
                        break
                    v|=cur<<k
                    shifts^=bit
                cur=v&mask
                new[cur]=new.get(cur,0)+w*weights[e]
        states=new
    assert sum(states.values())==denominator
    return states, denominator

def estimates(t):
    st,L=state_counts(t)
    assert L==lcm(*range(1,t+1))
    bounds=[1,isqrt(t)+(isqrt(t)**2<t),(t+1)//2,t]
    weights=[]
    for a in bounds:
        need=((1<<(t+1))-1)^((1<<a)-1)
        weight=sum(w for B,w in st.items() if B&need==need)
        weights.append(Fraction(weight,L))
    return len(st),bounds,weights

def brute(t,a):
    mask=(1<<(t+1))-1
    need=mask^((1<<a)-1)
    L=lcm(*range(1,t+1))
    count=0
    for n in range(1,L+1):
        B=1
        for d in range(1,t+1):
            if n%d==0: B=(B|(B<<d))&mask
        count+=(B&need==need)
    return Fraction(count,L)

if __name__=='__main__':
    for t in range(1,13):
        N,aa,values=estimates(t)
        assert all(v==brute(t,a) for a,v in zip(aa,values)),t
    print('brute force verified t<=12 (four windows)',flush=True)
    for t in map(int,sys.argv[1:]):
        N,aa,values=estimates(t)
        print(t,N,aa,[str(v) for v in values],
              [f'{float(v):.9f}' for v in values],flush=True)
