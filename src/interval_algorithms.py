"""Appendices C–E: exact compressed interval recursions."""
from fractions import Fraction
from math import isqrt, prod
from exact_density import primes_upto, state_counts

def split_density(t,a,odd=False):
    from functools import lru_cache
    from math import prod
    if not 1<=a<=t: raise ValueError('invalid interval')
    if odd and t<4: raise ValueError('odd mode needs t>=4')
    st,L=state_counts(t,isqrt(t))
    qs=[q for q in primes_upto(t) if q>isqrt(t)][::-1]
    k=len(qs); mask=(1<<(t+1))-1
    den=[1]*(k+1)
    for i in range(k-1,-1,-1): den[i]=qs[i]*den[i+1]
    total=0
    for B,w in st.items():
        if odd and B&4: continue
        if B&(((1<<(t+1))-1)^((1<<a)-1))==(((1<<(t+1))-1)^((1<<a)-1)):
            total+=w*den[0]; continue
        shifts=[]
        for q in qs:
            bb=B; ss=[]
            while bb:
                bit=bb&-bb; bb^=bit
                x=q*(bit.bit_length()-1)
                if x>t: break
                ss.append(x)
            shifts.append(ss)
        H=[0]*(k+1); H[k]=B
        for i in range(k-1,-1,-1):
            z=0
            for x in shifts[i]: z|=H[i+1]<<x
            H[i]=z&mask
        def canon(i,fam):
            ys=set()
            for y in fam:
                if y&B: continue
                y &= H[i]
                if not y: return None
                ys.add(y)
            out=[]
            for y in sorted(ys,key=lambda y:(y.bit_count(),y)):
                if not any(x&y==x for x in out): out.append(y)
            return tuple(out)
        @lru_cache(None)
        def solve(i,fam):
            if fam is None: return 0
            if not fam: return den[i]
            if i==k: return 0
            no=canon(i+1,fam)
            yes=[]
            for y in fam:
                z=0
                for x in shifts[i]: z|=y>>x
                yes.append(z)
            return (qs[i]-1)*solve(i+1,no)+solve(i+1,canon(i+1,yes))
        total+=w*solve(0,canon(0,[1<<x for x in range(a,t+1)]))
        solve.cache_clear()
    return Fraction(total,L*den[0])



def cover_density(t,a,odd=False,st=None,L=None):
    from math import prod
    if t<4 or not 1<=a<=t: raise ValueError('invalid interval')
    if st is None: st,L=state_counts(t,t//2)
    qs=[q for q in primes_upto(t) if q>t//2]
    Q=prod(qs); need=(1<<(t-a+1))-1
    tot=0
    for B,w in st.items():
        if odd and B&4: continue
        missing=need&~(B>>a)
        if not missing: tot+=w*Q;continue
        # classes of missing-target coverage
        groups={}
        union=0
        for q in qs:
            shift=a-q
            coverage=(B>>shift if shift>=0 else B<<(-shift))&missing
            union|=coverage
            if coverage:
                p,A=groups.get(coverage,(1,1));groups[coverage]=(p*q,A*(q-1))
        if union!=missing:continue
        dp={0:1}; den=1
        for c,(p,A) in groups.items():
            nd={}
            for s,val in dp.items():
                nd[s]=nd.get(s,0)+val*A
                y=s|c;nd[y]=nd.get(y,0)+val*(p-A)
            dp=nd;den*=p
        tot+=w*dp.get(missing,0)*(Q//den)
    return Fraction(tot,L*Q)


def graph_density(t,a,odd=False,st=None,L=None):
    from math import prod
    from functools import lru_cache
    if t<9 or not 1<=a<=t: raise ValueError('invalid interval')
    if st is None: st,L=state_counts(t,t//3)
    qs=[q for q in primes_upto(t) if q>t//3]
    k=len(qs);allv=(1<<k)-1
    Q=prod(qs); total=0
    pairs=[(i,j,qi+qj) for i,qi in enumerate(qs)
           for j,qj in enumerate(qs[:i]) if qi+qj<=t]
    @lru_cache(maxsize=200000)
    def mass(mask,absent=False):
        if not mask: return 1
        bit=mask&-mask; i=bit.bit_length()-1
        return (qs[i]-absent)*mass(mask^bit,absent)
    for B,w in st.items():
        if odd and B&4:continue
        missing=[x for x in range(a,t+1) if not B>>x&1]
        if not missing: total+=w*Q;continue
        forbidden=[]; edge_sets=[]
        for x in missing:
            f=0
            for i,q in enumerate(qs):
                if q>x:break
                if (B>>(x-q)&1 or B&4 and 2*q<=x and B>>(x-2*q)&1):
                    f|=1<<i
            es=tuple((i,j) for i,j,s in pairs
                     if s<=x and B>>(x-s)&1 and not f&(1<<i|1<<j))
            forbidden.append(f);edge_sets.append(es)
            if not f and not es:break
        else:
            result=Q
            for mask in range(1,1<<len(missing)):
                f=0;es=set()
                for i in range(len(missing)):
                    if mask>>i&1:f|=forbidden[i];es.update(edge_sets[i])
                adj=[0]*k;active=0
                for i,j in es:
                    if f&(1<<i|1<<j):continue
                    adj[i]|=1<<j;adj[j]|=1<<i
                    active|=(1<<i|1<<j)
                @lru_cache(None)
                def independent(v):
                    if not v:return 1
                    ii=-1;mx=0;vs=v
                    isolated=0
                    while vs:
                        bit=vs&-vs;vs^=bit;i=bit.bit_length()-1
                        degree=(adj[i]&v).bit_count()
                        if degree==0:isolated|=bit
                        elif degree>mx:mx=degree;ii=i
                    if isolated:return mass(isolated)*independent(v^isolated)
                    nn=adj[ii]&v; rem=v^(1<<ii)
                    return (qs[ii]-1)*independent(rem)+mass(nn,True)*independent(rem^nn)
                fail=mass(f,True)*mass(allv^(f|active))*independent(active)
                independent.cache_clear()
                result+=(-1)**mask.bit_count()*fail
            assert 0<=result<=Q
            total+=w*result
    return Fraction(total,L*Q)


from itertools import combinations, product
from math import prod
from functools import lru_cache
def hyper_density(t,a=None,k=4,st=None,L=None):
    if a is None:a=t
    assert t>=k*k and k>=2
    if st is None:st,L=state_counts(t,t//k)
    qs=[q for q in primes_upto(t) if q>t//k]
    n=len(qs);allv=(1<<n)-1;Q=prod(qs)
    @lru_cache(maxsize=500000)
    def mass(mask,absent=False):
        if not mask:return 1
        bit=mask&-mask
        return (qs[bit.bit_length()-1]-absent)*mass(mask^bit,absent)
    def canon(es):
        out=[];seen=set()
        for e in sorted(set(es),key=lambda x:(x.bit_count(),x)):
            if 0 in seen:continue
            h=(e-1)&e
            while h:
                if h in seen:break
                h=(h-1)&e
            if h:continue
            seen.add(e);out.append(e)
        return tuple(out)
    @lru_cache(maxsize=200000)
    def fail(es):
        if not es:return 1
        if not es[0]:return 0
        active=0
        for e in es:active|=e
        singles=0
        for e in es:
            if e.bit_count()==1:singles|=e
            else:break
        if singles:
            es2=tuple(e for e in es if not e&singles)
            rest=0
            for e in es2:rest|=e
            return mass(singles,True)*mass(active&~(singles|rest))*fail(es2)
        count={}
        for e in es:
            while e:
                b=e&-e;e^=b;count[b]=count.get(b,0)+1
        b=max(count,key=count.get);i=b.bit_length()-1
        rest=active^b
        a0=tuple(e for e in es if not e&b)
        a1=canon(e&~b for e in es)
        v0=v1=0
        for e in a0:v0|=e
        for e in a1:v1|=e
        return (qs[i]-1)*mass(rest&~v0)*fail(a0)+mass(rest&~v1)*fail(a1)
    # Witness table depends only on the small sums 1,..., k-1.
    @lru_cache(maxsize=None)
    def witness(low,x):
        d={}
        for j in range(1,k):
            for inds in combinations(range(n),j):
                if sum(qs[i] for i in inds)>x:continue
                allowed=[[c for c in range(1,min(k-1,x//qs[i])+1)
                          if low>>c&1] for i in inds]
                mask=sum(1<<i for i in inds)
                for cs in product(*allowed):
                    s=sum(qs[i]*c for i,c in zip(inds,cs))
                    if s<=x:d.setdefault(x-s,set()).add(mask)
        return tuple((v,tuple(es)) for v,es in d.items())
    total=odd=0
    for B,w in st.items():
        missing=[x for x in range(a,t+1) if not B>>x&1]
        if not missing:result=Q
        else:
            low=B&((1<<k)-1)
            lists=[]
            for x in missing:
                es=canon(e for v,ee in witness(low,x) if B>>v&1 for e in ee)
                if not es:break
                lists.append(es)
            else:
                result=Q
                for j in range(1,1<<len(lists)):
                    es=canon(e for i,ee in enumerate(lists) if j>>i&1 for e in ee)
                    active=0
                    for e in es:active|=e
                    result+=(-1)**j.bit_count()*mass(allv^active)*fail(es)
                assert 0<=result<=Q
                total+=w*result
                if not B&4:odd+=w*result
            continue
        total+=w*result
        if not B&4:odd+=w*result
    return Fraction(total,L*Q),Fraction(odd,L*Q)

