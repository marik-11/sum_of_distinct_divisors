"""Quick check of the recorded numerators, NOT a recomputation of the DP."""
from fractions import Fraction as F
rs=[0,1,3,6,12,24,36,54,72,90,99,108]
js=[7481648444826,7518188157074,7589446780923,
    7691925847465,7881912548822,8208277504154,
    8473658134316,8780199283683,9001704739088,
    9159892816779,9220575322441,9271294232285]
eta=F(92,1000); alpha=1-eta; k=F(53,1000)
for i,(r,J) in enumerate(zip(rs,js)):
    end=F(rs[min(i+1,len(rs)-1)],360)
    q=(F(J,10**14)-eta+F(17,80)*alpha*eta)/k
    assert q>0 and q**250>end**227
    q-=F(1,30000)/k
    assert q>0 and q**250>end**227
N=400; M=10; lam=F(9,40)
cells=[]
for j in range(M):
    a,b=F(j,M),F(j+1,M)
    w=(b*b-a*a)/2
    cells.append((w,(b**3-a**3)/(3*w)))
f=[]
for i in range(N):
    x,y=F(i+1,N),F(i,N)
    v=F(0)
    for w,t in cells:
        z=t*x
        v+=w*(1-(z-z*z/2+z**3/3)/10)/(1+z)
    v-=lam*(1-F(9,100)*y/(1+y))/(1+y)
    f.append(v)
assert min(f)>0
g=F(0); mn=lam
for i in range(N-1,-1,-1):
    mn=min(mn,lam*F(i,N)+g)
    g+=f[i]/N
assert mn>F(17,80)
assert mn>F(1063,5000) # 0.2126

print('Recorded renewal margins and dense surplus verified.')
