import sys
from fractions import Fraction as F
N,E=map(int,sys.argv[1:]);Q=10**14
def log_upper(t):
    z=(t-1)/(t+1)
    return 2*sum((z**(2*j+1)/(2*j+1) for j in range(12)),F(0))+2*z**25/(25*(1-z*z))
L2=log_upper(F(2))
with open('powers.txt','w') as f:
 for s in range(0,60*N+1):
    if s<=N: f.write(str(Q)+'\n');continue
    x=F(s,N);k=0
    while x>2:x/=2;k+=1
    z=F(E,1000)*(k*L2+log_upper(x))
    v=1-z+z*z/2-z**3/6
    f.write(str(int(v*Q))+'\n')
