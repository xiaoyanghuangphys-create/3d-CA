"""Exact construction, in rational coordinates until certified integral."""
from fractions import Fraction as Q
from itertools import product
from math import gcd, lcm

if not __debug__:
    raise RuntimeError("Assertions are part of the certificate. Do not use -O.")
I = range(4)
PAIRS = list(product(I, repeat=2))
QUADS = list(product(I, repeat=4))
h, g = Q(1,2**25), Q(1,128)
t = 1-h*h
B = 2**134*(2**50-1)
LAM = int(8*B**2*(1+t))


def tr(A):
    return sum(r[i] for i,r in enumerate(A))


def trans(A):
    return list(map(list,zip(*A)))


def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def mm(A,B):
    cols = trans(B)
    return [[sum(x*y for x,y in zip(r,c)) for c in cols] for r in A]


def inv(A):
    rows = [[Q(x) for x in r+s] for r,s in zip(A,eye(len(A)))]
    for j in range(len(A)):
        p = next(i for i in range(j,len(A)) if rows[i][j])
        rows[p],rows[j] = rows[j],rows[p]
        rows[j] = [x/rows[j][j] for x in rows[j]]
        for i in range(len(A)):
            if i!=j:
                rows[i] = [x-rows[i][j]*y for x,y in zip(rows[i],rows[j])]
    result = [r[len(A):] for r in rows]
    assert mm(A,result)==eye(len(A))
    return result


def scale(k,A):
    return [[k*x for x in row] for row in A]


def tensor(A,B):
    return [[a*b for a in u for b in v] for u in A for v in B]


def add(As):
    return [[sum(c) for c in zip(*rows)] for rows in zip(*As)]


def counts(A, positive=True):
    assert all(x.denominator==1 and (not positive or x>0) for r in A for x in r)
    return [list(map(int,row)) for row in A]


def mul(x,y):
    a,b,c,d = x
    w,l,m,n = y
    return [a*w+t*b*l-c*m+t*d*n, a*l+b*w+c*n-d*m,
            a*m+c*w+t*(b*n-d*l), a*n+d*w+b*m-c*l]


def op(a,b):
    return trans([mul(mul(a,x),b) for x in eye(4)])


def J(r):
    return trans([[1,1+r*u,r*v,r*u*v] for u,v in product((-1,1),repeat=2)])


def tau(a):
    return [a[0],a[1],-a[2],a[3]]


def rank_one(A):
    m = [gcd(*row) for row in A]
    n = [x//m[0] for x in A[0]]
    assert all(x>0 for x in m+n) and A==[[x*y for y in n] for x in m]
    return m,n


# Anisotropy by valuation parity. Split control theta=1 has (1+i)(1-i)=0.
assert t.numerator%9 in (3,6) and t.denominator%3
assert {(a*a+b*b)%3 for a,b in product(range(3),repeat=2) if a or b}=={1,2}
assert 1-1**2==0 and t!=1
basis = eye(4)
one = basis[0]
e = [1,1,0,0]
a = trans(J(h))
metric = (2,2*t,-2,2*t)
dual = [[x/d for x,d in zip(row,metric)] for row in inv(J(h))]
assert [[2*mul(x,y)[0] for y in dual] for x in a]==basis
b = [[4*z for z in mul(mul(e,x),e)] for x in dual]
inv(trans(b))
assert all(tau(mul(x,y))==mul(tau(y),tau(x)) for x in basis for y in basis)


def represent(r,left,right):
    W = J(r)
    D = inv(W)
    return {(s,u): counts(scale(B**2,mm(D,mm(op(left[s],right[u]),W))))
            for s,u in PAIRS}


M = represent(g,a,b)
C = represent(1,a,list(map(tau,a)))
E = {(s,u):v for (u,s),v in represent(1,list(map(tau,b)),b).items()}
H = add(M[s,s] for s in I)
rank_one(H)
assert tr(H)==LAM==8*B**2*(1+t) and LAM.bit_length()==372
S = add(scale(Q(1,d),tensor(op(one,x),op(one,x))) for d,x in zip(metric,basis))
assert mm(S,S)==eye(16)
D = inv(J(1))
Jtau = trans(list(map(tau,trans(J(g)))))
U0 = counts(scale(B,mm(tensor(D,D),mm(S,tensor(J(g),Jtau)))))
Ui = inv(U0)
den = lcm(*(x.denominator for r in Ui for x in r))
N = counts(scale(den,Ui),False)
V = {}
for s,t1,u,v in QUADS:
    target = tensor(C[s,u],E[t1,v])
    A = mm(N,target)
    assert all(x>0 and x%den==0 for row in A for x in row)
    W = V[s,t1,u,v] = [[x//den for x in row] for row in A]
    assert mm(W,U0)==tensor(M[s,t1],M[u,v]) and mm(U0,W)==target
G = add(tensor(C[p],E[p]) for p in PAIRS)
outgoing,incoming = rank_one(G)
assert mm(G,U0)==mm(U0,tensor(H,H)) and tr(G)==LAM**2


def certificate():
    def bounds(As):
        entries = [x for A in As for r in A for x in r]
        return dict(entries=len(entries), min=min(entries),max=max(entries))
    families = dict(M=M.values(),C=C.values(),E=E.values(),U0=[U0],
                    V=V.values(),G=[G],H=[H])
    return dict(alphabet=LAM,bits=LAM.bit_length(),trG=tr(G),quadruples=len(V),
                theta=str(t),numerator_mod_9=t.numerator%9,
                denominator_mod_3=t.denominator%3, rank_H=1,rank_G=1,
                matrices={k:bounds(v) for k,v in families.items()})
