# Independent theory audit

**PASS for production** on protocol `a60d1e548b35116e85817606dd1a0c1fe8cc7c24`, 1 January 2027. No blocking findings. Scope is the proposed mathematics before production. No production output, team implementation or other verdict used.

## Evidence

I read `git show a60d1e548b35116e85817606dd1a0c1fe8cc7c24:protocol.md` against Qiyuan (Alex) Gu, [*A three-dimensional reversible cellular automaton that is not locally reversible*](https://hexagonmath.org/pdf/2612.02449v1), Theorems 1.2–1.3, Lemmas 2.1, 3.1–3.2, 4.1, Propositions 3.4, 5.3 and §§4–5. Gu pairs reflected labels. Here the anti-involution on the second quaternion interchanges its left and right factors before the tensor swaps right multipliers. This gives exactly C and E on the two ends for identical sheets. I independently rebuilt all tables with rational basis multiplication. All entries were positive integers. Both identities held for all 256 quadruples. Bit lengths were 367–369 for C,E, 368–369 for M, 180–181 for U₀ and 550–554 for V (65,536 entries). H and G had rank one and traces λ and λ², with λ taking 372 bits.

- The joint edge has a unique intermediate state and pair of edges by subdivision of its integer interval. Assign the initial vertex of U₀ from row j−1 followed by V from j to row j. Collect C from the right gap and E from the left. The row gcd and primitive vector give independent outgoing and incoming digits. The forward rule reads the adjacent gaps at original steps −2 through 0 and their endpoints. Inversion reads rows 0 through 2 in the gap's two columns. The construction respects coincident sites on small tori.
- The gap trace factors over the reals, reversing the right word. This suffices for counts and cyclic mixed radix. A stable full coding would split Gu's width 2r+1 strip into two independent boundary tests, forcing rational trace factors uniform in period. Fixed suffixes retain bases on both sides. The valuation of θ at 3 is one, while each nonzero rational sum of two squares has even valuation there. Thus division holds. The unit trace powers force the two stable image dimensions to multiply to four. Inserting a nonzero element and its inverse separated by long unit runs forces each compressed action to be invertible. Evaluating at one fixed nonzero vector embeds dimension four on each side, impossible. Split 2×2 matrices evade this through ordinary and transposed factors.
- Swapping (a at z+1, r at z) then onsite gives the required directions. At the lower cut omit the pair (a at 0, r at −1). For the ballistic collar retain the encoded inputs below h, one free y at h and h−1 return planes. For T the fixed tail determines all intermediate pairs at and above h and the first component at h−1. The remaining data in the protocol are free even at h=1. With periodic fixed tails, passing to a stable converter adds at most 2 to the encoded radius for ballistic and 4 for T, in each direction.
- Gu's slab for F leaves one unpaired X. Independent idle tracks contribute full factors. For two copies regroup decoded pairs into the two stationary and the two moving sheets, applying Φ to each pair. Conjugation by this local change of full coordinates preserves stable circuit triviality because a map stacked with its inverse is a circuit of swaps and conjugated swaps. Bounded support including all controls permits periodic coloring. This also gives the classical endpoint construction on adjacent fourth-direction planes in [Long and Else, §III.B, Eq. 10](https://arxiv.org/abs/2408.00825). No inference about general quantum gates follows.
- Direct XOR substitution gives one even then odd update in the [Rule 150 convention](https://arxiv.org/abs/2110.15085). The projected ring has total spin XOR zero, with two binary lifts related by simultaneous complement. The walls are discrete XOR differences of the two streams, each even in number. The junction current and continuity signs agree with upward positive z.

## Challenges and scope

**Minor clarification.** A full independent memory at each site cannot remove the obstruction. Even sizes depending on the finite torus become full factors after blocking for each L. An independently reversible phase map with one exact bulk step per phase is likewise excluded for one copy. A two-step stroboscopic bulk, initialized memory, constrained memory or an aperiodic infinite wall needs separate treatment.

**Finite lift verified.** The registered 4R+2<L fits the composition square and a one-site halo without overlap. Keep all inner symbols, copy halo labels and vertices, set every exterior index to zero. Every retained edge sees its original east and north data. Full inputs need no completion condition, and decoder legality only reads through R+1. Both inverse identities thus lift. Periodizing site tables and then blocking suffices. To pass from a pair agreeing through r+1 to single edits, zero all indices outside r, change only labels and vertices beyond r+1, then restore. No inner edge changes its legality. With r=R−2 this gives reach at least R−1 when R≥2 in a worst direction. No typicality follows.

<details>
<summary>Independent arithmetic replay</summary>

Run from the project root with the pinned environment active.

```sh
sed -n '/^```python$/,/^```$/p' reviews/theory.md | sed '1d;$d' | python
```

```python
from fractions import Fraction as Q
from itertools import product
from math import lcm
import numpy as np

h,g=Q(1,2**25),Q(1,128)
theta,B=1-h*h,2**134*(2**50-1)
I,labels=range(4),list(product([-1,1],repeat=2))
def arr(L): return np.array(L,dtype=object)
def eye(n): return np.identity(n,dtype=object)
eq,K=np.array_equal,np.kron
tau=np.diag(arr([1,1,-1,1]))
D=np.diag(arr([2,2*theta,-2,2*theta]))
def J(r): return arr([[1,1+r*s,r*u,r*u*s] for s,u in labels]).T
def inv(r): return arr([[1-s/r,s/r,u/r,u*s/r] for s,u in labels])*Q(1,4)
def coeff(x,y):  # index x means i^(x mod 2) j^(x div 2)
    return (-1)**((x>>1)*y + (x&y)//2)*theta**(x&y&1)
def LR(a,b):
    v=arr([[0]*4]*4)
    for x,y,z in product(I,repeat=3):
        v[x^y^z,y]+=a[x]*b[z]*coeff(x,y)*coeff(x^y,z)
    return v
def ints(M):
    assert all(x.denominator==1 for x in M.flat)
    return arr([[int(v) for v in row] for row in M])

one,e=Q(1),arr([1,1,0,0])
for r in (one,g,h): assert eq(inv(r)@J(r),eye(4))
a=J(h).T
dual=inv(h)@np.diag(one/D.diagonal())
assert eq(dual@D@a.T,eye(4))
b=dual@(4*LR(e,e)).T
R=[LR(eye(4)[0],row) for row in eye(4)]
S=sum(K(R[i],R[i])*(one/D[i,i]) for i in I)
assert eq(S@S,eye(16))
U=ints(B*(K(inv(one),inv(one))@S@K(J(g),tau@J(g))))
W=K(inv(g),inv(g)@tau)@S@K(J(one),J(one))
d=lcm(*(x.denominator for x in W.flat))
Wi=ints(d*W)
assert eq(U@Wi,eye(16)*(d*B))
C,E,M={},{},{}
for i,j in product(I,repeat=2):
    C[i,j]=ints(B*B*(inv(one)@LR(a[i],tau@a[j])@J(one)))
    E[i,j]=ints(B*B*(inv(one)@LR(tau@b[j],b[i])@J(one)))
    M[i,j]=ints(B*B*(inv(g)@LR(a[i],b[j])@J(g)))
H=sum(M[i,i] for i in I)
G=sum(K(C[p],E[p]) for p in C)
lam=8*B*B*(1+theta)
assert lam.denominator==1 and lam.numerator.bit_length()==372
for R,expected in [(H,lam),(G,lam*lam)]:
    assert np.trace(R)==expected
    assert eq(R*R[0,0],np.outer(R[:,0],R[0,:]))
Vs=[]
for s,t,u,v in product(I,repeat=4):
    CE=K(C[s,u],E[t,v])
    V=(Wi@CE)//(d*B)
    assert eq(U@V,CE) and eq(V@U,K(M[s,t],M[u,v]))
    Vs.append(V)
for name,X in zip('CEMUV',[list(C.values()),list(E.values()),list(M.values()),[U],Vs]):
    assert np.min(X)>0
    print(name,np.size(X),np.min(X).bit_length(),np.max(X).bit_length())
```

</details>

## Manuscript recheck · 1 January 2027

**PASS for the classical theory.** Reviewed `paper/reflection.tex` at SHA-256 `c7cb18f60dee4d1a8ea03e5975c5544a5f5e92802458f449cbca968601709333`, verified by `shasum -a 256 paper/reflection.tex`. The initial draft reviewed began `73a6a8cc`. I compared its replacement line by line and checked the final proof against the algebra, local conversion, ranking, bulk and slab source.

- **Minor, resolved.** Section 5 now specifies the stacked inverse criterion, periodicity of the conjugating rule, and odd-cycle coloring. Section 10 now identifies the defective edge as one at its exclusive upper bound. The collar reduction, two-step exception and memory qualifications retain the scope audited above.
- **Recheck passed.** In the pinned environment I ran `python -c 'from ca.verify import trips, endpoints, enumeration, negatives; print(trips(), endpoints(), enumeration(), negatives())'`. This reproduced the four-site example and its digit at (0,2), 21 round-trip groups, 262,144 endpoint checks, 272 short word pairs and all four rejected defects. The ranker uses the stated continuation counts and diagonal prefix trace. With a transverse plane as one alphabet, the cut for the opposite shifts has respectively 3r−1 and 3r+1 independent symbols, giving reciprocal indices by [Gross et al., §7.4, Eq. 33](https://arxiv.org/abs/0910.3675).
- **No remaining theory findings.** The theorem controls the maximum of both radii. The response data certify specific walls and cannot optimize the class. The source separates this distinction and makes no general quantum claim.
