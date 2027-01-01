"""Executable certificate and adversarial regression suite. Use python -m ca.verify."""
from itertools import product
from random import Random
from pathlib import Path
import json
from .algebra import I,M,U0,V,LAM,QUADS,certificate,mm,tr,tensor,trans,eye
from .local import (grid,phi,unphi,legal,free,bound,random_x,random_u,join,split,
                    OFF,ALPH,locate)
from . import globalwall as gw


def endpoints():
    # Every first and last edge for every pair of outer vertices in both products.
    count = 0
    for key in QUADS:
        for A,B in ((V[key],U0),(U0,V[key])):
            for p,q in product(range(16),repeat=2):
                end = sum(A[p][v]*B[v][q] for v in range(16))
                for k in (0,end-1):
                    v,l,r = split(A,B,p,q,k)
                    assert (v,l,r)==((0,0,0) if k==0 else (15,A[p][15]-1,B[15][q]-1))
                    assert join(A,B,p,q,v,l,r)==k
                    count += 1
    for offsets in [ALPH]+[b for row in OFF for b in row]:
        for i,(a,b) in enumerate(zip(offsets,offsets[1:])):
            assert locate(offsets,a)==(i,0) and locate(offsets,b-1)==(i,b-a-1)
    return count


def enumeration():
    pairs = 0
    for n in (1,2):
        words = list(product(I,repeat=n))
        base = 0
        for u in words:
            for v in words:
                # Explicitly sum marked vertex cycles, independent of the DP.
                z = 0
                for p in words:
                    weights = [M[u[j],v[j]][p[j]][p[(j+1)%n]] for j in range(n)]
                    z += weights[0]*weights[-1] if n==2 else weights[0]
                    for k in ([0]*n,[m-1 for m in weights]):
                        r,_ = gw.rank_path(u,v,p,k)
                        assert gw.unrank_path(u,v,r)==(list(p),k)
                        if n==2:
                            expected = sum(M[u[0],v[0]][a][b]*M[u[1],v[1]][b][a]
                                           for a in range(p[0]) for b in I)
                            expected += sum(M[u[0],v[0]][p[0]][b]*M[u[1],v[1]][b][p[0]]
                                            for b in range(p[1]))
                            assert r==expected+k[0]*weights[1]+k[1]
                assert z==gw.gap(u,v)
                assert z*gw.gap(v,u)==gw.gap(u,u)*gw.gap(v,v)
                pairs += 1
            for d in (0,gw.gap(u,u)-1):
                assert gw.rank_word(u,d)==base+d
                assert gw.unrank_word(base+d,n)==(list(u),d)
            base += gw.gap(u,u)
        assert base==LAM**n
    # Split algebra control. Matrix units give nonzero zero divisors and
    # multiplication from the right gives a transpose in row-major order.
    units = [[[int((i,j)==(a,b)) for j in range(2)] for i in range(2)]
             for a,b in product(range(2),repeat=2)]
    assert mm(units[0],units[3])==[[0,0],[0,0]]
    for a,b,c,d in product(units,repeat=4):
        op = mm(tensor(a,trans(b)),tensor(c,trans(d)))
        assert tr(op)==tr(mm(a,c))*tr(mm(d,b))
    return pairs


def trips():
    rng = Random(503)
    trials = 0
    for w,h in [(1,1),(1,7),(2,1),(2,2),(3,8),(8,3),(5,5)]:
        for mode in ('max','zero','random'):
            x,y = [random_x(rng,w,h,mode) for _ in range(2)]
            assert unphi(*phi(x,y))==(x,y)
            a,b = [(random_u(rng,w,h) if mode=='random' else
                    grid(w,h,lambda i,j: LAM-1 if mode=='max' else 0)) for _ in range(2)]
            assert phi(*unphi(a,b))==(a,b)
            for rev in (False,True):
                options = dict(reverse=rev,origin=(w-1,h-1))
                assert gw.decode(gw.encode(x,**options),**options)==x
                assert gw.encode(gw.decode(a,**options),**options)==a
            trials += 1
    # Worked example. All choices at the first interval except k_y(0,0)=1.
    x = grid(5,5,lambda i,j:(0,0,0))
    assert all(not any(c) for a in phi(x,x) for c in a)
    y = [c[:] for c in x]
    y[0][0] = (0,0,1)
    a,b = phi(x,y)
    pulse = [[i,j,a[i][j],b[i][j]] for i,j in product(range(5),repeat=2)
             if a[i][j] or b[i][j]]
    assert unphi(a,b)==(x,y)
    return trials,pulse


def negatives():
    # No null test is accepted if its intentional defect goes undetected.
    seed = 188
    rng = Random(seed)
    x,y = [random_x(rng,3,4,'max') for _ in range(2)]
    cases = []
    def reject(case,call):
        try:
            call()
        except (AssertionError,ValueError) as exc:
            cases.append(dict(defect=case,caught=type(exc).__name__))
            return
        raise AssertionError(case)
    bad = [c[:] for c in x]
    s,p,k = x[0][0]
    bad[0][0] = (s,p,k+1)
    reject('edge exactly at exclusive bound (0,0)',lambda:legal(bad))
    for i,j in product(range(3),range(4)):
        wrong = [c[:] for c in x]
        s,p,k = x[i][j]
        t,q,l = x[(i+1)%3][j]
        wrong[i][j] = (t,p,k)
        wrong[(i+1)%3][j] = (s,q,l)
        if any(wrong[c][d][2]>=bound(wrong,c,d) for c,d in product(range(3),range(4))):
            reject(f'exchange east labels at ({i},{j})',lambda:legal(wrong))
            break
    def mispair():
        assert unphi(*phi(x,y,_fault=True))==(x,y)
    reject('pair V with same-row U0',mispair)
    reject('free digit lambda',lambda:free([[LAM]]))
    assert len(cases)==4
    return dict(seed=seed,preparation='two sequential random_x(3,4,max)',cases=cases)


def run():
    report = certificate()
    report['gap_pairs'] = enumeration()
    report['trials'],report['pulse'] = trips()
    report['negative_tests'] = negatives()
    report['endpoints'] = endpoints()
    Path('results').mkdir(exist_ok=True)
    Path('results/exact.json').write_text(json.dumps(report,indent=1)+'\n')
    print(report['negative_tests'],report['endpoints'],'product endpoints passed')


if __name__=='__main__':
    run()
