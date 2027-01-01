"""Bidirectional interventions. Rows contain deterministic replay recipes."""
import json
import time
from random import Random
from pathlib import Path
from . import globalwall as gw
from .local import (random_x, random_u, phi, unphi, legal, free, bound, grid, LAM)

CFG = json.loads(Path("config.json").read_text())
ROOT = Path("results")


def wall(name, inverse, data):
    """Input/output are tuples of grids. Preserve all tracks."""
    L = len(data[0])
    if name=="joint":
        return (unphi if inverse else phi)(*data)
    x, = data
    if name=="identity":
        return (x,)
    if name=="shift":
        return (grid(L,L,lambda i,j:x[(i+(1 if inverse else -1)*(L//2))%L][j]),)
    assert name in ("rank","reorder")
    alt = name=="reorder"
    return ((gw.decode if inverse else gw.encode)(x,(L//2,L//3) if alt else (0,0),alt),)


def distance(L,p,q):
    return max(min(abs(i-j),L-abs(i-j)) for i,j in zip(p,q))


def changes(a,b):
    """Union support and individual track masks. Bit i*L+j is physical (i,j)."""
    assert len(a)==len(b)
    L = len(a[0])
    return [sum(1<<(i*L+j) for i in range(L) for j in range(L)
                if x[i][j]!=y[i][j]) for x,y in zip(a,b)]


def support(L,masks):
    union = 0
    for mask in masks:
        union |= mask
    return [(i,j) for i in range(L) for j in range(L) if (union>>(i*L+j))&1]


def inputs(name,inverse,L,seed,mode):
    """Matched base across rank, reorder, joint. Edit first sheet except as noted."""
    rng = Random(seed)
    is_x = not inverse and name in ('joint','rank','reorder')
    ensemble = mode if mode in ('max','zero') else 'random'
    def draw():
        if is_x:
            return random_x(rng,L,L,ensemble)
        if ensemble!='random':
            return grid(L,L,lambda i,j:0 if ensemble=='zero' else LAM-1)
        return random_u(rng,L,L)
    nc = 2 if name=='joint' else 1
    gen = Random(seed+101)
    i,j = gen.randrange(L),gen.randrange(L)
    if mode=='max':
        i,j = L-1,L-1
    if mode=='zero':
        i,j = 0,0
    a = tuple(draw() for _ in range(nc))
    b = tuple([col[:] for col in x] for x in a)
    if mode=='paired':
        # Independent filling outside a ball about a probe. Retain labels and
        # vertices in its halo, zero the seam indices to make the splice legal.
        for z in range(nc):
            fresh = draw()
            for c in range(L):
                for d in range(L):
                    dist = distance(L,(i,j),(c,d))
                    if dist>L//4+1:
                        b[z][c][d] = fresh[c][d]
                    if is_x and dist>=L//4+1:
                        b[z][c][d] = (*b[z][c][d][:2],0)
        # L=4 free grids have no exterior past the halo.
        if not is_x:
            b[0][(i+L//2)%L][j] ^= 1
    else:
        z = int(name=='joint' and mode=='adversarial' and seed%2==1)
        if mode=='adversarial':
            i,j = ((0,0),(L-1,0),(0,L-1),(L//2,L//2))[seed%4]
        if is_x:
            s,p,k = a[z][i][j]
            count = bound(a[z],i,j)
            if mode=='random':
                k = (k+gen.randrange(1,count))%count
            elif mode=='adversarial' and seed%4<2:
                k ^= 1
            else:
                k = 0 if k else count-1
            b[z][i][j] = (s,p,k)
        else:
            k = a[z][i][j]
            if mode=='random':
                k = (k+gen.randrange(1,LAM))%LAM
            elif mode=='adversarial' and seed%4<2:
                k ^= 1
            else:
                k = 0 if k else LAM-1
            b[z][i][j] = k
    return a,b,(i,j)


def check(name,inverse,data):
    for x in data:
        (legal if name in ('joint','rank','reorder') and not inverse else free)(x)


def run_case(name,inverse,L,seed,mode):
    a,b,anchor = inputs(name,inverse,L,seed,mode)
    check(name,inverse,a)
    check(name,inverse,b)
    c,d = (wall(name,inverse,x) for x in (a,b))
    check(name,not inverse,c)
    check(name,not inverse,d)
    assert wall(name,not inverse,c)==a and wall(name,not inverse,d)==b
    src,dst = changes(a,b),changes(c,d)
    before,after = support(L,src),support(L,dst)
    assert before and after
    if mode=='paired':
        assert all(distance(L,p,anchor)>L//4 for p in before)
        # Probe-based lower bound only if the centre changes.
        radius = min(distance(L,p,anchor) for p in before) if anchor in after else None
        witness = anchor if radius is not None else None
    else:
        assert before==[anchor]
        radius,witness = max((distance(L,p,anchor),p) for p in after)
        if name=='joint':
            for i,j in after:
                dx,dy = (anchor[0]-i)%L,(anchor[1]-j)%L
                assert dx in {x%L for x in (range(2) if inverse else range(-1,2))}
                assert dy in {y%L for y in (range(3) if inverse else range(-2,2))}
    return dict(wall=name,direction='inverse' if inverse else 'forward',L=L,seed=seed,
                mode=mode,anchor=list(anchor),sources=list(map(hex,src)),
                outputs=list(map(hex,dst)),changed=len(after),radius=radius,
                witness=list(witness) if witness is not None else None)


def cases(L,count,names,seed):
    for inverse in (False,True):
        for mode,trials in zip(CFG['modes'],(count,1,1,4,2),strict=True):
            for k in range(trials):
                for name in names:
                    yield name,inverse,L,seed+k,mode
            seed += 100


def run():
    examples = []
    with (ROOT/'cases.jsonl').open('w') as out:
        for i,L in enumerate(CFG['widths']):
            start = time.perf_counter()
            best = {}
            for args in cases(L,CFG['random_pairs'][i],CFG['walls'],CFG['seed']+i*10000):
                r = run_case(*args)
                print(json.dumps(r,separators=(',',':')),file=out)
                if r['mode']!='paired':
                    key = r['wall'],r['direction']
                    if key not in best or r['radius']>best[key]['radius']:
                        best[key] = r
            out.flush()
            examples.extend(best.values())
            print('Width',L,'seconds',round(time.perf_counter()-start,3),
                  'radii',[r['radius'] for r in best.values()],flush=True)
    (ROOT/'witnesses.json').write_text(json.dumps(examples,indent=1)+'\n')


if __name__=='__main__':
    run()
