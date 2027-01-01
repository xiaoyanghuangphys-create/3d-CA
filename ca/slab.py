"""Two exact reflecting faces in decoded coordinates, retaining entire planes."""
from random import Random
import json
from .local import phi, unphi, random_x, random_u, grid, free, legal, bound, LAM
from .study import wall, changes, support, distance, CFG, ROOT


def step(name,state,back=False):
    x,y,r = state
    if back:
        return x,[wall(name,True,r[0])]+y[:-1],r[1:]+[wall(name,False,y[-1])]
    return x,y[1:]+[wall(name,True,r[-1])],[wall(name,False,y[0])]+r[:-1]


def audit(name,state):
    x,y,r = state
    for xs,ys,rs in zip(x,y,r,strict=True):
        for a,b,c in zip(xs,ys,rs,strict=True):
            free(c)
            if name in ('identity','shift'):
                free(a)
                free(b)
            else:
                # Materialize each physical encoded plane and check its decoding.
                legal(a)
                legal(b)
                assert unphi(*phi(a,b))==(a,b)


def pulse(name,L,H,z,last,seed):
    rng = Random(seed)
    real = name not in ('identity','shift')
    def sheet():
        return random_x(rng,L,L) if real else random_u(rng,L,L)
    # Generate one whole copy first to match the constrained backgrounds.
    full = [([sheet() for _ in range(H)],[sheet() for _ in range(H)],
             [random_u(rng,L,L) for _ in range(H)]) for _ in range(1+(name=='joint'))]
    x,y,r = [[tuple(layer) for layer in zip(*track)] for track in zip(*full)]
    a = x,y,r
    edit = [col[:] for col in y[z][0]]
    i = j = L//2
    if real:
        s,p,k = edit[i][j]
        edit[i][j] = (s,p,(k+bound(edit,i,j)//2)%bound(edit,i,j))
    else:
        edit[i][j] = (edit[i][j]+LAM//2)%LAM
    b = x,y[:z]+[(edit,*y[z][1:])]+y[z+1:],r
    originals = a,b
    history = []
    assert z+1<=last<z+1+H
    for t in range(last+1):
        for state in a,b:
            audit(name,state)
        assert a[0]==b[0]
        events = [(d,h,changes(u,v)) for d in (1,2)
                  for h,(u,v) in enumerate(zip(a[d],b[d])) if u!=v]
        assert len(events)==1
        d,h,masks = events[0]
        assert (d,h)==((1,z-t) if t<=z else (2,t-z-1))
        if t>z+1:
            assert history[-1]['masks']==list(map(hex,masks))
        sites = support(L,masks)
        history.append(dict(t=t,channel=('x','y','r')[d],height=h,masks=list(map(hex,masks)),
                            changed=len(sites),reach=max(distance(L,(i,j),p) for p in sites)))
        if t<last:
            a,b = step(name,a),step(name,b)
    for _ in range(last):
        a,b = step(name,a,True),step(name,b,True)
        audit(name,a)
        audit(name,b)
    assert (a,b)==originals
    return dict(wall=name,seed=seed,source_site=[i,j],history=history,reversed=True)


def run():
    c = CFG['slab']
    out = [pulse(name,c['width'],c['height'],c['source'],c['last_time'],CFG['seed'])
           for name in CFG['walls']]
    (ROOT/'slab.json').write_text(json.dumps(out,indent=1)+'\n')
    print([(p['wall'],p['history'][-1]['changed'],p['history'][-1]['reach']) for p in out])


if __name__=='__main__':
    run()
