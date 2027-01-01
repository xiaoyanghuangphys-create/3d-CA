"""Post-review factorial controls and sequential search with an antipodal target."""
import json
from random import Random
from .study import CFG,ROOT,inputs,changes,support,distance
from .local import random_x,phi,unphi,legal
from .globalwall import encode,decode


def measure(a,b,p,L):
    masks = changes(a,b)
    sites = support(L,masks)
    return dict(masks=list(map(hex,masks)),reach=max(distance(L,p,q) for q in sites),
                changed=len(sites))


def factor(L):
    rng = Random(100*L)
    x,y = random_x(rng,L,L,'zero'),random_x(rng,L,L)
    c = L//2
    out = []
    for kind in ('label','vertex','max'):
        if kind=='max':
            a,b,p = inputs('rank',False,L,CFG['seed'],'max')
            u,v = a[0],b[0]
            seed = CFG['seed']
        else:
            u,v,p = x,[col[:] for col in x],(c,c)
            s,t,k = v[c][c]
            v[c][c] = (s^int(kind=='label'),t^int(kind=='vertex'),k)
            seed = 100*L
        legal(u)
        legal(v)
        assert support(L,changes((u,),(v,)))==[p]
        for origin in ((0,0),(c,L//3)):
            for reverse in (False,True):
                f,g = [encode(w,origin,reverse) for w in (u,v)]
                assert [decode(w,origin,reverse) for w in (f,g)]==[u,v]
                out.append(dict(L=L,edit=kind,seed=seed,site=p,origin=origin,reverse=reverse,
                                **measure((f,),(g,),p,L)))
        f,g = phi(u,y),phi(v,y)
        assert unphi(*f)==(u,y) and unphi(*g)==(v,y)
        out.append(dict(L=L,edit=kind,seed=seed,site=p,origin='joint',reverse=False,
                        **measure(f,g,p,L)))
    return out


def search(L,inverse):
    """Try to defeat an initially short response by moving the edit toward the origin."""
    a,_,_ = inputs('rank',inverse,L,CFG['seed'],'max')
    f,g = (decode,encode) if inverse else (encode,decode)
    x, = a
    base = f(x)
    assert g(base)==x
    i = j = L-1
    r = []
    for _ in range(2*L):
        trial = [col[:] for col in x]
        trial[i][j] = 0 if inverse else (*x[i][j][:2],0)
        alt = f(trial)
        assert g(alt)==trial
        result = measure((base,),(alt,),(i,j),L)
        r.append(dict(L=L,inverse=inverse,site=[i,j],**result))
        if result['reach']==L//2:
            break
        # Jump backwards by the distance still missing. Change column on a wrap.
        j -= L//2-result['reach']
        if j<0:
            i,j = i-1,L-1
    return r


if __name__=='__main__':
    data = dict(factorial=[],search=[])
    for L in CFG['widths']:
        data['factorial'].extend(factor(L))
        for inverse in (False,True):
            trial = search(L,inverse)
            print('adaptive',L,inverse,[r['reach'] for r in trial],flush=True)
            data['search'].extend(trial)
    (ROOT/'sensitivity.json').write_text(json.dumps(data,indent=1)+'\n')
