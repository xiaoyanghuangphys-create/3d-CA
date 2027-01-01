"""Replay witness recipes and independently check support, separation and recovery."""
from argparse import ArgumentParser
from pathlib import Path
import json
from ca.study import inputs,wall,check


def verify(r):
    name,L,reverse = r['wall'],r['L'],r['direction']=='inverse'
    a,b,site = inputs(name,reverse,L,r['seed'],r['mode'])
    assert list(site)==r['anchor']
    c,d = [wall(name,reverse,z) for z in (a,b)]
    for z,out in ((a,c),(b,d)):
        check(name,reverse,z)
        check(name,not reverse,out)
        assert wall(name,not reverse,out)==z

    def diff(x,y,masks):
        sites = set()
        for u,v,s in zip(x,y,masks,strict=True):
            changed = {(i,j) for i in range(L) for j in range(L) if u[i][j]!=v[i][j]}
            assert sum(2**(i*L+j) for i,j in changed)==int(s,16)
            sites |= changed
        return sites
    src = diff(a,b,r['sources'])
    dst = diff(c,d,r['outputs'])
    assert len(dst)==r['changed'] and src and dst
    def dist(p,q):
        return max(abs((i-j+L//2)%L-L//2) for i,j in zip(p,q))
    if r['mode']=='paired':
        assert all(dist(p,site)>L//4 for p in src)
        if site not in dst:
            assert r['radius'] is None and r['witness'] is None
            return
        assert list(site)==r['witness']
    else:
        assert src=={site}
        assert max(dist(q,site) for q in dst)==r['radius']
    target = tuple(r['witness'])
    assert target in dst and min(dist(p,target) for p in src)==r['radius']


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--width',type=int)
    parser.add_argument('--all',action='store_true')
    args = parser.parse_args()
    rows = (map(json.loads,Path('results/cases.jsonl').open()) if args.all
            else json.loads(Path('results/witnesses.json').read_text()))
    n = 0
    for row in rows:
        if args.width is None or args.width==row['L']:
            verify(row)
            n += 1
    assert n
    print(n,'recipes replayed, supports and distances verified')
