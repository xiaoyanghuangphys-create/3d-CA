"""The identical-sheet code. All grids are column-major with periodic seams."""
from .algebra import M, C, E, V, U0, LAM, PAIRS, outgoing as m, incoming as n


def grid(w,h,f):
    return [[f(i,j) for j in range(h)] for i in range(w)]


def size(a):
    w,h = len(a), len(a[0])
    assert w*h and all(len(c)==h for c in a)
    return w,h


def bound(a,i,j):
    w,h = len(a),len(a[0])
    s,p,_ = a[i][j]
    return M[s,a[(i+1)%w][j][0]][p][a[i][(j+1)%h][1]]


def legal(a):
    w,h = size(a)
    for i in range(w):
        for j in range(h):
            s,p,k = a[i][j]
            assert all(type(x) is int for x in (s,p,k))
            assert 0<=s<4 and 0<=p<4 and 0<=k<bound(a,i,j)


def free(a):
    size(a)
    assert all(type(x) is int and 0<=x<LAM for c in a for x in c)


def pair(x,y):
    return 4*x+y


def split(A,B,p,q,k):
    """Locate k in (A B)[p,q], returning middle state and both digits."""
    assert k>=0
    for v,c in enumerate(A[p]):
        d = B[v][q]
        if k<c*d:
            return (v,*divmod(k,d))
        k -= c*d
    raise ValueError("edge past last interval")


def join(A,B,p,q,v,l,r):
    assert 0<=l<A[p][v] and 0<=r<B[v][q]
    return sum(A[p][j]*B[j][q] for j in range(v))+l*B[v][q]+r


def offsets(x,y):
    p,r = divmod(x,4)
    q,s = divmod(y,4)
    a = [0]
    for v in PAIRS:
        a.append(a[-1]+C[v][p][q]*E[v][r][s])
    return a


OFF = [[offsets(x,y) for y in range(16)] for x in range(16)]
ALPH = [0]
for m0,n0 in zip(m,n):
    ALPH.append(ALPH[-1]+m0*n0)
assert ALPH[-1]==LAM**2


def locate(bounds,k):
    from bisect import bisect_right
    t = bisect_right(bounds,k)-1
    assert 0<=t<16
    return t,k-bounds[t]


def phi(x,y,*,_fault=False):
    """Two X planes -> (a,b). _fault deliberately mispairs adjacent rows for testing."""
    legal(x)
    legal(y)
    w,h = size(x)
    assert size(y)==(w,h)

    def cut(i,j):
        s,p,l = x[i][j]
        u,r,k = y[i][j]
        t = x[(i+1)%w][j][0]
        v = y[(i+1)%w][j][0]
        q,d = x[i][(j+1)%h][1],y[i][(j+1)%h][1]
        W = V[s,t,u,v]
        z = pair(p,r)
        return (z,W,*split(W,U0,z,pair(q,d),l*M[u,v][r][d]+k),t,v)
    steps = grid(w,h,cut)

    def recut(i,j):
        z,W,end,l,_,t,v = steps[i][j]
        _,_,start,_,r,_,_ = steps[i][j-1+int(_fault)]
        code = join(U0,W,start,end,z,r,l)
        a,b = divmod(start,4)
        c,d = divmod(end,4)
        k1,k2 = divmod(code,E[t,v][b][d])
        return (a,c,k1),(b,d,k2)
    paths = grid(w,h,recut)

    def column(i,j):
        a,c,k1 = paths[i][j][0]
        b,d,k2 = paths[i-1][j][1]
        label = x[i][j][0],y[i][j][0]
        p,q = pair(a,b),pair(c,d)
        code = OFF[p][q][pair(*label)]+k1*E[label][b][d]+k2
        return (p,*divmod(code,n[q]))
    cols = grid(w,h,column)

    def symbol(i,j):
        p,l,_ = cols[i][j]
        k = ALPH[p]+l*n[p]+cols[i][j-1][2]
        return divmod(k,LAM)
    data = grid(w,h,symbol)
    return tuple(grid(w,h,lambda i,j:data[i][j][a]) for a in (0,1))


def unphi(a,b):
    """Invert from arbitrary independent full registers."""
    free(a)
    free(b)
    w,h = size(a)
    assert size(b)==(w,h)

    def symbol(i,j):
        p,k = locate(ALPH,a[i][j]*LAM+b[i][j])
        return (p,*divmod(k,n[p]))
    data = grid(w,h,symbol)

    def edge(i,j):
        p,l,_ = data[i][j]
        q,_,r = data[i][(j+1)%h]
        t,k = locate(OFF[p][q],l*n[q]+r)
        s,u = divmod(t,4)
        x,y = divmod(p,4)
        z,d = divmod(q,4)
        k1,k2 = divmod(k,E[s,u][y][d])
        return (s,u),(x,z,k1),(y,d,k2)
    edges = grid(w,h,edge)

    def recut(i,j):
        (s,u),(p,q,k1),_ = edges[i][j]
        (t,v),_,(r,d,k2) = edges[(i+1)%w][j]
        W = V[s,t,u,v]
        code = k1*E[t,v][r][d]+k2
        return (s,t,u,v,W,pair(q,d),*split(U0,W,pair(p,r),pair(q,d),code))
    steps = grid(w,h,recut)

    def cut(i,j):
        s,t,u,v,W,z,p,_,l = steps[i][j]
        q,r,_ = steps[i][(j+1)%h][6:]
        code = join(W,U0,p,q,z,l,r)
        x,y = divmod(p,4)
        k1,k2 = divmod(code,M[u,v][y][q%4])
        return (s,x,k1),(u,y,k2)
    result = grid(w,h,cut)
    x,y = (grid(w,h,lambda i,j:result[i][j][d]) for d in (0,1))
    legal(x)
    legal(y)
    return x,y


def random_x(rng,w,h,mode='random',density=None):
    """Independent labels/vertices, then legal conditionally independent edges."""
    def site(i,j):
        s = rng.randrange(4) if density is None else 2*int(rng.random()<density)+rng.randrange(2)
        return (s,rng.randrange(4),0)
    x = grid(w,h,site)
    def finish(i,j):
        count = bound(x,i,j)
        k = 0 if mode=='zero' else count-1 if mode=='max' else rng.randrange(count)
        return (*x[i][j][:2],k)
    return grid(w,h,finish)


def random_u(rng,w,h,density=None):
    if density is None:
        return grid(w,h,lambda i,j:rng.randrange(LAM))
    return grid(w,h,lambda i,j:2*rng.randrange(LAM//2)+int(rng.random()<density))
