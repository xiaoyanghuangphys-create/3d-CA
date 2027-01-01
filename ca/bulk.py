"""Bulk update checks and partitioning experiment on periodic rings.

Run from the repository root with python -m ca.bulk. A state is a list by
height z of tuples (a,b) or (a,b,r) of full grids. All grid indices are
[i][j]. In results/bulk.json the quench arrays d,u,n,j are plane means
[t][z], with j on the bond z to z+1. The matching d_hex,u_hex contain raw
observations. In each hexadecimal mask bit i*height+j is site (i,j), with
height the in-plane row count. Each lane of a mask evolves independently
in the comparison gas and the Rule 150 calculation.
"""
import json
import time
from functools import reduce
from math import sqrt
from operator import xor
from pathlib import Path
from random import Random

from .local import free, phi, random_u, random_x, size, unphi


def _checked(state):
    dims = size(state[0][0])
    for plane in state:
        for register in plane:
            free(register)
            assert size(register) == dims
    return state


def F(w, inverse=False):
    """Keep x at fixed height and pull y from one step above (below in inverse)."""
    xy = [unphi(a, b) for a, b in w]  # unphi checks legality of both sheets
    step = -1 if inverse else 1
    return _checked([phi(x, xy[(z+step) % len(w)][1]) for z, (x, _) in enumerate(xy)])


def P(w, inverse=False):
    """Pull only the first full register from above (below in inverse)."""
    step = -1 if inverse else 1
    return _checked([(w[(z+step) % len(w)][0], b) for z, (_, b) in enumerate(w)])


def T(w, inverse=False):
    """Compensated generator P^-1 F. Undo compensation before undoing F."""
    return F(P(w), inverse=True) if inverse else P(F(w), inverse=True)


def ballistic(w, inverse=False):
    """F with a separate upgoing return register r."""
    pairs = F([(a, b) for a, b, r in w], inverse)
    step = 1 if inverse else -1
    return _checked([(a, b, w[(z+step) % len(w)][2]) for z, (a, b) in enumerate(pairs)])


def _swaps(w, inverse=False):
    """Two layers of disjoint wire swaps, acting sitewise on entire planes."""
    a, b, r = map(list, zip(*w))
    for cross in (not inverse, inverse):
        for z in range(len(w)):
            q = (z + int(cross)) % len(w)
            a[q], r[z] = r[z], a[q]
    return _checked(list(zip(a, b, r)))


def _compensated_idle(w, inverse):
    pairs = T([(a, b) for a, b, r in w], inverse)
    return [(a, b, plane[2]) for (a, b), plane in zip(pairs, w, strict=True)]


def roundtrips(seed, steps=32):
    """Check both compositions against entire recorded intermediate states."""
    rng = Random(seed)
    shapes = [(3, 5, 7), (1, 2, 3), (2, 1, 1)]
    swap_checks = 0
    transitions = 0
    for width, height, nz in shapes:
        for inverse in (False, True):
            initial = [tuple(random_u(rng, width, height) for _ in range(3))
                       for z in range(nz)]
            for rule in (F, T, ballistic):
                state = initial if rule is ballistic else [p[:2] for p in initial]
                history = [_checked(state)]
                for _ in range(steps):
                    after = rule(state, inverse)
                    if rule is ballistic:
                        if inverse:
                            assert after == _compensated_idle(_swaps(state, True), True)
                        else:
                            assert after == _swaps(_compensated_idle(state, False))
                        swap_checks += 1
                    state = after
                    history.append(state)
                for expected in reversed(history[:-1]):
                    state = rule(state, not inverse)
                    assert state == expected
                transitions += 2 * steps
    return dict(seed=seed, shapes=shapes, rules=["F", "T", "ballistic"],
                steps_each_way=steps, initial_directions=["forward", "inverse"],
                transitions=transitions, swap_checks=swap_checks)


def project(d, u):
    """Interleave the onsite and upper-neighbor XORs, including the ring seam."""
    sigma = []
    for z in range(len(d)):
        sigma.extend((d[z] ^ u[z], d[(z+1) % len(d)] ^ u[z]))
    assert reduce(xor, sigma) == 0
    return sigma


def rule150(sigma):
    """One period of the staggered ring, updating even sites before odd."""
    result = sigma.copy()
    n = len(result)
    for parity in (0, 1):
        for i in range(parity, n, 2):
            result[i] = result[i-1] ^ result[i] ^ result[(i+1) % n]
    return result


def _observables(w, x0, y0, r0, t):
    """Independently decode and check the entire microscopic prediction."""
    d, u = [], []
    nz = len(w)
    for z, (a, b, r) in enumerate(w):
        x, y = unphi(a, b)
        assert x == x0[z] and y == y0[(z+t) % nz] and r == r0[(z-t) % nz]
        width, height = size(y)
        d.append(sum((y[i][j][0] >> 1) << (i*height+j)
                     for i in range(width) for j in range(height)))
        u.append(sum((r[i][j] & 1) << (i*height+j)
                     for i in range(width) for j in range(height)))
    return d, u


def _lanes(d, u, area):
    """Density at each site and signed current across each outgoing upper bond."""
    n, j = [], []
    for z in range(len(d)):
        above = d[(z+1) % len(d)]
        n.append([((u[z] >> k) & 1) + ((d[z] >> k) & 1) for k in range(area)])
        j.append([((u[z] >> k) & 1) - ((above >> k) & 1) for k in range(area)])
    return n, j


def _junction(samples, up, down, p_up, p_down, origin):
    """Pooled iid site-time samples, with no repeat of either incident lane."""
    count = len(samples)
    mean = sum(samples) / count
    assert sum(samples) == up - down
    se = sqrt(sum((s-mean)**2 for s in samples) / (count * (count-1)))
    predicted_se = sqrt((p_up*(1-p_up) + p_down*(1-p_down)) / count)
    return dict(bond=[origin-1, origin], samples=count, u_count=up, d_count=down,
                counts={str(s): samples.count(s) for s in (-1, 0, 1)},
                mean=mean, se=se, prediction=p_up-p_down, predicted_se=predicted_se)


def quench(seed):
    """Independent half-space preparations, plus a second interface at the seam."""
    rng = Random(seed)
    width, height, nz, origin, last = 8, 8, 64, 32, 15
    area = width * height
    assert last < min(origin, nz-origin)
    pd = [0.15, 0.80]
    pu = [0.70, 0.20]
    x0 = [random_x(rng, width, height) for z in range(nz)]
    y0 = [random_x(rng, width, height, density=pd[z >= origin]) for z in range(nz)]
    r0 = [random_u(rng, width, height, density=pu[z >= origin]) for z in range(nz)]
    w = _checked([(*phi(x, y), r) for x, y, r in zip(x0, y0, r0, strict=True)])

    result = dict(seed=seed, shape=[width, height, nz], origin=origin, last_time=last,
                  densities=dict(d=pd, u=pu), d=[], u=[], n=[], j=[], d_hex=[], u_hex=[])
    samples = []
    up = down = 0
    for t in range(last+1):
        d, u = _observables(w, x0, y0, r0, t)
        n, j = _lanes(d, u, area)
        if t == 0:
            gas_d, gas_u = d.copy(), u.copy()
            sigma = project(d, u)
        else:
            gas_d = gas_d[1:] + gas_d[:1]
            gas_u = gas_u[-1:] + gas_u[:-1]
            sigma = rule150(sigma)
            for z in range(nz):
                for k in range(area):
                    assert n[z][k]-prev_n[z][k] == prev_j[z-1][k]-prev_j[z][k]
        assert d == gas_d and u == gas_u and project(d, u) == sigma
        for z in range(nz):
            above = (z+1) % nz
            assert sigma[2*z] ^ sigma[2*z+1] == d[z] ^ d[above]
            assert sigma[2*z+1] ^ sigma[2*above] == u[z] ^ u[above]
        for key, masks in (("d", d), ("u", u)):
            result[key+"_hex"].append(list(map(hex, masks)))
            result[key].append([m.bit_count()/area for m in masks])
        for key, lanes in (("n", n), ("j", j)):
            result[key].append([sum(plane)/area for plane in lanes])
        samples.extend(j[origin-1])
        up += u[origin-1].bit_count()
        down += d[origin].bit_count()
        prev_n, prev_j = n, j
        if t < last:
            w = ballistic(w)
    result["junction"] = _junction(samples, up, down, pu[0], pd[1], origin)
    result["checks"] = dict(site_times=(last+1)*area*nz, continuity=last*area*nz,
                            xor_spin_times=2*(last+1)*area*nz)
    return result


def run():
    seed = json.loads(Path("config.json").read_text())["seed"] + 101000
    start = time.perf_counter()
    checks = roundtrips(seed+1)
    middle = time.perf_counter()
    print("Bulk round trips, seconds", round(middle-start, 3), checks, flush=True)
    data = quench(seed)
    print("Quench, seconds", round(time.perf_counter()-middle, 3), data["junction"])
    path = Path("results/bulk.json")
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(dict(roundtrips=checks, quench=data),
                               separators=(",", ":")) + "\n")


if __name__ == "__main__":
    run()
