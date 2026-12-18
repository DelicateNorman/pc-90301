"""Independent finite diagnostics, PC-90301. Run without -O. No network."""
from fractions import Fraction as Q
from itertools import product
from math import factorial
import numpy as np

if not __debug__:
    raise RuntimeError("Assertions required")


def constants():
    for y, upper in [(2, Q(3, 4)), (513, Q(25, 4)), (160001, Q(12))]:
        assert sum(upper**i / factorial(i) for i in range(36)) > y
    for a, n in [(3, 64), (5, 20000)]:
        assert (Q(101, 100)**2 - 1) * a**n > 1
    x = Q(289, 250)
    assert (21*x - 19)**2 < 28 and 21*x > 19
    assert x**8 > 3 and x**64 > 10000
    assert 4*Q(101, 100)*(3 + 384*Q(25, 4)) < 10000
    assert 4*Q(101, 100)*(3 + 200000*12) < 10**7
    assert Q(606, 605)**10000 > 14000000
    assert Q(606, 605)**5000 < 10**7  # exponent error would not certify
    print("Exact exponential and copy-count inequalities: pass")


def grid():
    # Scale max absolute coherence to 1. Test the unsimplified squared
    # Fourier inequality; verify feasibility by recovering all parameters.
    ds = [Q(i, 4) for i in range(4, 11)]
    vals = sorted(set([Q(i, 4) for i in range(1, 13)] +
                      [Q(1, i) for i in range(1, 5)] + [Q(4), Q(8)]))
    coh = [Q(i, 8) for i in range(-8, 9)]
    corners = [(p, q) for p, q in product(coh, repeat=2)
               if max(abs(p), abs(q)) == 1]
    ok = bad = equal = 0
    for d, b, c in product(ds, vals, vals):
        if b*c < 1:
            continue
        gap = (d+b+c-3)**2 - ((d-(b+c)/2)**2 + 3*((b-c)/2)**2)
        assert gap == 3*((d-1)*(b+c-2)+(b-1)*(c-1))
        if gap < 0:
            bad += 1
            continue
        w = min(d-1, Q(1))
        t = Q(1)
        if w == 1:
            t = b
        elif b < 1:
            t = (b-1+w)/w
        elif c < 1:
            t = w/(c-1+w)
        assert t > 0 and b >= 1-w+w*t and c >= 1-w+w/t and d >= 1+w
        for p, q in corners:
            if min(p, q)*2 < -d:
                continue
            if w != 1:
                x, y = max(p, q), min(p, q)  # allow partial transpose
                assert x == 1
                # Choose the same fraction of the way from low to high
                # in the flat and pair intervals.
                h = (y+d/2)/(1+d/2)
                assert 0 <= h <= 1
                assert (1-w)*(3*h-1)/2 + w*(2*h-1) == y
            ok += 1
            equal += gap == 0
    assert bad and equal
    print("Exact qutrit grid: feasible", ok, "including tight", equal,
          "; excluded diagonal triples", bad)


def same(x, y):
    np.testing.assert_allclose(x, y, rtol=1e-12, atol=1e-12)


def proj(u):
    return np.outer(u, np.conj(u))


def tri(d, b, c, p, q):
    x = np.zeros((3, 3, 3, 3))
    for i, j in product(range(3), repeat=2):
        x[i, j, i, j] = [d, b, c][(j-i) % 3]
        if i != j:
            x[i, i, j, j] = p
            x[i, j, j, i] = q
    return x.reshape(9, 9)


def twirl(u, v):
    return sum(proj(np.kron(np.multiply(u, s), np.multiply(v, s)))
               for s in product([-1, 1], repeat=3))/8


def pairs():
    for t, a, b in product([0.07, 0.5, 1, 4.25], [0, 1], [0, 1]):
        u = [np.sqrt(t), 1j**(a+b), 0]
        v = [1/np.sqrt(t), 1j**(a-b), 0]
        z = sum(twirl(np.roll(u, j), np.roll(v, j)) for j in range(3))
        same(z, tri(2, t, 1/t, (-1)**a, (-1)**b))
    for angle, q in [(0, 1), (np.pi/3, -0.5)]:
        v = np.exp(1j*angle*np.arange(3))
        same(twirl(v, v.conj()).real, tri(1, 1, 1, 1, q))
    print("Direct product twirls: 16 two-site tests and 2 flat extremes")


def inspect(rho, n, r):
    m = rho.reshape((n,)*4)
    for i, j in [(0, 2), (1, 3)]:
        same(m.trace(axis1=i, axis2=j), np.eye(n)/n)
    for y in [rho, m.swapaxes(1, 3).reshape(n*n, n*n)]:
        same(y, y.conj().T)
        assert np.linalg.eigvalsh(y).min() > -1e-12
    realigned = m.swapaxes(1, 2).reshape(n*n, n*n)
    same(np.linalg.svd(realigned, compute_uv=False).sum(), r)


def examples():
    e = np.eye(9)
    a = proj(e[0]+e[4]+e[8])*2
    for i in [1, 5, 6]:
        a += 4*proj(e[i]) + proj(e[3*(i % 3)+i//3])
    same(a, tri(2, 4, 1, 2, 0))
    inspect(a/21, 3, (19+2*np.sqrt(7))/21)
    n = 5
    e = np.eye(n*n)
    cycle = np.roll(np.eye(n), 1, axis=1)
    h = 1-2*(cycle+cycle.T)
    rho = 0
    for i in range(n):
        j = (i+1) % n
        rho += 5*proj(e[i*n+i]) + 3*proj(e[i*n+j]+e[j*n+i])
    rho = rho/55
    inspect(rho, n, 1)
    swap = e.reshape((n,)*4).swapaxes(0, 1).reshape(n*n, n*n)
    same(swap @ rho, rho)
    eps = 1/55
    witness = swap-eps*np.diag(h.ravel())
    same(np.trace(witness @ rho)/np.sqrt(1+5*eps**2), np.sqrt(606/605))
    assert np.trace((2*swap-witness) @ rho) < 1
    # Triples give a negative control on replacing the five-cycle by K3.
    prob = np.ones(3)/3
    assert prob @ (2*np.eye(3)-1) @ prob < 0
    print("Choi marginals, PPT and realignment: pass; C5 witness and sign control: pass")


def wick():
    # A complex unitary channel and the indefinite test L(Y) =
    # (Y^T - 0.4 tr(Y) I)/2. Compare supertrace in matrix units
    # to a moment-matched calculation via tensor contractions.
    u = np.array([[1j, 2], [2, 1j]])/np.sqrt(5)
    v = np.kron(u, u)
    eye = np.eye(2)
    target = wrong = 0j
    for i, j in product(range(2), repeat=2):
        y = u @ np.outer(eye[i], eye[j]) @ u.conj().T
        target += (y.T - 0.4*y.trace()*eye)[i, j]/2
        wrong += (y - 0.4*y.trace()*eye)[i, j]/2
    assert abs(target**2-wrong**2) > 0.1
    # Independent coordinates: zero with mass 1/2, else sqrt(2)
    # times a uniform fourth root. E|g|^2=1, E|g|^4=2, E g^2=0.
    atoms = [(0, 0.5)]+[(np.sqrt(2)*1j**i, 0.125) for i in range(4)]
    signal = mass2 = 0.
    for item in product(atoms, repeat=4):
        g, weights = zip(*item)
        y = proj(v @ g)
        m = y.reshape(2, 2, 2, 2)
        z = (y.T - 0.4*np.kron(eye, m.trace(axis1=0, axis2=2).T)
             - 0.4*np.kron(m.trace(axis1=1, axis2=3).T, eye)
             + 0.16*y.trace()*np.eye(4))/4
        signal += np.prod(weights)*np.trace((proj(g)-np.eye(4)) @ z)
        mass2 += np.prod(weights)*y.trace()**2
    same(signal, target**2)
    same(mass2, 20)
    print("625-node Gaussian moments: signal %.6f vs missing transpose %.6f; mass2 %.6f"
          % (signal.real, (wrong**2).real, mass2.real))


def werner():
    # Concrete projective 2-design (3 bases of chirps plus standard).
    a = 3
    j = np.arange(3)
    pure = list(map(proj, np.eye(a))) + [
        proj(np.exp((2j*np.pi/a)*(k*j*j+l*j))/np.sqrt(a))
        for k, l in product(range(3), repeat=2)]
    e = np.eye(9)
    f = e.reshape((3,)*4).swapaxes(0, 1).reshape(9, 9)
    same(sum(np.kron(z, z) for z in pure), e+f)
    for c in [1/8, 0.16, 0.2]:
        rho = (1+c)*e/9-c*f/3
        u = np.sqrt((1+2*(4*c)**2)/3)
        assert u < 1
        out = [(1+4*c)*np.eye(3)/3-4*c*z for z in pure]
        same([np.linalg.norm(x) for x in out], np.full(12, u))
        same(sum(np.kron(x, z) for x, z in zip(out, pure))/12, rho)
        w = ((1+4*c)*e/3-4*c*f)/u
        same(np.trace(w @ rho), u)
        pt = rho.reshape((3,)*4).swapaxes(1, 3).reshape(9, 9)
        assert np.linalg.eigvalsh(pt[:6, :6]).min() > -1e-12
        if c > 1/8:
            assert np.linalg.eigvalsh(pt).min() < -1e-6
    print("Werner test: 12 projectors, EB boundary, interior and 2-EB endpoint")


if __name__ == "__main__":
    constants()
    grid()
    pairs()
    examples()
    wick()
    werner()
