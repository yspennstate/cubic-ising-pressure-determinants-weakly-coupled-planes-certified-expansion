"""Finite word certificate for the isotropic obstruction (Theorem 1).

Run with Python 3 and assertions enabled. No third-party libraries.
Direction 2*i is +e_i; direction 2*i+1 its negative. A turn is
(vertex, incoming direction, outgoing direction). Signed integers are
unitaries or their inverses, the letter 0 denotes the central scalar -1.
"""
from fractions import Fraction
import itertools
import collections
dims = tuple(range(6))
step = lambda x, d: tuple((x[i] + (int(d % 2 == 0) * 2 - 1) * (i == d // 2)
                            for i in range(len(x))))

def walk(n, base=(0, 0, 0), lim=100):

    def loop(P, D):
        for d in dims:
            v = step(P[-1], d)
            if sum((abs(a - b) for a, b in zip(v, base))) > n - len(D) - 1:
                continue
            if v == base:
                if len(D) + 1 == n:
                    yield tuple(zip(P, (D + [d])[-1:] + D, D + [d]))
            elif v not in P and all((0 <= a <= lim for a in v)):
                yield from loop(P + [v], D + [d])
    yield from loop([base], [])

def build(lim, n):
    # Simple four- and six-circuits, both orientations.
    loops = []
    for x in itertools.product(range(lim + 1), repeat=len(dims) // 2):
        for m in range(4, n + 1, 2):
            for l in walk(m, x, lim):
                if x != min((a for a, b, c in l)):
                    continue
                loops.append(l)
    return loops

def nb(lim):
    """Unique unrooted oriented eight-walk per placement and its weight."""

    def loop(P, D):
        for d in dims:
            if D and d ^ D[-1] == 1:
                continue
            v = step(P[-1], d)
            if sum((abs(a - b) for a, b in zip(v, P[0]))) > 7 - len(D):
                continue
            if len(D) == 7:
                if v == P[0] and D[0] ^ d != 1:
                    yield tuple(zip(P, [d] + D, D + [d]))
            elif v >= P[0] and all((0 <= a <= lim for a in v)):
                yield from loop(P + [v], D + [d])
    for x in itertools.product(range(lim + 1), repeat=len(dims) // 2):
        for l in loop([x], []):
            if l == min((l[i:] + l[:i] for i in range(8))):
                s = tuple((max(a) - min(a) for a in zip(*(u for u, i, j in l))))
                m = 1
                for a in s:
                    m *= lim + 1 - a
                if l[:4] == l[4:]:
                    m *= 2
                yield (l, Fraction(1, m))

def inv(w):
    return tuple((-a for a in w[::-1]))

def red(w):
    # Move the central sign to the front and freely reduce.
    s = 0
    q = []
    for a in w:
        if a == 0:
            s ^= 1
        elif q and q[-1] == -a:
            q.pop()
        else:
            q.append(a)
    return (0,) * s + tuple(q)

def cyc(w):
    # Conjugation and inversion preserve the real part of tracial states.
    w = red(w)
    s = int(w[:1] == (0,))
    w = w[s:]
    while w and w[0] == -w[-1]:
        w = w[1:-1]
    if not w:
        return (s, w)
    return (s, min((e[i:] + e[:i] for e in (w, inv(w)) for i in range(len(w)))))

def calc(lim):
    L = build(lim, 6)
    U = sorted(set((t for a in L for t in a)))
    root = {}

    def find(x):
        while x in root:
            x = root[x]
        return x
    # Gauge a spanning forest to the identity.
    G = {}
    for x, i, j in U:
        a = find((step(x, i ^ 1), i))
        b = find((x, j))
        if a != b:
            root[a] = b
            G[x, i, j] = ()
    A = {u: (k + 1,) if u not in G else () for k, u in enumerate(U)}

    def loops():
        return [red((0,) + sum((A[u] for u in l), ())) for l in L]
    # Each supplied cycle has product -1. An extra zero makes a relator.
    while True:
        F = sorted((w for w in loops() if w), key=len)
        assert (0,) not in F
        if not F:
            break
        poss = [(len(f), i, f) for f in F for i, a in enumerate(f)
                if a and sum((abs(x) == abs(a) for x in f)) == 1]
        if not poss:
            break
        _, i, f = poss[0]
        # Solve for the unique occurrence of v, then substitute in all turns.
        v = f[i]
        sol = f[i + 1:] + f[:i]
        A = {u: red(sum((inv(sol) if y == v else sol if y == -v else (y,) for y in w), ()))
             for u, w in A.items()}
    return A

def rooted(n):
    """Count rooted oriented nonbacktracking circuits in the full lattice."""
    origin = (0, 0, 0)
    def explore(P, D):
        for d in dims:
            if D and (D[-1] ^ d) == 1:
                continue
            v = step(P[-1], d)
            if sum(map(abs, v)) > n - len(D) - 1:
                continue
            if len(D) + 1 == n:
                if v == origin and (D[0] ^ d) != 1:
                    yield (len(set(P)) == n)
            else:
                yield from explore(P + [v], D + [d])
    counts = list(explore([origin], []))
    return len(counts), sum(counts)


counts = [rooted(n) for n in [4, 6, 8]]
assert counts == [(24, 24), (264, 264), (4584, 3312)]
print("Rooted counts (all, simple) for lengths 4,6,8:", counts)
A = calc(2)
C = collections.Counter()
for l, m in nb(2):
    s, w = cyc(sum((A[u] for u in l), ()))
    C[w] += (-1) ** s * m
assert C[()] == Fraction(-167, 4) \
    and sum((abs(v) for w, v in C.items() if w)) == Fraction(1285, 4)
assert sum((m for l, m in nb(2))) == 561

# Sharper certificate. Stable sort by length, breaking ties by first appearance.
W = sorted([w for w, v in C.items() if w and v], key=len)
# Index, left rotation, split position, four times the triangle weight.
cuts = [
    (47, 12, 1, 12),
    (28, 3, 3, 16),
    (51, 13, 1, 8),
    (29, 2, 2, 2),
    (83, 17, 27, 14),
    (67, 18, 5, 16),
    (27, 3, 2, 16),
    (37, 7, 2, 14),
    (104, 37, 49, 2),
    (41, 8, 8, 16),
    (63, 16, 15, 14),
    (77, 16, 20, 12),
    (72, 19, 16, 12),
    (34, 5, 4, 16),
    (103, 50, 24, 4),
    (91, 23, 29, 2),
    (80, 12, 15, 2),
    (99, 12, 37, 2),
    (117, 80, 39, 4),
    (111, 51, 50, 1),
    (105, 37, 27, 1),
    (106, 36, 29, 3),
]
budget = {w:abs(C[w]) for w in W}
total = Fraction(0)
for index, rotation, cut, units in cuts:
    w = W[index]
    v = w[rotation:] + w[:rotation]
    a, b = cyc(v[:cut])[1], cyc(v[cut:])[1]
    assert C[w] * C[a] * C[b] > 0 and units > 0
    weight = Fraction(units, 4)
    for z in (w, a, b):
        budget[z] -= weight
        assert budget[z] >= 0
    total += weight
assert total == Fraction(189, 4)
print("Triangle weight", total, "eighth bound", Fraction(375, 2) - Fraction(3, 4)*total)
