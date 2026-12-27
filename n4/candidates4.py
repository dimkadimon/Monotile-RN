"""
candidates4.py -- the 36 classes (72 assignments) of homochiral N=4 frame assignments, invariant under the transposition
(0 1) of the axes, for which the certificate of cert6.py passes (see n4/README.md).

Found by B. Hartshorn, J. Lockwood and T. Romanov, December 2026, by an exhaustive scan of the 1 327 104 assignments of
that family with pi_0000 = id (https://github.com/brentharts/spectre-monotile-py, research/toymodel_v17, S16).

Nine outer children are the same in all classes; six are free.  The other 36 assignments are the conjugates by (2 3).
"""
import itertools

ID = (0, 1, 2, 3)
FIXED = {(0,0,0,0): (0,1,2,3), (0,0,0,1): (0,1,3,2), (0,0,1,0): (1,0,2,3), (0,1,0,0): (3,2,0,1), (0,1,1,0): (0,2,3,1),
         (1,0,0,0): (2,3,1,0), (1,0,1,0): (2,1,3,0), (1,1,0,1): (1,0,2,3), (1,1,1,0): (0,1,3,2)}
FREE = [(((0,0,1,1),), [((0,1,2,3),), ((1,0,3,2),)]),
        (((1,1,0,0),), [((0,1,2,3),), ((1,0,3,2),)]),
        (((0,1,0,1), (1,0,0,1)), [((0,3,1,2), (3,1,0,2)), ((1,2,0,3), (2,0,1,3)), ((3,0,2,1), (1,3,2,0))]),
        (((0,1,1,1), (1,0,1,1)), [((2,0,3,1), (1,2,3,0)), ((2,1,0,3), (0,2,1,3)), ((2,3,1,0), (3,2,0,1))])]


def classes():
    """The 36 frame assignments, in the format of chairN.Chair ('0' is the central child)."""
    out = []
    for choice in itertools.product(*[opts for _, opts in FREE]):
        fr = {'0': ID}
        fr.update(FIXED)
        for (vs, _), perms in zip(FREE, choice):
            for v, p in zip(vs, perms):
                fr[v] = p
        out.append(fr)
    return out


def sign(p):
    s = 1
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s = -s
    return s


def is_homochiral(fr):
    return all(sign(p) == (1 if sum(v) % 2 == 0 else -1) for v, p in fr.items() if v != '0') and sign(fr['0']) == 1


def is_invariant(fr, g=(1, 0, 2, 3)):
    """pi_{g v} = g pi_v g^-1 for every outer child v (g acts on v by permuting its coordinates)."""
    N = len(g)
    inv = tuple(sorted(range(N), key=lambda i: g[i]))
    for v, p in fr.items():
        if v == '0':
            continue
        gv = tuple(v[inv[i]] for i in range(N))
        conj = tuple(g[p[inv[i]]] for i in range(N))
        if fr[gv] != conj:
            return False
    return True


def line(fr):
    """The assignment as one line for the C programs: pi_v for v in the order of itertools.product without (1,...,1)."""
    N = len(fr['0'])
    return " ".join("".join(map(str, fr[v])) for v in itertools.product((0, 1), repeat=N) if not all(v))


if __name__ == "__main__":
    cl = classes()
    assert len(cl) == 36 and len({line(f) for f in cl}) == 36
    assert all(is_homochiral(f) and is_invariant(f) for f in cl)
    print("36 classes, all homochiral and invariant under the transposition (0 1); the first:")
    print(cl[0])
