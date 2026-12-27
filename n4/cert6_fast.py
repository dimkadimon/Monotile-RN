"""
cert6_fast.py -- the certificate of cert6.py (C1, C2, C3) in a form that finishes for N = 4.

cert6.py is imported and used unchanged: closure (C1), tightness_H (C2), and for C3 the class HCert with its own compat,
live and candidate lists.  Two things are done differently in C3, and neither changes a verdict:

  1. Enclosures are enumerated by an exact-cover search that branches on the uncovered panel with the fewest admissible
     candidates.  HCert.enclosures_given branches on the first uncovered panel.  Two tiles that cover the same panel both
     contain the cube behind it and overlap, so a complete enclosure has exactly one tile per panel and every order of
     the panels finds each enclosure once.  (For N = 4 a tile has 10^5 and more complete enclosures.)

  2. Liveness is tested only where the verdict depends on it.  cert6.claim1 asks first whether an enclosure is live and
     then checks (U) and (Pr) on the live ones.  An enclosure with exactly one compatible supertile, for which every
     enclosure of the central child already contains the missing children, passes whether it is live or dead.  So (U)
     and the completeness of the joint patches are checked first, and a liveness search is run only to excuse a
     violation: the enclosure, or the joint patch, then has to be dead.  Liveness searches are the expensive part.

Liveness is always plain extendability (use_prop=False, the "noprop" of cert6.py), as in the run behind Theorem A.  With
propagation a patch in which some enclosed tile has no compatible supertile is dead by definition, which presupposes
part of what C3 is to show (see n4/README.md, "A control").

usage:
  python3 n4/cert6_fast.py 3                       the certified N = 3 assignment; also runs cert6.claim1 and compares
  python3 n4/cert6_fast.py 4 [k]                   class k (default 0) of n4/candidates4.py: C1, C2, C3 (20 to 60 minutes)
  python3 n4/cert6_fast.py N "<frames dict>"       any assignment

Added to this fork by B. Hartshorn, J. Lockwood and T. Romanov, December 2026.  Not reviewed by the author of cert6.py.
"""
import ast
import os
import json
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
import cert3
import cert6
from chairN import Chair, vadd, vscale

N3_CERTIFIED = {'0': (0,1,2), (0,0,0): (0,1,2), (0,0,1): (0,2,1), (0,1,0): (2,1,0), (0,1,1): (1,2,0),
                (1,0,0): (1,0,2), (1,0,1): (0,1,2), (1,1,0): (2,0,1)}


def enclosures(C, centre=None, fixed=None, stats=None):
    """All complete enclosures of centre by tiles in poses of P*, as HCert.enclosures_given(centre, fixed) defines them:
    with fixed tiles given, a candidate is one of them or is admissible with all of them.  Fail-first exact cover."""
    R = C.R
    centre = C.origin if centre is None else centre
    cand = [C.absolute(centre, rp) for rp in C.cand_rel]
    if fixed:
        fx = [t for t in fixed if t != centre]
        fset = set(fx)
        cand = [B for B in cand if B in fset or all(R.pair_ok(B, f) for f in fx)]
    M = len(cand)
    comp = [0] * M
    for i in range(M):
        for j in range(i + 1, M):
            if R.pair_ok(cand[i], cand[j]):
                comp[i] |= 1 << j
                comp[j] |= 1 << i
    cc = R.cubes(centre)
    panels = [(c, d) for c in cc for d in R.dirs if vadd(c, d) not in cc]
    NP = len(panels)
    cov = [0] * M
    for i in range(M):
        cb = R.cubes(cand[i])
        for k, (c, d) in enumerate(panels):
            if vadd(c, d) in cb:
                cov[i] |= 1 << k
    by_panel = [sum(1 << i for i in range(M) if cov[i] >> k & 1) for k in range(NP)]
    full = (1 << NP) - 1
    out = []
    nodes = [0]
    chosen = []

    def bt(covered, allowed):
        nodes[0] += 1
        if covered == full:
            out.append(tuple(cand[i] for i in chosen))
            return
        best = None
        bestn = M + 1
        rest = full & ~covered
        k = 0
        while rest:
            if rest & 1:
                opts = by_panel[k] & allowed
                n = bin(opts).count("1")
                if n == 0:
                    return
                if n < bestn:
                    best, bestn = opts, n
                    if n == 1:
                        break
            rest >>= 1
            k += 1
        i = 0
        while best:
            if best & 1:
                chosen.append(i)
                bt(covered | cov[i], allowed & comp[i])
                chosen.pop()
            best >>= 1
            i += 1

    bt(0, (1 << M) - 1)
    if stats is not None:
        stats['enclosure_nodes'] = stats.get('enclosure_nodes', 0) + nodes[0]
    return out


def claim1_lazy(C, progress=20000):
    """Claim 1 of cert6.py with the tests in the order described above.  -> stats, list of failures.
    stats: enclosures; typeA; typeB (with joint_live); vacuous (one compatible supertile, the central child present and
    without any enclosure given the patch: (Pr) is empty and the patch is dead); excused (a violation of (U) or (Pr) as it
    stands, and the enclosure dead); joint_dead; U_fail; Pr_fail; limit (liveness searches cut off: they count as live)."""
    assert not C.use_prop, "use HCert(..., use_prop=False)"
    T = C.origin
    st = dict(enclosures=0, typeA=0, typeB=0, vacuous=0, excused=0, joint_live=0, joint_dead=0, U_fail=0, Pr_fail=0)
    fails = []
    t0 = time.time()
    encl = enclosures(C, stats=st)
    st['enclosures'] = len(encl)
    cert6.log("  enclosures of the origin tile:", len(encl), "(%d search nodes, %.0f s)" % (st['enclosure_nodes'], time.time() - t0))
    for n, E in enumerate(encl):
        if progress and n and n % progress == 0:
            cert6.log("    ", n, {k: v for k, v in st.items() if k != 'enclosure_nodes'}, "limit", C.stats['limit'], "%.0f s" % (time.time() - t0))
        patch = [T] + list(E)
        pset = set(patch)
        cs = C.compat(T, patch)
        if len(cs) != 1:
            if not C.live(patch):
                st['excused'] += 1
            else:
                st['U_fail'] += 1
                fails.append(('U', len(cs), E))
            continue
        c, S, K_all = cs[0]
        missing = [K for K in K_all if K not in pset]
        if not missing:
            st['typeA'] += 1
            continue
        U = K_all[0]
        if U not in pset:
            if not C.live(patch):
                st['excused'] += 1
            else:
                st['Pr_fail'] += 1
                fails.append(('Pr_noU', None, E))
            continue
        EUs = enclosures(C, centre=U, fixed=patch, stats=st)
        jl = jd = 0
        verdict = None
        patch_live = None
        for EU in EUs:
            joint = list(dict.fromkeys(patch + list(EU)))
            jset = set(joint)
            if all(K in jset for K in missing):
                jl += 1
                continue
            if not C.live(joint):
                jd += 1
                continue
            if patch_live is None:                 # a live joint patch counts only against a live enclosure
                patch_live = C.live(patch)
            if not patch_live:
                verdict = 'excused'
            else:
                verdict = 'Pr_fail'
                fails.append(('Pr', None, E))
            break
        if verdict:
            st[verdict] += 1
        elif not EUs:
            st['vacuous'] += 1
        else:
            st['typeB'] += 1
            st['joint_live'] += jl
            st['joint_dead'] += jd
    st['limit'] = C.stats['limit']
    st['seconds'] = round(time.time() - t0)
    return st, fails


def certify(N, frames, node_limit=200000, compare=False):
    """C1, C2, C3 for a frame assignment.  -> dict with 'certified'."""
    t0 = time.time()
    ch = Chair(N, frames)
    H = cert6.subgroup(N, 'trivial')
    Pstar, hist, status, cand = cert6.closure(ch, H)
    res = dict(N=N, frames={str(k): v for k, v in frames.items()}, closure=status, history=hist)
    if Pstar is None:
        res['certified'] = False
        return res
    res['sigma_is_2P'] = cand == set((g, vscale(2, t)) for g, t in Pstar)
    F = cert3.facet_rules(ch, Pstar)
    ntouch, PF = cert6.tightness_H(ch, Pstar, F)
    res.update(P_star=len(Pstar), F_star=len(F), touching=ntouch, P_F=len(PF), tight=PF == Pstar)
    cert6.log("C1 %s, Sigma = 2P*: %s; C2: |P*| %d, |F*| %d, touching %d, |P_F*| %d, tight: %s  (%.0f s)"
              % (status, res['sigma_is_2P'], len(Pstar), len(F), ntouch, len(PF), res['tight'], time.time() - t0))
    C = cert6.HCert(ch, H, Pstar, node_limit=node_limit, use_prop=False)
    st, fails = claim1_lazy(C)
    res['claim1'] = st
    res['certified'] = bool(status == 'closed' and res['sigma_is_2P'] and res['tight'] and not fails and st['limit'] == 0)
    cert6.log("C3:", st)
    cert6.log("CERTIFIED:", res['certified'], "(%.0f s)" % (time.time() - t0))
    if compare:                                    # cert6.claim1 itself, in its own order, on the same assignment
        C2 = cert6.HCert(ch, H, Pstar, node_limit=node_limit, use_prop=False)
        st2, fails2 = cert6.claim1(C2)
        same = (st2['enclosures'] == st['enclosures'] and st2['typeA'] == st['typeA'] and st2['Pr_joint_live'] == st['joint_live']
                and st2['U_fail'] == st['U_fail'] and st2['Pr_fail'] == st['Pr_fail'] and (not fails2) == (not fails)
                and st2['dead'] <= st['vacuous'] + st['excused'] + st['typeB'] and st2['dead'] >= st['excused'])
        # (an enclosure that passes without a liveness test may be dead: cert6's 'dead' lies between the two counts)
        res['cert6_claim1'] = st2
        res['agrees_with_cert6_claim1'] = bool(same)
        cert6.log("cert6.claim1:", st2)
        cert6.log("the two agree:", same)
    return res


if __name__ == "__main__":
    a = sys.argv[1:]
    if not a:
        print(__doc__)
        sys.exit(0)
    N = int(a[0])
    if N == 3 and len(a) == 1:
        r = certify(3, N3_CERTIFIED, compare=True)
        assert r['certified'] and r['agrees_with_cert6_claim1']
        tag = "N3"
    elif len(a) > 1 and a[1].lstrip().startswith("{"):
        r = certify(N, ast.literal_eval(a[1]))
        tag = "custom"
    else:
        import candidates4
        k = int(a[1]) if len(a) > 1 else 0
        r = certify(4, candidates4.classes()[k])
        tag = "N4_class%d" % k
    json.dump(r, open(os.path.join(HERE, "cert6_fast_%s.json" % tag), "w"), indent=1, default=str)
