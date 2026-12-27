"""
cert_c.py -- the certificate (C1, C2, C3) by the C programs in n4/c, and their comparison with cert6.py.

c/closure.c  coarsening closure (C1) for N = 2, 3, 4; a failure test by witnesses for family scans
c/claim1.c   tightness (C2) and the enclosure analysis (C3): a port of cert6.py for the trivial subgroup, with liveness
             as plain extendability ("noprop") unless T17_C3_PROP is set

usage:
  python3 n4/cert_c.py --tests        N = 3 against cert6.py (closure, tightness, claim1, all 33 enclosures); the first N = 4
                                      class: C1 and C2 numbers against cert6.py, C3 in C (about 2 minutes; needs cc)
  python3 n4/cert_c.py classes        the 36 classes of candidates4.py (about 25 minutes on two cores)
  python3 n4/cert_c.py class k        one class, with the per-enclosure summary
  python3 n4/cert_c.py control        the union of two N = 3 rules: C3 must fail (3 minutes)

Added to this fork by B. Hartshorn, J. Lockwood and T. Romanov, December 2026.  Not reviewed by the author of cert6.py.
"""
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
import candidates4

CDIR = os.path.join(HERE, "c")
BIN = os.path.join(CDIR, "claim1")
N3 = "012 021 210 120 102 012 201"                 # the certified assignment of the paper's Figure 2
N3_CONJ = "012 102 021 201 210 120 012"            # its conjugate by a cyclic permutation of the axes (also certified)


def build():
    for name in ("claim1", "closure"):
        exe, src = os.path.join(CDIR, name), os.path.join(CDIR, name + ".c")
        dep = max(os.path.getmtime(os.path.join(CDIR, f)) for f in ("claim1.c", "closure.c"))
        if not os.path.exists(exe) or os.path.getmtime(exe) < dep:
            subprocess.check_call(["cc", "-O2", "-o", exe, src], cwd=CDIR)


def run(line, n=4, lo=0, hi=10 ** 9, extra=(), env=None):
    build()
    e = dict(os.environ, **(env or {}))
    p = subprocess.run([BIN, str(n), str(lo), str(hi)] + list(extra), input=line + "\n", capture_output=True, text=True, env=e)
    return p.stdout, p.stderr.strip()


def parse(out, err=""):
    r = dict(closed=False)
    for l in out.splitlines():
        if l.startswith("# C1"):
            f = l.replace("=", " ").replace(",", " ").replace(":", " ").replace(".", " ").split()
            r.update(closed=True, P_star=int(f[f.index("|P*|") + 1]), F_star=int(f[f.index("|F*|") + 1]),
                     touching=int(f[f.index("poses") + 1]), tight=l.rstrip().endswith(": tight"))
        elif l.startswith("# summary"):
            f = l.split()
            for k in ("enclosures", "dead", "typeA", "typeB", "U_fail", "Pr_fail", "joint_live", "joint_dead", "limit"):
                r[k] = int(f[f.index(k) + 1])
    if err:
        r["error"] = err
    r["certified"] = bool(r["closed"] and r.get("tight") and "U_fail" in r and not r["U_fail"] and not r["Pr_fail"] and not r["limit"])
    return r


def classes(jobs=2):
    build()
    lines = [candidates4.line(f) for f in candidates4.classes()]
    res = [None] * len(lines)
    todo, live = list(enumerate(lines)), []
    while todo or live:
        while todo and len(live) < jobs:
            i, l = todo.pop(0)
            p = subprocess.Popen([BIN, "4", "0", str(10 ** 9)], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)
            p.stdin.write(l + "\n"); p.stdin.close()
            live.append((i, p))
        i, p = live.pop(0)
        res[i] = parse("\n".join(x for x in p.stdout.read().splitlines() if x.startswith("#")))
        p.wait()
        print(i, {k: v for k, v in res[i].items()}, flush=True)
    ok = sum(r["certified"] for r in res)
    print(f"{len(res)} classes: C1 {sum(r['closed'] for r in res)}, C2 {sum(bool(r.get('tight')) for r in res)}, C1 and C2 and C3 {ok}; "
          f"enclosures {sum(r['enclosures'] for r in res)}, U failures {sum(r['U_fail'] for r in res)}, Pr failures {sum(r['Pr_fail'] for r in res)}, "
          f"searches cut off {sum(r['limit'] for r in res)}")
    json.dump(res, open(os.path.join(HERE, "cert_c_classes.json"), "w"), indent=1)


def control():
    out, _ = run(N3, n=3, extra=["20000"], env={"T17_C3_UNION": N3_CONJ})
    plain = parse(out)
    out, _ = run(N3, n=3, extra=["200000"], env={"T17_C3_UNION": N3_CONJ, "T17_C3_PROP": "1"})
    prop = parse(out)
    print("rule = union of the closed sets of two N = 3 solutions, supertiles of the first")
    print("  plain extendability:", {k: plain[k] for k in ("enclosures", "dead", "U_fail", "Pr_fail", "limit")})
    print("  with propagation   :", {k: prop[k] for k in ("enclosures", "dead", "U_fail", "Pr_fail", "limit")})
    assert plain["U_fail"] > 0 and prop["U_fail"] == 0
    print("the control fails with plain extendability, as it must, and passes with propagation")


def tests():
    import cert3
    import cert6
    from chairN import Chair, vscale
    cert6.log = cert3.log = lambda *a: None
    # N = 3: closure, tightness and claim1 of cert6.py against the C programs
    ch = Chair(3, candidates_n3()); H = cert6.subgroup(3, 'trivial')
    Pstar, hist, status, cand = cert6.closure(ch, H)
    F = cert3.facet_rules(ch, Pstar); ntouch, PF = cert6.tightness_H(ch, Pstar, F)
    st, fails = cert6.claim1(cert6.HCert(ch, H, Pstar, use_prop=False))
    out, err = run(N3, n=3, extra=["2000000", "strict"])
    r = parse(out, err)
    assert (r["P_star"], r["F_star"], r["touching"], r["tight"]) == (len(Pstar), len(F), ntouch, PF == Pstar) == (44, 135, 2388, True), r
    assert (r["enclosures"], r["dead"], r["typeA"], r["typeB"], r["joint_live"], r["U_fail"], r["Pr_fail"]) == \
           (st["enclosures"], st["dead"], st["typeA"], st["typeB"], st["Pr_joint_live"], st["U_fail"], st["Pr_fail"]), (r, st)
    build()
    o = subprocess.run([os.path.join(CDIR, "closure"), "3", "4000", "12", "full"], input=N3 + "\n", capture_output=True, text=True).stdout
    assert o.split("|")[0].split()[0] == "closed" and o.split("|")[1].split() == ["30", "44"], o
    print("N = 3: closure 30 -> 44, tightness (135, 2388, 44) and Claim 1 over 33 enclosures: the C programs agree with cert6.py")
    # the two orders of the enclosure search give the same set
    a = [l for l in run(N3, n=3, hi=0)[0].splitlines() if "enclosure search" in l][0].split("fingerprint")[1]
    b = [l for l in run(N3, n=3, hi=0, env={"T17_C3_ORDER_FIRST": "1"})[0].splitlines() if "enclosure search" in l][0].split("fingerprint")[1]
    assert a == b
    # N = 4, the first class: cert6.py's closure and tightness against the C numbers; C3 in C
    fr = candidates4.classes()[0]
    ch = Chair(4, fr); H = cert6.subgroup(4, 'trivial')
    Pstar, hist, status, cand = cert6.closure(ch, H)
    assert status == 'closed' and cand == set((g, vscale(2, t)) for g, t in Pstar)
    F = cert3.facet_rules(ch, Pstar); ntouch, PF = cert6.tightness_H(ch, Pstar, F)
    out, err = run(candidates4.line(fr))
    r = parse(out, err)
    assert (r["P_star"], r["F_star"], r["touching"], r["tight"]) == (len(Pstar), len(F), ntouch, PF == Pstar) == (228, 1484, 80496, True), r
    assert r["enclosures"] == 156131 and r["certified"], r
    print("N = 4, first class: cert6.closure and cert6.tightness_H give (228, 1484, 80496, tight), as the C program;")
    print("  C3 in C:", {k: r[k] for k in ("enclosures", "typeA", "typeB", "dead", "joint_live", "U_fail", "Pr_fail", "limit")})
    print("cert_c tests passed")


def candidates_n3():
    import itertools
    us = [u for u in itertools.product((0, 1), repeat=3) if not all(u)]
    fr = {'0': (0, 1, 2)}
    fr.update({v: tuple(int(c) for c in w) for v, w in zip(us, N3.split())})
    return fr


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "--tests":
        tests()
    elif a and a[0] == "classes":
        classes()
    elif a and a[0] == "class":
        out, err = run(candidates4.line(candidates4.classes()[int(a[1])]))
        print("\n".join(l for l in out.splitlines() if l.startswith("#")), err)
    elif a and a[0] == "control":
        control()
    else:
        print(__doc__)
