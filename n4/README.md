# N = 4: frame assignments that pass the certificate

An addition to this fork by Brent Hartshorn, James Lockwood and Tristan Romanov (December 2026).
**It has not been reviewed by the author of the paper and the code.** The full account, with the steps that went wrong on the
way, is in https://github.com/brentharts/spectre-monotile-py (`KAMENETSKY.md`, and `research/toymodel_v17/README.md`, S12 to S18).

## The claim

Problem 9.1 of arXiv:2610.00916 asks for a homochiral frame assignment on the 16 children of 2C_4, with π_0 = id, that is
coarsening-closed (C1), and then whether tightness (C2) and the enclosure condition (C3) hold.

Among the 1 327 104 homochiral assignments that are invariant under the transposition (0 1) of the axes and have
π_0000 = id, all fail C1 by an offset supertile at the third step of the closure, **except 72**. These are 36 classes up to
conjugation by (2 3); `candidates4.py` lists them. For all 36:

| | by | result |
|---|---|---|
| C1 | `cert6.closure`, unchanged | closed in one or two steps, Σ(P\*) = 2P\*, 215 ≤ \|P\*\| ≤ 288 |
| C2 | `cert6.tightness_H`, unchanged | tight |
| C3 | `c/claim1.c`, a port of `cert6.py` | 7 889 250 enclosures; no failure of (U) or (Pr); no search cut off |
| C3 again, classes 0, 1, 5, 18 | `cert6.HCert.compat`, `enclosures_given`, `live` on every enclosure | the same verdict, 865 394 enclosures |
| C3 again, class 0 | `cert6_fast.py`: `cert6.HCert` unchanged, the tests reordered | the same numbers as `c/claim1.c` |

Liveness is plain extendability (`use_prop=False`, `noprop`) throughout.

If this is right, then by Proposition 7.1 each of these assignments is a frame marking of C_4 whose lattice-registered
tilings are all uniquely hierarchical. That conclusion rests on the paper's proposition, which we did not re-derive for N = 4.

## The first assignment

```python
frames = {'0': (0,1,2,3),
  (0,0,0,0): (0,1,2,3), (0,0,0,1): (0,1,3,2), (0,0,1,0): (1,0,2,3), (0,0,1,1): (0,1,2,3),
  (0,1,0,0): (3,2,0,1), (0,1,0,1): (0,3,1,2), (0,1,1,0): (0,2,3,1), (0,1,1,1): (2,0,3,1),
  (1,0,0,0): (2,3,1,0), (1,0,0,1): (3,1,0,2), (1,0,1,0): (2,1,3,0), (1,0,1,1): (1,2,3,0),
  (1,1,0,0): (0,1,2,3), (1,1,0,1): (1,0,2,3), (1,1,1,0): (0,1,3,2)}
```

Closure 88 → 220 → 228; \|F\*\| = 1484; 80 496 touching poses; \|P_F\*\| = 228. The origin tile has 156 131 complete enclosures
(33 for N = 3): 1 of type A; 36 030 of type B, each with one enclosure of the central child, which brings the missing children;
115 296 in which the central child has no enclosure at all; 4804 that violate (U) or (Pr) as they stand and are dead.

## Why `cert6.py` alone does not get there, and what is changed

`python3 cert6.py 4 trivial TAG "<frames>" noprop` passes C1 and C2 in a minute and then stays in `claim1`:
`HCert.enclosures_given` needs 78 million search nodes for the 156 131 enclosures, and `claim1` tests the liveness of each
enclosure first, which for some live ones is a long search. Two changes, neither of which alters a verdict:

1. **Fail-first enclosure search.** Branch on the uncovered panel with the fewest admissible candidates (303 863 nodes instead
   of 78 040 470). Two tiles that cover one panel overlap, so each complete enclosure is found once in any order. `c/claim1.c`
   can also search in `cert6.py`'s order (`T17_C3_ORDER_FIRST=1`); it finds the same set.
2. **Liveness only where the verdict depends on it.** An enclosure with exactly one compatible supertile, for which every
   enclosure of the central child already contains the missing children, passes whether it is live or dead. (U) and the
   completeness of the joint patches are tested first; a liveness search is run only to excuse a violation.

## A control, and a question about `use_prop`

Take the certified N = 3 assignment and let the rule be the union of its P\* and the P\* of a conjugate solution, keeping the
supertiles of the first. Patches of the second hierarchy are then legal and have no compatible supertile, so C3 must fail.

| liveness | enclosures | dead | (U) fails | (Pr) fails |
|---|---|---|---|---|
| plain extendability | 2112 | 1008 | 847 | 112 |
| with propagation (`use_prop=True`, the default of `HCert`) | 2112 | 1855 | 0 | 0 |

With propagation a tile without a compatible supertile makes its patch dead by definition, so the control passes. We therefore
use plain extendability everywhere, as the README's command for Theorem A does. (`python3 n4/cert_c.py control`; the run is by
`c/claim1.c` with a node limit of 20 000, and 98 of its searches are cut off, which count as live.)

## Run

```bash
python3 n4/candidates4.py           # the 36 classes; checks homochirality and invariance
python3 n4/cert6_fast.py 3          # N = 3 with cert6.py's functions in the new order, against cert6.claim1 (1 s)
python3 n4/cert6_fast.py 4 0        # class 0: C1, C2, C3 with cert6.py's functions only (about 20 minutes)
python3 n4/cert_c.py --tests        # the C programs against cert6.py: N = 3 in full, N = 4 class 0 (2 minutes; needs cc)
python3 n4/cert_c.py classes        # all 36 classes in C (about 25 minutes on two cores)
python3 n4/cert_c.py control        # the control above (3 minutes)
```

| file | content |
|---|---|
| `candidates4.py` | the 36 classes as frame dictionaries |
| `cert6_fast.py` | C1, C2, C3 with `cert6.py` imported unchanged; fail-first enclosures; liveness only where needed |
| `c/closure.c` | coarsening closure in C (N = 2, 3, 4), with a failure test by witness poses for family scans |
| `c/claim1.c` | C2 and C3 in C: a port of `cert6.py` for the trivial subgroup |
| `cert_c.py` | builds and runs the C programs; tests against `cert6.py`; the control |

The scan of the family (`closure.c` with witnesses, 95 minutes on two cores), the other families (D_4, both Klein groups: all
fail; Z_4 and the double transposition: sampled, all fail) and the comparison of every enclosure of four classes with
`cert6.HCert` are in the repository named at the top.

## What is not established

- The order of the tests in C3 and the fail-first search are ours. For 32 of the 36 classes C3 rests on the C port alone.
- Proposition 7.1 and its use for N = 4 are the paper's; lattice registration is assumed as there.
- The scans fixed π_0000 = id in addition to π_0 = id.
- Many other assignments near these pass as well (60 of 60 unsymmetric ones tried). The cells of the children do not depend on
  the frames, so all of them force the same unmarked tilings; how the markings are related is not known.
