/* closure.c (t17_frames.c of https://github.com/brentharts/spectre-monotile-py, research/toymodel_v17) - the coarsening closure of a frame assignment of the N-dimensional chair, N = 2, 3, 4, in C.
 *
 * Definitions: D. Kamenetsky, arXiv:2610.00916 (chairN.py, cert3.language, cert6.sigma and cert6.closure of this repository,
 * for the trivial subgroup).  Checked against them by n4/cert_c.py --tests.  It exists because the Python takes about a second for the first step
 * of one N = 4 assignment, and a family scan needs the whole closure of each.
 *
 *   cc -O2 -o closure closure.c
 *   ./closure N [maxP [maxit [full|- [witness file]]]] < assignments
 *
 * Input: one assignment per line, 2^N - 1 permutations of the axes as digit strings, for the outer children v in the
 * order of itertools.product((0,1), repeat=N) without (1,...,1); the first, for v = 0, must be the identity.
 *   N = 3 example (the certified assignment):  012 021 210 120 102 012 201
 * Output, one line per assignment:
 *   STATUS  P0 S0 OFF0 NEW0  |  P sizes along the closure  |  Sigma sizes along the closure
 * with P0 = |P0| (the contacts of the hierarchy), S0 = |Sigma(P0)|, OFF0 its offset poses, NEW0 its aligned poses
 * (halved) that are not in P0, and STATUS one of
 *   closed      the closure stopped with no offset pose and Sigma(P) = 2 P: the certificate passes
 *   smaller     the closure stopped with Sigma(P) / 2 a proper subset of P
 *   offset      a supertile pose with an odd translation is admissible: the assignment fails.  This is rigorous at any
 *               step, because Sigma(P) grows with P and every P along the closure is contained in the closed set.
 *   cap         |P| passed maxP (default 4000) before either happened: undecided
 *   maxit       maxit steps (default 12) without either: undecided
 * Without the fourth argument each step after the first begins with a search over the odd candidates only and stops
 * if one is admissible (the Sigma size of that step is then printed as -1); with it every step is completed, as in
 * cert6.closure.
 * With a witness file (fifth argument; N = 4 format: group index and four translations per line) the offset poses that
 * failed earlier assignments are tried first, by the lazy membership test explained above main; the output line is then
 *   offset P0 0 0 0 | witness INDEX at step STEP |
 * and new witnesses found by the full search are appended to the file.
 * With T17_BRUTE set in the environment, an assignment that closes is checked once more by sigma_brute (a line "brute: ...").
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define MAXN 4
#define MAXG 384
#define MAXC 16                      /* children of a supertile */
#define MAXL 15                      /* cubes of a tile */

static int N, NG, NC, NL;
static int GP[MAXG][MAXN], GS[MAXG][MAXN];
static short MUL[MAXG][MAXG], INV[MAXG];
static short CODE[1 << 12];
static int LOC[MAXL][MAXN];

typedef struct { short g; int t[MAXN]; } Pose;

static void die(const char *m) { fprintf(stderr, "closure: %s\n", m); exit(1); }

/* ---------------------------------------------------------------- signed permutations: g(x)_i = s_i x[p_i] */
static int code_of(const int *p, const int *s) { int c = 0; for (int i = 0; i < N; i++) c |= (p[i] | ((s[i] < 0) << 2)) << (3 * i); return c; }
static void apply(int g, const int *x, int *out) { int y[MAXN]; for (int i = 0; i < N; i++) y[i] = GS[g][i] * x[GP[g][i]]; memcpy(out, y, N * sizeof(int)); }

static void build_group(void)
{
    int p[MAXN];
    memset(CODE, -1, sizeof(CODE)); NG = 0;
    int tot = 1; for (int i = 0; i < N; i++) tot *= N;
    for (int c = 0; c < tot; c++) {
        int x = c, ok = 1, seen = 0;
        for (int i = 0; i < N; i++) { p[i] = x % N; x /= N; if (seen >> p[i] & 1) ok = 0; seen |= 1 << p[i]; }
        if (!ok) continue;
        for (int sg = 0; sg < (1 << N); sg++) {
            for (int i = 0; i < N; i++) { GP[NG][i] = p[i]; GS[NG][i] = (sg >> i & 1) ? -1 : 1; }
            CODE[code_of(GP[NG], GS[NG])] = (short)NG; NG++;
        }
    }
    for (int a = 0; a < NG; a++) for (int b = 0; b < NG; b++) {          /* (a b)(x) = a(b(x)) */
        int q[MAXN], s[MAXN];
        for (int i = 0; i < N; i++) { q[i] = GP[b][GP[a][i]]; s[i] = GS[a][i] * GS[b][GP[a][i]]; }
        MUL[a][b] = CODE[code_of(q, s)];
    }
    int id[MAXN], one[MAXN]; for (int i = 0; i < N; i++) { id[i] = i; one[i] = 1; }
    int e = CODE[code_of(id, one)];
    for (int a = 0; a < NG; a++) for (int b = 0; b < NG; b++) if (MUL[a][b] == e) INV[a] = (short)b;
}

/* ---------------------------------------------------------------- hash map uint64 -> int (open addressing) */
typedef struct { uint64_t *k; int *v; size_t cap, n; } Map;
#define EMPTY UINT64_MAX
static void map_init(Map *m, size_t cap) { m->cap = cap; m->n = 0; m->k = malloc(cap * sizeof(uint64_t)); m->v = malloc(cap * sizeof(int)); if (!m->k || !m->v) die("memory"); memset(m->k, 0xff, cap * sizeof(uint64_t)); }
static void map_free(Map *m) { free(m->k); free(m->v); }
static inline size_t hmix(uint64_t x) { x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33; return (size_t)x; }
static int *map_find(const Map *m, uint64_t key) { size_t i = hmix(key) & (m->cap - 1); while (m->k[i] != EMPTY) { if (m->k[i] == key) return &m->v[i]; i = (i + 1) & (m->cap - 1); } return 0; }
static void map_put(Map *m, uint64_t key, int val);
static void map_grow(Map *m) { Map o = *m; map_init(m, o.cap * 2); for (size_t i = 0; i < o.cap; i++) if (o.k[i] != EMPTY) map_put(m, o.k[i], o.v[i]); map_free(&o); }
static void map_put(Map *m, uint64_t key, int val)
{
    if (2 * (m->n + 1) > m->cap) map_grow(m);
    size_t i = hmix(key) & (m->cap - 1);
    while (m->k[i] != EMPTY) { if (m->k[i] == key) { m->v[i] = val; return; } i = (i + 1) & (m->cap - 1); }
    m->k[i] = key; m->v[i] = val; m->n++;
}

static inline uint64_t pose_key(const Pose *p)
{
    uint64_t k = (uint64_t)p->g;
    for (int i = 0; i < N; i++) { int x = p->t[i] + 2048; if (x < 0 || x >= 4096) die("translation out of range"); k |= (uint64_t)x << (9 + 12 * i); }
    return k;
}
static inline uint64_t cube_key(const int *c) { uint64_t k = 0; for (int i = 0; i < N; i++) { int x = c[i] + 2048; if (x < 0 || x >= 4096) die("cube out of range"); k |= (uint64_t)x << (12 * i); } return k; }

/* a set of poses that remembers its elements in order of insertion */
typedef struct { Map m; Pose *a; size_t n, cap; } PSet;
static void ps_init(PSet *s) { map_init(&s->m, 1024); s->n = 0; s->cap = 256; s->a = malloc(s->cap * sizeof(Pose)); }
static void ps_free(PSet *s) { map_free(&s->m); free(s->a); }
static int ps_has(const PSet *s, const Pose *p) { return map_find(&s->m, pose_key(p)) != 0; }
static int ps_add(PSet *s, const Pose *p)
{
    uint64_t k = pose_key(p);
    if (map_find(&s->m, k)) return 0;
    if (s->n == s->cap) { s->cap *= 2; s->a = realloc(s->a, s->cap * sizeof(Pose)); if (!s->a) die("memory"); }
    s->a[s->n] = *p; map_put(&s->m, k, (int)s->n); s->n++; return 1;
}

/* ---------------------------------------------------------------- the chair and its supertile */
static Pose CH[MAXC];                /* children: (id, (1,...,1)) and (D_s(v) pi_v, 4 v) */
static Pose S0[MAXC];                /* kids of the reference supertile: the children themselves */
static Pose SLOT[MAXC];              /* (h^-1, -h^-1 tau): the supertile whose child (h, tau) is the reference tile */
static short IDG;

static void rel(const Pose *A, const Pose *B, Pose *r) { int d[MAXN]; for (int i = 0; i < N; i++) d[i] = B->t[i] - A->t[i]; r->g = MUL[INV[A->g]][B->g]; apply(INV[A->g], d, r->t); }
static void absolute(const Pose *A, const Pose *p, Pose *r) { int d[MAXN]; apply(A->g, p->t, d); r->g = MUL[A->g][p->g]; for (int i = 0; i < N; i++) r->t[i] = A->t[i] + d[i]; }
static void kids(const Pose *S, Pose *out) { for (int c = 0; c < NC; c++) absolute(S, &CH[c], &out[c]); }
static void cubes(const Pose *p, int out[MAXL][MAXN]) { for (int l = 0; l < NL; l++) { apply(p->g, LOC[l], out[l]); for (int i = 0; i < N; i++) out[l][i] += 2 * p->t[i]; } }

static void set_assignment(int perm[MAXC][MAXN])
{
    int id[MAXN], one[MAXN], s[MAXN];
    for (int i = 0; i < N; i++) { id[i] = i; one[i] = 1; }
    IDG = CODE[code_of(id, one)];
    CH[0].g = IDG; for (int i = 0; i < N; i++) CH[0].t[i] = 1;
    for (int k = 0; k < NC - 1; k++) {                 /* v = k in the order of itertools.product: axis 0 is the highest bit */
        for (int i = 0; i < N; i++) { int vi = (k >> (N - 1 - i)) & 1; s[i] = vi ? -1 : 1; CH[k + 1].t[i] = 4 * vi; }
        CH[k + 1].g = CODE[code_of(perm[k], s)];
    }
    Pose ref; ref.g = IDG; memset(ref.t, 0, sizeof(ref.t));
    kids(&ref, S0);
    for (int c = 0; c < NC; c++) { int d[MAXN]; SLOT[c].g = INV[CH[c].g]; apply(SLOT[c].g, CH[c].t, d); for (int i = 0; i < N; i++) SLOT[c].t[i] = -d[i]; }
    /* the children must tile the doubled chair: cells 2u + 1, u in {0..3}^N with some coordinate below 2 */
    Map seen; map_init(&seen, 1024); int cb[MAXL][MAXN];
    for (int c = 0; c < NC; c++) { cubes(&S0[c], cb); for (int l = 0; l < NL; l++) {
        int low = 0; for (int i = 0; i < N; i++) { if (cb[l][i] < 1 || cb[l][i] > 7 || !(cb[l][i] & 1)) die("a child leaves the doubled chair"); if (cb[l][i] < 4) low = 1; }
        if (!low || map_find(&seen, cube_key(cb[l]))) die("the children do not tile the doubled chair");
        map_put(&seen, cube_key(cb[l]), 1); } }
    map_free(&seen);
}

/* contacts(tiles): the relative poses of all pairs of tiles that share a facet of a cube, added to out */
static void contacts(const Pose *tiles, int n, PSet *out)
{
    Map owner; map_init(&owner, 2048); static int cb[2 * MAXC][MAXL][MAXN];
    for (int i = 0; i < n; i++) { cubes(&tiles[i], cb[i]); for (int l = 0; l < NL; l++) map_put(&owner, cube_key(cb[i][l]), i); }
    for (int i = 0; i < n; i++) for (int l = 0; l < NL; l++) for (int a = 0; a < N; a++) for (int sg = -2; sg <= 2; sg += 4) {
        int c[MAXN]; memcpy(c, cb[i][l], sizeof(c)); c[a] += sg;
        int *j = map_find(&owner, cube_key(c));
        if (j && *j != i) { Pose r; rel(&tiles[i], &tiles[*j], &r); ps_add(out, &r); }
    }
    map_free(&owner);
}

/* P0: the least set with P = P1 u X(P), X(p) the contacts of the reference supertile and the supertile at (p.g, 2 p.t) */
static void language(PSet *A)
{
    Pose both[2 * MAXC];
    memcpy(both, S0, NC * sizeof(Pose));
    contacts(S0, NC, A);
    for (size_t k = 0; k < A->n; k++) {
        Pose S = A->a[k]; for (int i = 0; i < N; i++) S.t[i] *= 2;
        kids(&S, both + NC);
        contacts(both, 2 * NC, A);
    }
}

/* geometry of a relative pose: 0 the tiles overlap, 1 they share a facet of a cube, 2 neither */
static Map GEO;
static int geometry(const Pose *r)
{
    uint64_t k = pose_key(r); int *f = map_find(&GEO, k); if (f) return *f;
    int far = 0; for (int i = 0; i < N; i++) if (r->t[i] > 4 || r->t[i] < -4) far = 1;   /* the cubes of r lie within 3 of 2 t in each coordinate, those of the reference tile at 1 and 3 */
    int st = 2;
    if (!far) {
        int cb[MAXL][MAXN]; cubes(r, cb);
        for (int a = 0; a < NL && st; a++) for (int b = 0; b < NL; b++) {
            int diff = 0, big = 0;
            for (int i = 0; i < N; i++) { int d = cb[b][i] - LOC[a][i]; if (d) { diff++; if (d != 2 && d != -2) big = 1; } }
            if (diff == 0) { st = 0; break; }
            if (diff == 1 && !big) st = 1;
        }
    }
    map_put(&GEO, k, st); return st;
}

/* Sigma(P): supertile poses touching the reference supertile with every pair of children disjoint and, where they touch, in P.
 * Returns the number found; *off the offset ones; adds the halved aligned ones that are not in P to fresh.
 * With stop, returns at the first offset pose (the count is then a lower bound). */
static long sigma(const PSet *P, PSet *fresh, long *off, int stop)
{
    PSet seen; ps_init(&seen); long count = 0; *off = 0; Pose K[MAXC];
    for (int a = 0; a < NC; a++) for (size_t k = 0; k < P->n; k++) {
        Pose b; absolute(&S0[a], &P->a[k], &b);
        for (int c = 0; c < NC; c++) {
            Pose S; absolute(&b, &SLOT[c], &S);
            if (!ps_add(&seen, &S)) continue;
            kids(&S, K);
            int ok = 1;
            for (int x = 0; x < NC && ok; x++) for (int y = 0; y < NC; y++) {
                Pose r; rel(&S0[x], &K[y], &r);
                int st = geometry(&r);
                if (st == 0 || (st == 1 && !ps_has(P, &r))) { ok = 0; break; }
            }
            if (!ok) continue;
            count++;
            int odd = 0; for (int i = 0; i < N; i++) if (S.t[i] & 1) odd = 1;
            if (odd) { (*off)++; if (stop) { ps_free(&seen); return count; } continue; }
            Pose h = S; for (int i = 0; i < N; i++) h.t[i] = S.t[i] / 2;      /* exact: all even */
            if (!ps_has(P, &h)) ps_add(fresh, &h);
        }
    }
    ps_free(&seen); return count;
}

/* Is some supertile pose with an odd translation admissible under P?  The same search as sigma, over the odd candidates only. */
static int offset_exists(const PSet *P, Pose *wit)
{
    PSet seen; ps_init(&seen); Pose K[MAXC]; int found = 0;
    for (int a = 0; a < NC && !found; a++) for (size_t k = 0; k < P->n && !found; k++) {
        Pose b; absolute(&S0[a], &P->a[k], &b);
        for (int c = 0; c < NC; c++) {
            Pose S; absolute(&b, &SLOT[c], &S);
            int odd = 0; for (int i = 0; i < N; i++) if (S.t[i] & 1) odd = 1;
            if (!odd || !ps_add(&seen, &S)) continue;
            kids(&S, K);
            int ok = 1;
            for (int x = 0; x < NC && ok; x++) for (int y = 0; y < NC; y++) {
                Pose r; rel(&S0[x], &K[y], &r);
                int st = geometry(&r);
                if (st == 0 || (st == 1 && !ps_has(P, &r))) { ok = 0; break; }
            }
            if (ok) { found = 1; *wit = S; break; }
        }
    }
    ps_free(&seen); return found;
}

/* A check of Sigma(P) that does not use the way sigma() finds its candidates: every signed permutation G and every
 * translation T for which the bounding boxes of the two supertiles are within one cube of each other is tested directly.
 * -> the number of admissible poses; *off the offset ones; *notin the aligned ones whose half is not in P. */
static long sigma_brute(const PSet *P, long *off, long *notin)
{
    long count = 0; *off = 0; *notin = 0; Pose S, K[MAXC]; int lo[MAXN], hi[MAXN], T[MAXN], a[MAXN], b[MAXN];
    for (int i = 0; i < N; i++) { a[i] = 1; b[i] = 7; }
    for (int g = 0; g < NG; g++) {
        int ga[MAXN], gb[MAXN]; apply(g, a, ga); apply(g, b, gb);
        for (int i = 0; i < N; i++) { lo[i] = ga[i] < gb[i] ? ga[i] : gb[i]; hi[i] = ga[i] < gb[i] ? gb[i] : ga[i]; }
        /* the supertile at (g, T) lies in [lo + 2T, hi + 2T]; the reference one in [1, 7]: touching needs lo + 2T <= 9 and hi + 2T >= -1 */
        int tmin[MAXN] = {0}, tmax[MAXN] = {0}, t[MAXN] = {0};
        for (int i = 0; i < N; i++) { tmin[i] = -(hi[i] + 1) / 2 - 1; tmax[i] = (9 - lo[i]) / 2 + 1; t[i] = tmin[i]; }
        for (;;) {
            int near = 1; for (int i = 0; i < N; i++) { T[i] = t[i]; if (lo[i] + 2 * t[i] > 9 || hi[i] + 2 * t[i] < -1) near = 0; }
            if (near) {
                S.g = (short)g; memcpy(S.t, T, N * sizeof(int)); kids(&S, K);
                int ok = 1, touch = 0;
                for (int x = 0; x < NC && ok; x++) for (int y = 0; y < NC; y++) {
                    Pose r; rel(&S0[x], &K[y], &r); int st = geometry(&r);
                    if (st == 0 || (st == 1 && !ps_has(P, &r))) { ok = 0; break; }
                    if (st == 1) touch = 1;
                }
                if (ok && touch) {
                    count++; int odd = 0; for (int i = 0; i < N; i++) if (T[i] & 1) odd = 1;
                    if (odd) (*off)++;
                    else { Pose h = S; for (int i = 0; i < N; i++) h.t[i] /= 2; if (!ps_has(P, &h)) (*notin)++; }
                }
            }
            int i = 0; while (i < N && ++t[i] > tmax[i]) { t[i] = tmin[i]; i++; }
            if (i == N) break;
        }
    }
    return count;
}

/* ---------------------------------------------------------------- witnesses: a failure without building the sets
 * Along the closure P_0 = P0 and P_{k+1} = P_k u { S / 2 : S in Sigma(P_k) }, as long as no offset pose has appeared.  So
 *     r in P_{k+1}   iff   r in P_k, or the supertile pose 2 r is admissible under P_k,
 * and a supertile pose is admissible under P_k iff it touches the reference supertile, no two children overlap, and every
 * touching pair of children is in P_k.  This decides membership pose by pose, with a memo per level.  A list of offset
 * poses that failed earlier assignments (the witnesses) is tried first: if one is admissible under P_k the assignment
 * fails, as rigorously as by the full search (the lazily defined sets are the sets of the closure, and if the closure
 * had stopped earlier it would have stopped on an offset pose).  Only when no witness works is the full search run. */
#define LEVELS 3
static Map MEMO[LEVELS + 1];
static const PSet *LAZY_P0;
static int in_level(int k, const Pose *r);
static int admissible(int k, const Pose *S)
{
    Pose K[MAXC]; kids(S, K); int touch = 0;
    for (int x = 0; x < NC; x++) for (int y = 0; y < NC; y++) {
        Pose r; rel(&S0[x], &K[y], &r);
        int st = geometry(&r);
        if (st == 0) return 0;
        if (st == 1) { touch = 1; if (!in_level(k, &r)) return 0; }
    }
    return touch;
}
static int in_level(int k, const Pose *r)
{
    if (k == 0) return ps_has(LAZY_P0, r);
    uint64_t key = pose_key(r); int *f = map_find(&MEMO[k], key); if (f) return *f;
    int v = in_level(k - 1, r);
    if (!v) { Pose S = *r; for (int i = 0; i < N; i++) S.t[i] *= 2; v = admissible(k - 1, &S); }
    map_put(&MEMO[k], key, v); return v;
}
static Pose *WIT; static long *WHIT; static int NWIT = 0, WCAP = 0;
static void wit_add(const Pose *S) { if (NWIT == WCAP) { WCAP = WCAP ? 2 * WCAP : 64; WIT = realloc(WIT, WCAP * sizeof(Pose)); WHIT = realloc(WHIT, WCAP * sizeof(long)); } WIT[NWIT] = *S; WHIT[NWIT] = 0; NWIT++; }
/* -> the level (1 = under P0, 2, 3) at which some witness is admissible, 0 if none; *which = its index */
static int try_witnesses(const PSet *P0, int *which)
{
    LAZY_P0 = P0; for (int k = 1; k <= LEVELS; k++) map_init(&MEMO[k], 1 << 10);
    int level = 0;
    for (int k = 0; k < LEVELS && !level; k++) for (int w = 0; w < NWIT; w++) if (admissible(k, &WIT[w])) {
        level = k + 1; *which = w; WHIT[w]++;
        if (w > 0 && WHIT[w] > WHIT[w - 1]) { Pose t = WIT[w]; WIT[w] = WIT[w - 1]; WIT[w - 1] = t; long h = WHIT[w]; WHIT[w] = WHIT[w - 1]; WHIT[w - 1] = h; *which = w - 1; }
        break;
    }
    for (int k = 1; k <= LEVELS; k++) map_free(&MEMO[k]);
    return level;
}

#ifndef T17_NO_MAIN
int main(int argc, char **argv)
{
    if (argc < 2) die("usage: closure N [maxP [maxit [full|- [witness file]]]] < assignments");
    N = atoi(argv[1]); if (N < 2 || N > MAXN) die("N must be 2, 3 or 4");
    long maxP = argc > 2 ? atol(argv[2]) : 4000; int maxit = argc > 3 ? atoi(argv[3]) : 12, full = argc > 4 && !strcmp(argv[4], "full");
    const char *wfile = argc > 5 ? argv[5] : 0;
    if (wfile) { FILE *wf = fopen(wfile, "r"); if (wf) { Pose S; int g; int t[MAXN] = {0};
        while (fscanf(wf, "%d %d %d %d %d", &g, &t[0], &t[1], &t[2], &t[3]) == 5) { S.g = (short)g; memcpy(S.t, t, sizeof(t)); wit_add(&S); } fclose(wf); } }
    NC = 1 << N; NL = NC - 1;
    build_group();
    { int l = 0; for (int u = 0; u < NC; u++) { if (u == NC - 1) continue; for (int i = 0; i < N; i++) LOC[l][i] = 2 * ((u >> (N - 1 - i)) & 1) + 1; l++; } }
    char line[4096]; int perm[MAXC][MAXN];
    while (fgets(line, sizeof(line), stdin)) {
        char *tok = strtok(line, " \t\r\n"); int k = 0;
        if (!tok || tok[0] == '#') continue;
        for (; tok && k < NC - 1; tok = strtok(0, " \t\r\n"), k++) {
            if ((int)strlen(tok) != N) die("a permutation has the wrong length");
            int seen = 0; for (int i = 0; i < N; i++) { perm[k][i] = tok[i] - '0'; if (perm[k][i] < 0 || perm[k][i] >= N || (seen >> perm[k][i] & 1)) die("not a permutation"); seen |= 1 << perm[k][i]; }
        }
        if (k != NC - 1) die("an assignment needs 2^N - 1 permutations");
        for (int i = 0; i < N; i++) if (perm[0][i] != i) die("the permutation of the child v = 0 must be the identity");
        set_assignment(perm);
        map_init(&GEO, 1 << 12);
        PSet P; ps_init(&P); language(&P);
        long sizes[64], sig[64]; int ns = 0, ng = 0; sizes[ns++] = (long)P.n;
        if (wfile && NWIT) { int which = 0, level = try_witnesses(&P, &which);
            if (level) { printf("offset %ld 0 0 0 | witness %d at step %d |\n", (long)P.n, which, level); fflush(stdout); ps_free(&P); map_free(&GEO); continue; } }
        long P0 = (long)P.n, S0n = 0, off0 = 0, new0 = 0; const char *status = "maxit";
        for (int it = 0; it < maxit; it++) {
            PSet fresh; ps_init(&fresh); long off;
            Pose wit;
            if (it > 0 && !full && offset_exists(&P, &wit)) { sig[ng++] = -1; status = "offset"; ps_free(&fresh);
                if (wfile) { wit_add(&wit); FILE *wf = fopen(wfile, "a"); if (wf) { int t[MAXN] = {0}; memcpy(t, wit.t, N * sizeof(int)); fprintf(wf, "%d %d %d %d %d\n", wit.g, t[0], t[1], t[2], t[3]); fclose(wf); } }
                break; }
            long cnt = sigma(&P, &fresh, &off, 0);
            if (it == 0) { S0n = cnt; off0 = off; new0 = (long)fresh.n; }
            sig[ng++] = cnt;
            if (off) { status = "offset"; ps_free(&fresh); break; }
            if (fresh.n == 0) { status = (cnt == (long)P.n) ? "closed" : "smaller"; ps_free(&fresh); break; }
            for (size_t i = 0; i < fresh.n; i++) ps_add(&P, &fresh.a[i]);
            ps_free(&fresh);
            sizes[ns++] = (long)P.n;
            if ((long)P.n > maxP) { status = "cap"; break; }
        }
        if (getenv("T17_BRUTE") && !strcmp(status, "closed")) {       /* the certificate again, by exhaustion over all poses */
            long boff, bnot, bc = sigma_brute(&P, &boff, &bnot);
            printf("brute: %ld admissible supertile poses, %ld offset, %ld aligned with half not in P; |P| = %ld: %s\n", bc, boff, bnot, (long)P.n,
                   (bc == (long)P.n && !boff && !bnot) ? "Sigma(P) = 2 P confirmed" : "MISMATCH");
        }
        printf("%s %ld %ld %ld %ld |", status, P0, S0n, off0, new0);
        for (int i = 0; i < ns; i++) printf(" %ld", sizes[i]);
        printf(" |");
        for (int i = 0; i < ng; i++) printf(" %ld", sig[i]);
        printf("\n"); fflush(stdout);
        ps_free(&P); map_free(&GEO);
    }
    return 0;
}
#endif
