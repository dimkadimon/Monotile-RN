/* claim1.c (t17_c3.c of https://github.com/brentharts/spectre-monotile-py, research/toymodel_v17) - condition C3 (the enclosure analysis, "Claim 1") of D. Kamenetsky, arXiv:2610.00916, in C.
 *
 * This is a port of cert6.py of https://github.com/dimkadimon/Monotile-RN (MIT licence) for the trivial subgroup H:
 * HCert.compat, enclosed, propagate, live, _dfs, enclosures_given and claim1, function by function, on top of the
 * closure of closure.c.  The Python needs minutes for one live enclosure in four dimensions, and a tile there has
 * more than 10^5 enclosures.
 *
 *   cc -O2 -o claim1 claim1.c          (closure.c must be in the same directory)
 *   ./claim1 N lo hi [node_limit [dump|strict]] < one assignment line (as for closure)
 *
 * For the origin tile T and each complete enclosure E of it by tiles in poses of P* (number lo to hi - 1 in the order
 * of the search), one line:
 *   n dead                    T u E has no extension that covers the open panels of its tiles
 *   n typeA                   exactly one supertile containing T is compatible with T u E, and all its children are in it
 *   n typeB jl jd             exactly one, some children missing, the central child U present; for every enclosure EU of U
 *                             given the patch: the missing children are all there (jl of them), or the joint patch is dead (jd)
 *   n U_fail k                k != 1 compatible supertiles                        (C3 fails)
 *   n Pr_fail / Pr_fail_noU   a live joint patch without the missing children     (C3 fails)
 * Before these, a line "# C1 closed ... C2 ... tight" (the program stops if the assignment is not coarsening-closed).
 * and "limit" after a line when a liveness search passed node_limit nodes (default 2 000 000; such a search counts as
 * live, as in cert6.py, and the certificate then does not hold).  A last line "# summary ..." adds them up.
 * Liveness is plain extendability, cert6.py's "noprop": the paper's Theorem A was run that way.  With T17_C3_PROP set, an
 * extension must also give every enclosed tile a compatible supertile (cert6.py's default).  That presupposes part of what
 * is to be shown: a patch of another hierarchy then counts as dead.
 * With T17_C3_ORDER_FIRST set, the enclosures are searched in cert6.py's own order (the first uncovered panel, no look-ahead);
 * the line "# enclosure search" gives a fingerprint of the set found, which must not depend on the order.
 * With T17_C3_UNION="a second closed assignment" the rule is the union of the two closed sets, with the supertiles of the
 * first (a control: patches of the second hierarchy are then legal and have no compatible supertile; (U) must fail).
 * With T17_C3_LOOSE=k in the environment k per thousand of all touching poses, drawn at random, are allowed besides P*
 * (a control: the rule is then no longer the hierarchy's, and the certificate must fail; the C1 and C2 line is not meaningful).
 * With "dump" the enclosures are printed instead ("E n: perm/signs/t ..."), for a comparison with cert6.py.
 * With "strict" the liveness of every enclosure is tested first, as cert6.py does; without it, only where the verdict
 * depends on it (see main).  The two give the same verdict for every enclosure; under the default an enclosure that
 * passes without a liveness test is listed as typeA or typeB even if it is dead.
 */
#define T17_NO_MAIN
#include "closure.c"

#define MAXT 4096                    /* tiles in a patch */
#define MAXCAND 1024                 /* candidate tiles around a centre (|P*|) */
#define MW (MAXCAND / 64)

typedef struct { Pose p; int c[MAXL][MAXN]; uint64_t key; } Tile;

static const PSet *PS;               /* P* */
static int NPAN;                     /* local panels */
static int PAN_L[MAXL * 2 * MAXN], PAN_D[MAXL * 2 * MAXN];      /* local cube index, local direction 0..2N-1 (axis * 2 + (negative)) */
static int PANIDX[MAXL][2 * MAXN];   /* (local cube, local direction) -> panel index or -1 */
static int *COVER[MAXL * 2 * MAXN], NCOVER[MAXL * 2 * MAXN];    /* panel -> indices into PS->a of the poses that cover it */
static long NODE_LIMIT = 2000000, NODES; static int LIMIT_HIT; static long LIMITS = 0;

static void mk_tile(const Pose *p, Tile *t) { t->p = *p; cubes(p, t->c); t->key = pose_key(p); }
static void dir_vec(int d, int *v) { memset(v, 0, MAXN * sizeof(int)); v[d >> 1] = (d & 1) ? -2 : 2; }
static int dir_of(const int *v) { for (int i = 0; i < N; i++) if (v[i]) return 2 * i + (v[i] < 0); die("zero direction"); return 0; }

static int pair_ok(const Pose *A, const Pose *B)
{
    Pose r; rel(A, B, &r);
    for (int i = 0; i < N; i++) if (r.t[i] > 4 || r.t[i] < -4) return 1;
    int st = geometry(&r);
    return st == 2 || (st == 1 && ps_has(PS, &r));
}

static void setup_panels(void)
{
    Map loc; map_init(&loc, 64); NPAN = 0;
    for (int l = 0; l < NL; l++) map_put(&loc, cube_key(LOC[l]), l);
    for (int l = 0; l < NL; l++) for (int d = 0; d < 2 * N; d++) {
        int v[MAXN], x[MAXN]; dir_vec(d, v); for (int i = 0; i < N; i++) x[i] = LOC[l][i] + v[i];
        if (map_find(&loc, cube_key(x))) { PANIDX[l][d] = -1; continue; }
        PANIDX[l][d] = NPAN; PAN_L[NPAN] = l; PAN_D[NPAN] = d; NPAN++;
    }
    map_free(&loc);
    if (NPAN != N * (1 << N)) die("panel count");
    for (int k = 0; k < NPAN; k++) { COVER[k] = malloc(PS->n * sizeof(int)); NCOVER[k] = 0; }
    for (size_t i = 0; i < PS->n; i++) {
        int cb[MAXL][MAXN]; cubes(&PS->a[i], cb);
        for (int k = 0; k < NPAN; k++) {
            int v[MAXN], x[MAXN]; dir_vec(PAN_D[k], v); for (int a = 0; a < N; a++) x[a] = LOC[PAN_L[k]][a] + v[a];
            for (int l = 0; l < NL; l++) if (!memcmp(cb[l], x, N * sizeof(int))) { COVER[k][NCOVER[k]++] = (int)i; break; }
        }
    }
}

/* ---------------------------------------------------------------- a patch: tiles, the cubes they occupy, decoded flags */
static Tile TL[MAXT]; static int NT; static char DEC[MAXT];
static Map OCC, TIDX;                /* cube -> tile index; pose -> tile index */
static uint64_t *CUBELOG; static long NCUBELOG, CUBELOG_CAP;   /* for undo: the cube keys added */
static int DECLOG[1 << 20], NDECLOG;

static void map_del(Map *m, uint64_t key)          /* open addressing with backward shift */
{
    size_t i = hmix(key) & (m->cap - 1);
    while (m->k[i] != EMPTY && m->k[i] != key) i = (i + 1) & (m->cap - 1);
    if (m->k[i] == EMPTY) return;
    size_t j = i;
    for (;;) {
        j = (j + 1) & (m->cap - 1);
        if (m->k[j] == EMPTY) break;
        size_t h = hmix(m->k[j]) & (m->cap - 1);
        if ((i <= j) ? (h <= i || h > j) : (h <= i && h > j)) { m->k[i] = m->k[j]; m->v[i] = m->v[j]; i = j; }
    }
    m->k[i] = EMPTY; m->n--;
}
static void patch_reset(void) { if (OCC.cap) { map_free(&OCC); map_free(&TIDX); } map_init(&OCC, 1 << 12); map_init(&TIDX, 1 << 10); NT = 0; NCUBELOG = 0; NDECLOG = 0; }
static int patch_find(const Pose *p) { int *f = map_find(&TIDX, pose_key(p)); return f ? *f : -1; }
static int patch_add(const Pose *p)
{
    if (NT == MAXT) die("patch too large");
    mk_tile(p, &TL[NT]); DEC[NT] = 0; map_put(&TIDX, TL[NT].key, NT);
    for (int l = 0; l < NL; l++) {
        uint64_t k = cube_key(TL[NT].c[l]); map_put(&OCC, k, NT);
        if (NCUBELOG == CUBELOG_CAP) { CUBELOG_CAP = CUBELOG_CAP ? 2 * CUBELOG_CAP : 1 << 16; CUBELOG = realloc(CUBELOG, CUBELOG_CAP * sizeof(uint64_t)); }
        CUBELOG[NCUBELOG++] = k;
    }
    return NT++;
}
static void patch_undo(int nt, int ndec)
{
    while (NT > nt) { NT--; map_del(&TIDX, TL[NT].key); for (int l = 0; l < NL; l++) map_del(&OCC, CUBELOG[--NCUBELOG]); }
    while (NDECLOG > ndec) DEC[DECLOG[--NDECLOG]] = 0;
}
static int occupied(const int *x) { return map_find(&OCC, cube_key(x)) != 0; }
static int in_tile(const Tile *t, const int *x) { for (int l = 0; l < NL; l++) if (!memcmp(t->c[l], x, N * sizeof(int))) return 1; return 0; }

/* compat(A, patch): the supertiles that contain tile A and are compatible with the tiles 0..nt-1: each child is one of them,
 * or is disjoint from all their cubes and pairwise admissible with all of them.  -> how many; the last one's children in K. */
static int compat(const Pose *A, int nt, Pose Kout[MAXC])
{
    int found = 0; uint64_t seen[MAXC][MAXC]; Pose K[MAXC];
    for (int c = 0; c < NC; c++) {
        Pose S; absolute(A, &SLOT[c], &S); kids(&S, K);
        int ok = 1;
        for (int k = 0; k < NC && ok; k++) {
            int idx = patch_find(&K[k]);
            if (idx >= 0 && idx < nt) continue;
            int cb[MAXL][MAXN]; cubes(&K[k], cb);
            for (int l = 0; l < NL && ok; l++) { int *o = map_find(&OCC, cube_key(cb[l])); if (o && *o < nt) ok = 0; }
            for (int t = 0; t < nt && ok; t++) if (!pair_ok(&K[k], &TL[t].p)) ok = 0;
        }
        if (!ok) continue;
        uint64_t ks[MAXC]; for (int k = 0; k < NC; k++) ks[k] = pose_key(&K[k]);           /* the same set of children counts once */
        for (int a = 1; a < NC; a++) { uint64_t v = ks[a]; int b = a - 1; while (b >= 0 && ks[b] > v) { ks[b + 1] = ks[b]; b--; } ks[b + 1] = v; }
        int dup = 0; for (int f = 0; f < found && !dup; f++) if (!memcmp(seen[f], ks, NC * sizeof(uint64_t))) dup = 1;
        if (dup) continue;
        memcpy(seen[found], ks, NC * sizeof(uint64_t)); found++; memcpy(Kout, K, NC * sizeof(Pose));
    }
    return found;
}

static int enclosed(const Tile *A)
{
    for (int l = 0; l < NL; l++) for (int d = 0; d < 2 * N; d++) {
        int v[MAXN], x[MAXN]; dir_vec(d, v); for (int i = 0; i < N; i++) x[i] = A->c[l][i] + v[i];
        if (!in_tile(A, x) && !occupied(x)) return 0;
    }
    return 1;
}

/* propagate: every enclosed tile that is not decoded must have a compatible supertile; if it has exactly one, its missing
 * children are added.  -> 0 if some enclosed tile has none. */
static int USE_PROP = 0;             /* cert6.py's use_prop; off here, as in the run behind the paper's Theorem A ("noprop") */
static int propagate(void)
{
    if (!USE_PROP) return 1;
    int changed = 1; Pose K[MAXC];
    while (changed) {
        changed = 0; int n0 = NT;
        for (int a = 0; a < n0; a++) {
            if (DEC[a] || !enclosed(&TL[a])) continue;
            int n = compat(&TL[a].p, NT, K);
            if (n == 0) return 0;
            if (n == 1) {
                DEC[a] = 1; DECLOG[NDECLOG++] = a; if (NDECLOG == (1 << 20)) die("decoded log");
                for (int k = 0; k < NC; k++) if (patch_find(&K[k]) < 0) { patch_add(&K[k]); changed = 1; }
            }
        }
    }
    return 1;
}

/* candidates for the open panel (cube l of tile a, world direction d): tiles A o rp, rp in the cover of the local panel,
 * admissible with every tile of the patch */
static int candidates(int a, int l, int d, Pose *out)
{
    int v[MAXN], lv[MAXN]; dir_vec(d, v); apply(INV[TL[a].p.g], v, lv);
    int k = PANIDX[l][dir_of(lv)]; if (k < 0) die("not a panel"); int n = 0;
    for (int i = 0; i < NCOVER[k]; i++) {
        Pose B; absolute(&TL[a].p, &PS->a[COVER[k][i]], &B);
        int ok = 1; for (int t = 0; t < NT && ok; t++) if (!pair_ok(&B, &TL[t].p)) ok = 0;
        if (ok) out[n++] = B;
    }
    return n;
}

static int dfs(int nmust)
{
    if (++NODES > NODE_LIMIT) { LIMIT_HIT = 1; return 0; }
    static Pose buf[MAXCAND]; Pose *best = 0; int bestn = 0, have = 0;
    for (int a = 0; a < nmust && !(have && bestn == 1); a++) for (int l = 0; l < NL && !(have && bestn == 1); l++) for (int d = 0; d < 2 * N; d++) {
        int v[MAXN], x[MAXN]; dir_vec(d, v); for (int i = 0; i < N; i++) x[i] = TL[a].c[l][i] + v[i];
        if (in_tile(&TL[a], x) || occupied(x)) continue;
        int n = candidates(a, l, d, buf);
        if (n == 0) { free(best); return 0; }
        if (!have || n < bestn) { free(best); best = malloc(n * sizeof(Pose)); memcpy(best, buf, n * sizeof(Pose)); bestn = n; have = 1; if (n == 1) break; }
    }
    if (!have) return 1;
    for (int i = 0; i < bestn; i++) {
        int nt = NT, nd = NDECLOG;
        patch_add(&best[i]);
        if (propagate() && dfs(nmust)) { patch_undo(nt, nd); free(best); return 1; }
        patch_undo(nt, nd);
        if (LIMIT_HIT) { free(best); return 0; }
    }
    free(best); return 0;
}

/* live(patch): the patch (tiles 0..NT-1, all of them "must") extends so that every open panel of its tiles is covered */
static int live(void)
{
    int nmust = NT, nt = NT, nd = NDECLOG;
    if (!propagate()) { patch_undo(nt, nd); return 0; }
    NODES = 0; LIMIT_HIT = 0;
    int r = dfs(nmust);
    patch_undo(nt, nd);
    if (LIMIT_HIT) { LIMITS++; return 1; }
    return r;
}

/* ---------------------------------------------------------------- complete enclosures of a centre, given fixed tiles */
typedef struct { Pose *t; int *start; long n, nt_cap, n_cap, used; } EnclList;
static void el_init(EnclList *e) { e->n = 0; e->used = 0; e->n_cap = 1024; e->nt_cap = 8192; e->start = malloc((e->n_cap + 1) * sizeof(int)); e->t = malloc(e->nt_cap * sizeof(Pose)); e->start[0] = 0; }
static void el_free(EnclList *e) { free(e->start); free(e->t); }
static Pose ECAND[MAXCAND]; static int EM; static uint64_t ECOMP[MAXCAND][MW], ECOV[MAXCAND], EBYP[64][MW];
static int ECH[64]; static int ORDER_FIRST = 0; static long long EBT_NODES = 0;
static void el_push(EnclList *e, int nch)
{
    if (e->n == e->n_cap) { e->n_cap *= 2; e->start = realloc(e->start, (e->n_cap + 1) * sizeof(int)); }
    while (e->used + nch > e->nt_cap) { e->nt_cap *= 2; e->t = realloc(e->t, e->nt_cap * sizeof(Pose)); }
    for (int i = 0; i < nch; i++) e->t[e->used++] = ECAND[ECH[i]];
    e->start[++e->n] = (int)e->used;
}
static void ebt(EnclList *e, int nch, uint64_t covered, const uint64_t *allowed, uint64_t full)
{
    EBT_NODES++;
    if (covered == full) { el_push(e, nch); return; }
    int bestk = -1, bestn = 1 << 30;
    if (ORDER_FIRST) {                 /* cert6.py's own order: the first uncovered panel, no look-ahead */
        for (int k = 0; k < NPAN; k++) if (!(covered >> k & 1)) { bestk = k; break; }
        for (int w = 0; w < MW; w++) { uint64_t m = EBYP[bestk][w] & allowed[w];
            while (m) { int i = w * 64 + __builtin_ctzll(m); m &= m - 1;
                uint64_t al[MW]; for (int q = 0; q < MW; q++) al[q] = allowed[q] & ECOMP[i][q];
                ECH[nch] = i; ebt(e, nch + 1, covered | ECOV[i], al, full); } }
        return;
    }
    for (int k = 0; k < NPAN; k++) if (!(covered >> k & 1)) {
        int n = 0; for (int w = 0; w < MW; w++) n += __builtin_popcountll(EBYP[k][w] & allowed[w]);
        if (n == 0) return;
        if (n < bestn) { bestn = n; bestk = k; if (n == 1) break; }
    }
    for (int w = 0; w < MW; w++) { uint64_t m = EBYP[bestk][w] & allowed[w];
        while (m) { int i = w * 64 + __builtin_ctzll(m); m &= m - 1;
            uint64_t al[MW]; for (int q = 0; q < MW; q++) al[q] = allowed[q] & ECOMP[i][q];
            ECH[nch] = i; ebt(e, nch + 1, covered | ECOV[i], al, full); } }
}
/* centre; fixed tiles = the patch tiles 0..nfixed-1 other than the centre (nfixed = 0: none) */
static void enclosures(const Pose *centre, int nfixed, EnclList *e)
{
    if (PS->n > MAXCAND || NPAN > 64) die("too many candidates or panels");
    Tile C; mk_tile(centre, &C); EM = 0; uint64_t ckey = pose_key(centre);
    for (size_t i = 0; i < PS->n; i++) {
        Pose B; absolute(centre, &PS->a[i], &B);
        int idx = nfixed ? patch_find(&B) : -1, ok = 1;
        if (!(idx >= 0 && idx < nfixed && TL[idx].key != ckey))
            for (int t = 0; t < nfixed && ok; t++) if (TL[t].key != ckey && !pair_ok(&B, &TL[t].p)) ok = 0;
        if (ok) ECAND[EM++] = B;
    }
    memset(ECOMP, 0, sizeof(ECOMP)); memset(EBYP, 0, sizeof(EBYP));
    for (int i = 0; i < EM; i++) for (int j = i + 1; j < EM; j++) if (pair_ok(&ECAND[i], &ECAND[j])) { ECOMP[i][j / 64] |= 1ULL << (j % 64); ECOMP[j][i / 64] |= 1ULL << (i % 64); }
    for (int i = 0; i < EM; i++) {
        Tile B; mk_tile(&ECAND[i], &B); ECOV[i] = 0;
        for (int k = 0; k < NPAN; k++) {       /* the panels of the centre, in its local numbering */
            int lv[MAXN], v[MAXN], x[MAXN]; dir_vec(PAN_D[k], lv); apply(centre->g, lv, v);
            for (int a = 0; a < N; a++) x[a] = C.c[PAN_L[k]][a] + v[a];
            if (in_tile(&B, x)) { ECOV[i] |= 1ULL << k; EBYP[k][i / 64] |= 1ULL << (i % 64); }
        }
    }
    uint64_t all[MW]; memset(all, 0, sizeof(all)); for (int i = 0; i < EM; i++) all[i / 64] |= 1ULL << (i % 64);
    uint64_t full = NPAN == 64 ? ~0ULL : ((1ULL << NPAN) - 1);
    el_init(e); ebt(e, 0, 0, all, full);
}

/* ---------------------------------------------------------------- C2, tightness (cert3.facet_rules, cert6.tightness_H)
 * F* = the facet triples (panel of the reference tile, panel of the other tile, g) of all poses of P*.  P_F* = the touching
 * poses all of whose facet triples are in F*.  Tight: P_F* = P*.  -> |P_F*|; *nF = |F*|, *ntouch = the touching poses. */
static int local_cube(const int *x) { for (int l = 0; l < NL; l++) if (!memcmp(LOC[l], x, N * sizeof(int))) return l; return -1; }
static int triples(const Pose *p, uint64_t *out)
{
    int n = 0, cb[MAXL][MAXN]; cubes(p, cb); int gi = INV[p->g];
    for (int k = 0; k < NPAN; k++) {
        int v[MAXN], x[MAXN]; dir_vec(PAN_D[k], v); for (int a = 0; a < N; a++) x[a] = LOC[PAN_L[k]][a] + v[a];
        int hit = 0; for (int l = 0; l < NL && !hit; l++) if (!memcmp(cb[l], x, N * sizeof(int))) hit = 1;
        if (!hit) continue;
        int y[MAXN], lc[MAXN], nv[MAXN], ld[MAXN];
        for (int a = 0; a < N; a++) { y[a] = x[a] - 2 * p->t[a]; nv[a] = -v[a]; }
        apply(gi, y, lc); apply(gi, nv, ld);
        int l = local_cube(lc); if (l < 0) die("panel triple: not a cube of the tile");
        int pb = PANIDX[l][dir_of(ld)]; if (pb < 0) die("panel triple: not a panel");
        out[n++] = (uint64_t)k | ((uint64_t)pb << 8) | ((uint64_t)p->g << 16);
    }
    return n;
}
static long tightness(long *nF, long *ntouch)
{
    Map F; map_init(&F, 1 << 12); uint64_t tr[MAXL * 2 * MAXN];
    for (size_t i = 0; i < PS->n; i++) { int n = triples(&PS->a[i], tr); for (int k = 0; k < n; k++) map_put(&F, tr[k], 1); }
    *nF = (long)F.n; *ntouch = 0; long pf = 0; Pose r; int t[MAXN] = {0};
    for (int g = 0; g < NG; g++) {
        for (int i = 0; i < N; i++) t[i] = -4;
        for (;;) {
            r.g = (short)g; memset(r.t, 0, sizeof(r.t)); memcpy(r.t, t, N * sizeof(int));
            int cb[MAXL][MAXN]; cubes(&r, cb); int st = 2;        /* geometry without the cache */
            for (int a = 0; a < NL && st; a++) for (int b = 0; b < NL; b++) {
                int diff = 0, big = 0;
                for (int i = 0; i < N; i++) { int d = cb[b][i] - LOC[a][i]; if (d) { diff++; if (d != 2 && d != -2) big = 1; } }
                if (diff == 0) { st = 0; break; }
                if (diff == 1 && !big) st = 1;
            }
            if (st == 1) {
                (*ntouch)++; int n = triples(&r, tr), ok = n > 0;
                for (int k = 0; k < n && ok; k++) if (!map_find(&F, tr[k])) ok = 0;
                if (ok) { pf++; if (!ps_has(PS, &r)) { map_free(&F); return -pf; } }
            }
            int i = 0; while (i < N && ++t[i] > 4) { t[i] = -4; i++; }
            if (i == N) break;
        }
    }
    map_free(&F); return pf;
}

static void print_pose(const Pose *p)
{
    for (int i = 0; i < N; i++) printf("%d", GP[p->g][i]);
    printf("/"); for (int i = 0; i < N; i++) printf("%c", GS[p->g][i] > 0 ? '+' : '-');
    printf("/"); for (int i = 0; i < N; i++) printf(i ? ",%d" : "%d", p->t[i]);
}

int main(int argc, char **argv)
{
    if (argc < 4) die("usage: claim1 N lo hi [node_limit [dump|strict]] < one assignment line");
    N = atoi(argv[1]); if (N < 2 || N > MAXN) die("N must be 2, 3 or 4");
    long lo = atol(argv[2]), hi = atol(argv[3]); if (argc > 4) NODE_LIMIT = atol(argv[4]);
    int dump = argc > 5 && !strcmp(argv[5], "dump"), strict = argc > 5 && !strcmp(argv[5], "strict");
    USE_PROP = getenv("T17_C3_PROP") != 0; ORDER_FIRST = getenv("T17_C3_ORDER_FIRST") != 0;
    NC = 1 << N; NL = NC - 1; build_group();
    { int l = 0; for (int u = 0; u < NC; u++) { if (u == NC - 1) continue; for (int i = 0; i < N; i++) LOC[l][i] = 2 * ((u >> (N - 1 - i)) & 1) + 1; l++; } }
    char line[4096]; int perm[MAXC][MAXN]; if (!fgets(line, sizeof(line), stdin)) die("no assignment");
    { char *tok = strtok(line, " \t\r\n"); int k = 0;
      for (; tok && k < NC - 1; tok = strtok(0, " \t\r\n"), k++) for (int i = 0; i < N; i++) perm[k][i] = tok[i] - '0';
      if (k != NC - 1) die("an assignment needs 2^N - 1 permutations"); }
    map_init(&GEO, 1 << 14);
    static PSet P, P2; int have2 = 0;
    for (int pass = getenv("T17_C3_UNION") ? 0 : 1; pass < 2; pass++) {       /* pass 0: the closed set of a second assignment (a control) */
        int pm[MAXC][MAXN]; memcpy(pm, perm, sizeof(pm));
        if (pass == 0) { char buf[4096]; strncpy(buf, getenv("T17_C3_UNION"), sizeof(buf) - 1); buf[sizeof(buf) - 1] = 0;
            char *tok = strtok(buf, " \t\r\n"); int k = 0;
            for (; tok && k < NC - 1; tok = strtok(0, " \t\r\n"), k++) for (int i = 0; i < N; i++) pm[k][i] = tok[i] - '0';
            if (k != NC - 1) die("T17_C3_UNION needs 2^N - 1 permutations"); }
        set_assignment(pm);
        PSet *Q = pass == 0 ? &P2 : &P; ps_init(Q); language(Q);
        for (int it = 0; ; it++) {                               /* the closure, as in closure.c */
            PSet fresh; ps_init(&fresh); long off; long cnt = sigma(Q, &fresh, &off, 0);
            if (off) die("not coarsening-closed: an offset pose is admissible");
            if (fresh.n == 0) { if (cnt != (long)Q->n) die("Sigma(P) is smaller than 2 P"); ps_free(&fresh); break; }
            for (size_t i = 0; i < fresh.n; i++) ps_add(Q, &fresh.a[i]);
            ps_free(&fresh); if (it > 20) die("the closure does not stop");
        }
        if (pass == 0) have2 = 1;
    }
    if (have2) for (size_t i = 0; i < P2.n; i++) ps_add(&P, &P2.a[i]);
    if (getenv("T17_C3_LOOSE")) {          /* a control: allow k per thousand of all touching poses besides the rule's own; the certificate must then fail */
        Pose r; int t[MAXN]; long extra = atol(getenv("T17_C3_LOOSE"));
        for (int g = 0; g < NG; g++) { for (int i = 0; i < N; i++) t[i] = -4;
            for (;;) { r.g = (short)g; memset(r.t, 0, sizeof(r.t)); memcpy(r.t, t, N * sizeof(int)); if (geometry(&r) == 1 && (rand() % 1000) < extra) ps_add(&P, &r);
                int i = 0; while (i < N && ++t[i] > 4) { t[i] = -4; i++; } if (i == N) break; } }
    }
    PS = &P; setup_panels();
    Pose T; T.g = IDG; memset(T.t, 0, sizeof(T.t));
    patch_reset(); EnclList E; enclosures(&T, 0, &E);
    if (hi > E.n) hi = E.n;
    { uint64_t hsum = 0, hxor = 0;      /* a fingerprint of the set of enclosures that does not depend on the order of the search */
      for (long n = 0; n < E.n; n++) { uint64_t ks[64]; int ne = E.start[n + 1] - E.start[n];
          for (int i = 0; i < ne; i++) ks[i] = pose_key(&E.t[E.start[n] + i]);
          for (int a = 1; a < ne; a++) { uint64_t v = ks[a]; int b = a - 1; while (b >= 0 && ks[b] > v) { ks[b + 1] = ks[b]; b--; } ks[b + 1] = v; }
          uint64_t h = 1469598103934665603ULL; for (int i = 0; i < ne; i++) h = (uint64_t)hmix(h ^ ks[i]) * 1099511628211ULL + 7;
          hsum += h; hxor ^= h; }
      printf("# enclosure search: %s, %lld nodes, %ld enclosures, set fingerprint %016llx %016llx\n", ORDER_FIRST ? "first uncovered panel (cert6.py's order)" : "fewest candidates",
             EBT_NODES, E.n, (unsigned long long)hsum, (unsigned long long)hxor); fflush(stdout); }
    long nF, ntouch, pf = tightness(&nF, &ntouch);
    printf("# C1 closed: |P*| = %zu.  C2: |F*| = %ld, touching poses %ld, |P_F*| %s%ld: %s\n", P.n, nF, ntouch, pf < 0 ? "> " : "= ", pf < 0 ? -pf - 1 : pf,
           pf == (long)P.n ? "tight" : "NOT TIGHT");
    printf("# P* %zu, enclosures of the origin tile %ld, range %ld %ld, node limit %ld\n", P.n, E.n, lo, hi, NODE_LIMIT); fflush(stdout);
    long st_dead = 0, st_A = 0, st_B = 0, st_U = 0, st_Pr = 0, st_jl = 0, st_jd = 0, st_lim = 0;
    for (long n = lo; n < hi; n++) {
        const Pose *et = E.t + E.start[n]; int ne = E.start[n + 1] - E.start[n];
        if (dump) { printf("E %ld:", n); for (int i = 0; i < ne; i++) { printf(" "); print_pose(&et[i]); } printf("\n"); continue; }
        patch_reset(); patch_add(&T); for (int i = 0; i < ne; i++) patch_add(&et[i]);
        int npatch = NT; long lim0 = LIMITS; Pose K[MAXC];
        /* Liveness is needed only to excuse a violation: an enclosure that satisfies (U) and (Pr) as it stands passes whether
         * it is live or dead.  So unless "strict" is given (cert6.py's order), (U) and the completeness of the joint patches
         * are tested first and a liveness search is run only where one of them fails. */
        int checked_live = 0;
        if (strict) { checked_live = 1; if (!live()) { st_dead++; printf("%ld dead%s\n", n, LIMITS > lim0 ? " limit" : ""); fflush(stdout); continue; } }
        int nc = compat(&T, npatch, K);
        if (nc != 1) {
            if (!checked_live && !live()) { st_dead++; printf("%ld dead\n", n); fflush(stdout); continue; }
            st_U++; printf("%ld U_fail %d%s\n", n, nc, LIMITS > lim0 ? " limit" : ""); fflush(stdout); continue; }
        int nmiss = 0; Pose miss[MAXC]; for (int k = 0; k < NC; k++) if (patch_find(&K[k]) < 0) miss[nmiss++] = K[k];
        if (!nmiss) { st_A++; printf("%ld typeA%s\n", n, LIMITS > lim0 ? " limit" : ""); fflush(stdout); continue; }
        if (patch_find(&K[0]) < 0) {
            if (!checked_live && !live()) { st_dead++; printf("%ld dead\n", n); fflush(stdout); continue; }
            st_Pr++; printf("%ld Pr_fail_noU%s\n", n, LIMITS > lim0 ? " limit" : ""); fflush(stdout); continue; }
        Pose U = K[0]; EnclList EU; enclosures(&U, npatch, &EU); long jl = 0, jd = 0; int fail = 0, dead = 0;
        for (long m = 0; m < EU.n && !fail && !dead; m++) {
            int nt0 = NT, nd0 = NDECLOG;
            for (int i = EU.start[m]; i < EU.start[m + 1]; i++) if (patch_find(&EU.t[i]) < 0) patch_add(&EU.t[i]);
            int all = 1; for (int k = 0; k < nmiss && all; k++) if (patch_find(&miss[k]) < 0) all = 0;
            if (all) { jl++; patch_undo(nt0, nd0); continue; }
            int lj = live();
            patch_undo(nt0, nd0);
            if (!lj) { jd++; continue; }
            if (!checked_live) { checked_live = 1; if (!live()) { dead = 1; break; } }      /* a live joint only counts against a live enclosure */
            fail = 1;
        }
        el_free(&EU);
        if (dead) { st_dead++; printf("%ld dead\n", n); }
        else if (fail) { st_Pr++; printf("%ld Pr_fail%s\n", n, LIMITS > lim0 ? " limit" : ""); }
        else { st_B++; st_jl += jl; st_jd += jd; printf("%ld typeB %ld %ld%s\n", n, jl, jd, LIMITS > lim0 ? " limit" : ""); }
        fflush(stdout);
    }
    st_lim = LIMITS;
    if (!dump) printf("# summary C2 %s enclosures %ld dead %ld typeA %ld typeB %ld U_fail %ld Pr_fail %ld joint_live %ld joint_dead %ld limit %ld\n",
                      pf == (long)P.n ? "tight" : "not_tight", hi - lo, st_dead, st_A, st_B, st_U, st_Pr, st_jl, st_jd, st_lim);
    return 0;
}
