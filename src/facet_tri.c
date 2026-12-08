/* Exact triangulation of one facet without new vertices. The facet is given by
 * boundary loops of 3D vertices on a plane or, after rounding, close to one.
 * View: a point e and two more points q1, q2 such that the plane e q1 q2 leaves
 * every vertex strictly on one side (exact check). The central projection from e
 * maps the facet to a planar picture P_e, and the sign of orient3d(e, a, b, c) is
 * an exact orientation test in P_e. Every step runs in P_e with that test only:
 *   1. the loops must be simple and meet only at shared vertices (all edge pairs);
 *      one loop is first tried as a strictly convex polygon, a linear check (see
 *      convex_loop); then 3. and 4. skip the tests a convex polygon passes;
 *   2. bridges (vertex pairs that see each other) join the loops into one polygon
 *      whose region is a disk;
 *   3. ear clipping (an ear exists: the dual of a triangulation of a disk is a
 *      tree, a leaf is an ear);
 *   4. Lawson flips: the interior edge ab of (a,b,c), (b,a,d) becomes cd iff the
 *      quad is strictly convex in P_e and d is strictly inside the sphere through
 *      a, b, c, e. Inversion at e turns those spheres into planes and every flip
 *      moves the lifted surface strictly away from e, so an edge flipped out never
 *      returns: at most n(n-1)/2 flips. On an exactly planar facet the sphere test
 *      is the incircle test, so the result is the constrained Delaunay one.
 * e is proposed in floating point (centroid + facet size along the Newell normal,
 * then along the 6 axis directions) and accepted only by the exact checks. A far
 * e would amplify the rounding noise off the plane (by distance / facet size).
 * Determinism: vertices are ranked by coordinates (ties by id); loops are
 * oriented, rotated and sorted canonically before any step. */
#include "facet_tri.h"
#include "predicates_basic.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

typedef struct {
    const s_point *V;
    s_point e, q1, q2;
    int sig;               /* sig * orient3d(e, a, b, c) > 0: a, b, c turn towards the region */
    int convex;            /* one loop, strictly convex in P_e */
} s_view;

static int view_orient(const s_view *W, s_point a, s_point b, s_point c)
{
    s_point e = W->e;
    return orient3d(e.x,e.y,e.z, a.x,a.y,a.z, b.x,b.y,b.z, c.x,c.y,c.z);
}

/* > 0: a, b, c turn towards the region in P_e. */
static int P(const s_view *W, int a, int b, int c)
{
    return W->sig * view_orient(W, W->V[a], W->V[b], W->V[c]);
}

/* Linear order of P_e (pencil of planes through e q1, ties through e q2). */
static int view_cmp(const s_view *W, int p, int r)
{
    s_point e = W->e, q1 = W->q1, q2 = W->q2, a = W->V[p], b = W->V[r];
    int x = orient3d(e.x,e.y,e.z, q1.x,q1.y,q1.z, a.x,a.y,a.z, b.x,b.y,b.z);
    return x ? x : orient3d(e.x,e.y,e.z, q2.x,q2.y,q2.z, a.x,a.y,a.z, b.x,b.y,b.z);
}

/* p on the closed segment ab of P_e. */
static int on_seg(const s_view *W, int a, int b, int p)
{
    if (P(W, a, b, p) != 0) return 0;
    if (p == a || p == b) return 1;
    int x = view_cmp(W, a, p), y = view_cmp(W, p, b);
    return (x >= 0 && y >= 0) || (x <= 0 && y <= 0);
}

/* Closed segments ab and cd meet (no shared id). */
static int seg_meet(const s_view *W, int a, int b, int c, int d)
{
    int d1 = P(W, c, d, a), d2 = P(W, c, d, b), d3 = P(W, a, b, c), d4 = P(W, a, b, d);
    if (d1 * d2 < 0 && d3 * d4 < 0) return 1;
    return (!d1 && on_seg(W, c, d, a)) || (!d2 && on_seg(W, c, d, b)) ||
           (!d3 && on_seg(W, a, b, c)) || (!d4 && on_seg(W, a, b, d));
}

/* v strictly inside the region's wedge at h (h between p and nx on its loop). */
static int in_wedge(const s_view *W, int p, int h, int nx, int v)
{
    if (P(W, p, h, nx) >= 0) return P(W, p, h, v) > 0 && P(W, h, nx, v) > 0;
    return !(P(W, h, nx, v) <= 0 && P(W, p, h, v) <= 0);
}

/* ---------------------------------------------------------------- loops */
typedef struct {
    int *v;         /* entries */
    int *off;       /* nl + 1 offsets */
    int nl;
} s_loops;

static int lp_prev(const s_loops *L, int k, int i) { int o = L->off[k], n = L->off[k+1] - o; return L->v[o + (i + n - 1) % n]; }
static int lp_next(const s_loops *L, int k, int i) { int o = L->off[k], n = L->off[k+1] - o; return L->v[o + (i + 1) % n]; }

/* Loops simple in P_e: edges meet only at a shared id, never overlap, and at a
 * vertex used twice neither wedge holds an edge of the other. */
static int loops_simple(const s_view *W, const s_loops *L)
{
    for (int k = 0; k < L->nl; k++)
    for (int i = L->off[k]; i < L->off[k+1]; i++) {
        int a = L->v[i], b = lp_next(L, k, i - L->off[k]);
        for (int k2 = k; k2 < L->nl; k2++)
        for (int j = (k2 == k ? i + 1 : L->off[k2]); j < L->off[k2+1]; j++) {
            int c = L->v[j], d = lp_next(L, k2, j - L->off[k2]);
            int sh = (a == c) + (a == d) + (b == c) + (b == d);
            if (sh == 0 && seg_meet(W, a, b, c, d)) return 0;
            if (sh >= 2) return 0;
            if (sh == 1) {
                int x = (a == c || a == d) ? a : b, p = (x == a) ? b : a, r = (x == c) ? d : c;
                if (P(W, x, p, r) == 0 && (on_seg(W, x, p, r) || on_seg(W, x, r, p))) return 0;
            }
            if (c == a) {          /* second use of vertex a: wedges must not overlap */
                int pa = lp_prev(L, k, i - L->off[k]), pc = lp_prev(L, k2, j - L->off[k2]);
                if (in_wedge(W, pa, a, b, pc) || in_wedge(W, pa, a, b, d) ||
                    in_wedge(W, pc, c, d, pa) || in_wedge(W, pc, c, d, b)) return 0;
            }
        }
    }
    return 1;
}

/* One loop strictly convex in P_e: one local maximum of view_cmp along the loop
 * and every turn strictly towards the region (the side fixed at that maximum).
 * view_cmp compares two linear functionals of P_e lexicographically, so its local
 * maxima along a closed polygon count the turning number; a polygon with turning
 * number 1 and every turn strictly convex is simple and convex. The maximum is the
 * global one, so sig is the one of the general check, which accepts every convex
 * loop: the view and sig do not depend on this shortcut. Sets sig and convex. */
static int convex_loop(s_view *W, const s_loops *L)
{
    const int *v = L->v;
    int n = L->off[1], ext = -1, nmax = 0;
    int up_prev = view_cmp(W, v[0], v[n-1]) > 0;
    for (int i = 0; i < n; i++) {     /* a tie (coincident points in P_e) makes a zero turn below */
        int up = view_cmp(W, v[(i+1) % n], v[i]) > 0;
        if (up_prev && !up) { ext = i; nmax++; }
        up_prev = up;
    }
    if (nmax != 1) return 0;
    W->sig = 1;
    int sig = P(W, v[(ext + n - 1) % n], v[ext], v[(ext + 1) % n]);
    if (!sig) return 0;
    W->sig = sig;
    for (int i = 0; i < n; i++)
        if (i != ext && P(W, v[(i + n - 1) % n], v[i], v[(i + 1) % n]) <= 0) return 0;
    W->convex = 1;
    return 1;
}

/* Accepts the view: hemisphere condition, the extreme vertex fixes sig, loops simple. */
static int view_accept(s_view *W, const s_loops *L, const int *ord, int n)
{
    s_point e = W->e, q1 = W->q1, q2 = W->q2;
    int s0 = 0;
    for (int i = 0; i < n; i++) {
        s_point p = W->V[ord[i]];
        int s = orient3d(e.x,e.y,e.z, q1.x,q1.y,q1.z, q2.x,q2.y,q2.z, p.x,p.y,p.z);
        if (!s || (s0 && s != s0)) return 0;
        s0 = s;
    }
    if (L->nl == 1 && convex_loop(W, L)) return 1;
    W->sig = 1;
    int ext = ord[0];
    for (int i = 1; i < n; i++) if (view_cmp(W, ord[i], ext) > 0) ext = ord[i];
    int sig = 0;
    for (int k = 0; k < L->nl; k++)
    for (int i = L->off[k]; i < L->off[k+1]; i++) {
        if (L->v[i] != ext) continue;
        int s = P(W, lp_prev(L, k, i - L->off[k]), ext, lp_next(L, k, i - L->off[k]));
        if (!s || (sig && s != sig)) return 0;
        sig = s;
    }
    W->sig = sig;
    return loops_simple(W, L);
}

/* Open segment hv of P_e meets no loop edge and no vertex. */
static int bridge_clear(const s_view *W, const s_loops *L, int h, int v)
{
    for (int k = 0; k < L->nl; k++)
    for (int i = L->off[k]; i < L->off[k+1]; i++) {
        int x = L->v[i], y = lp_next(L, k, i - L->off[k]);
        if (x != h && x != v && on_seg(W, h, v, x)) return 0;
        if (y != h && y != v && on_seg(W, h, v, y)) return 0;
        if (x != h && x != v && y != h && y != v) {
            int d1 = P(W, x, y, h), d2 = P(W, x, y, v), d3 = P(W, h, v, x), d4 = P(W, h, v, y);
            if (d1 * d2 < 0 && d3 * d4 < 0) return 0;
        }
    }
    return 1;
}

/* Joins the loops into one by bridges; tmp has the capacity of L->v. 0: none found. */
static int join_loops(const s_view *W, s_loops *L, int *tmp)
{
    while (L->nl > 1) {
        int la = -1, ia = 0, lb = 0, ib = 0;
        for (int ka = 0; ka < L->nl && la < 0; ka++)
        for (int i = 0; i < L->off[ka+1] - L->off[ka] && la < 0; i++) {
            int h = L->v[L->off[ka] + i];
            for (int kb = 0; kb < L->nl && la < 0; kb++) {
                if (kb == ka) continue;
                for (int j = 0; j < L->off[kb+1] - L->off[kb]; j++) {
                    int v = L->v[L->off[kb] + j];
                    if (v == h) continue;
                    if (in_wedge(W, lp_prev(L, ka, i), h, lp_next(L, ka, i), v) &&
                        in_wedge(W, lp_prev(L, kb, j), v, lp_next(L, kb, j), h) &&
                        bridge_clear(W, L, h, v)) { la = ka; ia = i; lb = kb; ib = j; break; }
                }
            }
        }
        if (la < 0) return 0;
        /* other loops in order, then A[0..ia] B[ib..] B[..ib] A[ia..] */
        const int *A = L->v + L->off[la], *B = L->v + L->off[lb];
        int na = L->off[la+1] - L->off[la], nb = L->off[lb+1] - L->off[lb], m = 0, nl = 0;
        for (int k = 0; k < L->nl; k++) {
            if (k == la || k == lb) continue;
            int o = L->off[k], n = L->off[k+1] - o;
            memcpy(tmp + m, L->v + o, sizeof(int) * (size_t)n);
            L->off[nl++] = m;          /* safe: nl <= k, offsets read before */
            m += n;
        }
        int o = m;
        for (int i = 0; i <= ia; i++) tmp[m++] = A[i];
        for (int j = ib; j < nb; j++) tmp[m++] = B[j];
        for (int j = 0; j <= ib; j++) tmp[m++] = B[j];
        for (int i = ia; i < na; i++) tmp[m++] = A[i];
        L->off[nl++] = o;
        L->off[nl] = m;
        L->nl = nl;
        memcpy(L->v, tmp, sizeof(int) * (size_t)m);
    }
    return 1;
}

/* poly[j] is an ear of poly[0..n): a strictly convex turn whose triangle holds no
 * other vertex, and no edge at another use of its corners (rep) points into it. */
static int is_ear(const s_view *W, const int *poly, int n, int j, int rep)
{
    int jp = (j + n - 1) % n, jn = (j + 1) % n;
    int a = poly[jp], b = poly[j], c = poly[jn];
    if (P(W, a, b, c) <= 0) return 0;
    for (int m = 0; m < n; m++) {
        int p = poly[m];
        if (p == a || p == b || p == c) continue;
        if (P(W, a, b, p) >= 0 && P(W, b, c, p) >= 0 && P(W, c, a, p) >= 0) return 0;
    }
    for (int m = 0; m < n && rep; m++) {
        int x = poly[m];
        if (m == jp || m == j || m == jn || (x != a && x != b && x != c)) continue;
        int w[2] = { poly[(m + n - 1) % n], poly[(m + 1) % n] };
        for (int q = 0; q < 2; q++) {
            if (x == a && P(W, a, b, w[q]) > 0 && P(W, c, a, w[q]) > 0) return 0;
            if (x == b && P(W, b, c, w[q]) > 0 && P(W, a, b, w[q]) > 0) return 0;
            if (x == c && P(W, c, a, w[q]) > 0 && P(W, b, c, w[q]) > 0) return 0;
        }
    }
    return 1;
}

/* Ear clipping of the polygon poly[0..n) (region on the left). cnt: uses of each
 * vertex in poly (several after bridges or at touching loops). 0: no ear. On a
 * strictly convex polygon every vertex is an ear, so the first one is taken
 * untested (the same triangles). */
static int clip_ears(const s_view *W, int *poly, int n, int *cnt, int *tri)
{
    int rep = 0, nt = 0, i0 = 0;
    for (int i = 0; i < n; i++) if (cnt[poly[i]] > 1) rep = 1;
    while (n > 3) {
        int j = -1;
        for (int k = 0; k < n && j < 0; k++)
            if (W->convex || is_ear(W, poly, n, (i0 + k) % n, rep)) j = (i0 + k) % n;
        if (j < 0) return 0;
        int a = poly[(j + n - 1) % n], b = poly[j], c = poly[(j + 1) % n];
        tri[3*nt] = a; tri[3*nt+1] = b; tri[3*nt+2] = c; nt++;
        cnt[b]--;
        memmove(poly + j, poly + j + 1, sizeof(int) * (size_t)(n - j - 1));
        i0 = (j + n - 2) % (n - 1);
        n--;
    }
    if (P(W, poly[0], poly[1], poly[2]) <= 0) return 0;
    tri[3*nt] = poly[0]; tri[3*nt+1] = poly[1]; tri[3*nt+2] = poly[2];
    return 1;
}

/* ---------------------------------------------------------------- flips */
/* Directed edge (a, b) -> triangle: open addressing, backward-shift deletion.
 * The number of directed edges never changes, so the table never grows. */
typedef struct { uint64_t *key; int *val; size_t mask; } s_edges;
#define EDGE_EMPTY UINT64_MAX

static uint64_t edge_key(int a, int b) { return ((uint64_t)(uint32_t)a << 32) | (uint32_t)b; }
static size_t edge_slot(const s_edges *H, uint64_t k)
{
    k ^= k >> 33; k *= 0xff51afd7ed558ccdULL; k ^= k >> 33;
    return (size_t)k & H->mask;
}
static int *edge_get(const s_edges *H, int a, int b)
{
    uint64_t k = edge_key(a, b);
    for (size_t s = edge_slot(H, k); H->key[s] != EDGE_EMPTY; s = (s + 1) & H->mask)
        if (H->key[s] == k) return &H->val[s];
    return NULL;
}
static void edge_put(s_edges *H, int a, int b, int t)
{
    uint64_t k = edge_key(a, b);
    size_t s = edge_slot(H, k);
    while (H->key[s] != EDGE_EMPTY && H->key[s] != k) s = (s + 1) & H->mask;
    H->key[s] = k; H->val[s] = t;
}
static void edge_del(s_edges *H, int a, int b)
{
    uint64_t k = edge_key(a, b);
    size_t s = edge_slot(H, k);
    while (H->key[s] != k) s = (s + 1) & H->mask;
    for (size_t j = (s + 1) & H->mask; H->key[j] != EDGE_EMPTY; j = (j + 1) & H->mask) {
        size_t home = edge_slot(H, H->key[j]);
        /* move j into the hole s unless its home lies cyclically in (s, j] */
        if ((j > s && (home <= s || home > j)) || (j < s && home <= s && home > j)) {
            H->key[s] = H->key[j]; H->val[s] = H->val[j]; s = j;
        }
    }
    H->key[s] = EDGE_EMPTY;
}

/* d strictly inside the sphere through a, b, c, e. The triangle a, b, c turns
 * strictly in P_e (ears are strict, flips keep strictly convex quads), so a, b, c,
 * e are never coplanar. */
static int in_sphere(const s_view *W, int a, int b, int c, int d)
{
    s_point A = W->V[a], B = W->V[b], C = W->V[c], D = W->V[d], e = W->e;
    return powertest_n3_k4_unweighted(A.x,A.y,A.z, B.x,B.y,B.z, C.x,C.y,C.z, e.x,e.y,e.z,
                                      D.x,D.y,D.z) < 0;
}

/* Edge queue: starts in the caller's scratch, moves to the heap when full. */
typedef struct { int *ab; size_t n, cap, head; int heap; } s_queue;

static int queue_push(s_queue *Q, int a, int b)
{
    if (Q->n == Q->cap) {
        size_t cap = 2 * Q->cap;
        int *ab = (int *)(Q->heap ? realloc(Q->ab, sizeof(int) * 2 * cap) : malloc(sizeof(int) * 2 * cap));
        if (!ab) return 0;
        if (!Q->heap) memcpy(ab, Q->ab, sizeof(int) * 2 * Q->n);
        Q->ab = ab; Q->cap = cap; Q->heap = 1;
    }
    Q->ab[2*Q->n] = a; Q->ab[2*Q->n+1] = b; Q->n++;
    return 1;
}

static int cmp_u64(const void *x, const void *y)
{
    uint64_t a = *(const uint64_t *)x, b = *(const uint64_t *)y;
    return (a > b) - (a < b);
}

/* Scratch of lawson for nt triangles: edge table keys, first-pass edges (8-byte
 * entries), then table values and the initial queue (ints). */
static size_t lawson_table_cap(int nt)
{
    size_t cap = 1;
    while (cap < 6 * (size_t)nt) cap <<= 1;
    return cap;
}
static size_t lawson_queue_cap(int nt) { return 4 * (size_t)nt + 16; }
static size_t lawson_scratch_bytes(int nt)
{
    size_t cap = lawson_table_cap(nt);
    return sizeof(uint64_t) * (cap + 3 * (size_t)nt) + sizeof(int) * (cap + 2 * lawson_queue_cap(nt));
}

/* Lawson flips of the nt triangles in tri; first pass over the interior edges in
 * rank order. ws: lawson_scratch_bytes(nt), 8-byte aligned. Returns the number of
 * flips, -1 no memory, -2 bound exceeded. On a strictly convex loop any four
 * vertices are in strictly convex position, so the quad test is skipped. */
static long lawson(const s_view *W, int *tri, int nt, const int *rank, const int *ord, long bound, void *ws)
{
    size_t cap = lawson_table_cap(nt);
    uint64_t *first = (uint64_t *)ws + cap;
    s_edges H = { (uint64_t *)ws, (int *)(first + 3 * (size_t)nt), cap - 1 };
    s_queue Q = { H.val + cap, 0, lawson_queue_cap(nt), 0, 0 };
    long flips = 0;
    for (size_t s = 0; s < cap; s++) H.key[s] = EDGE_EMPTY;
    for (int t = 0; t < nt; t++)
        for (int q = 0; q < 3; q++) edge_put(&H, tri[3*t+q], tri[3*t+(q+1)%3], t);
    int ne = 0;
    for (int t = 0; t < nt; t++)
        for (int q = 0; q < 3; q++) {
            int a = tri[3*t+q], b = tri[3*t+(q+1)%3];
            if (rank[a] < rank[b] && edge_get(&H, b, a))
                first[ne++] = ((uint64_t)rank[a] << 32) | (uint64_t)rank[b];
        }
    qsort(first, (size_t)ne, sizeof(uint64_t), cmp_u64);
    for (int i = 0; i < ne; i++)
        if (!queue_push(&Q, ord[first[i] >> 32], ord[first[i] & 0xffffffffu])) { flips = -1; goto out; }

    while (Q.head < Q.n) {
        int a = Q.ab[2*Q.head], b = Q.ab[2*Q.head+1];
        Q.head++;
        int *pt1 = edge_get(&H, a, b), *pt2 = edge_get(&H, b, a);
        if (!pt1 || !pt2) continue;                  /* gone, or a boundary edge */
        int t1 = *pt1, t2 = *pt2, c = -1, d = -1;
        for (int q = 0; q < 3; q++) {
            if (tri[3*t1+q] != a && tri[3*t1+q] != b) c = tri[3*t1+q];
            if (tri[3*t2+q] != a && tri[3*t2+q] != b) d = tri[3*t2+q];
        }
        if (c == d) continue;
        if (!W->convex) {
            int oa = P(W, c, d, a), ob = P(W, c, d, b);
            if (!oa || !ob || oa == ob) continue;    /* quad not strictly convex */
        }
        if (!in_sphere(W, a, b, c, d)) continue;
        if (++flips > bound) { flips = -2; goto out; }
        /* (a,b,c), (b,a,d) -> (c,a,d), (c,d,b) */
        edge_del(&H, a, b); edge_del(&H, b, a);
        tri[3*t1] = c; tri[3*t1+1] = a; tri[3*t1+2] = d;
        tri[3*t2] = c; tri[3*t2+1] = d; tri[3*t2+2] = b;
        edge_put(&H, c, a, t1); edge_put(&H, a, d, t1); edge_put(&H, d, c, t1);
        edge_put(&H, c, d, t2); edge_put(&H, d, b, t2); edge_put(&H, b, c, t2);
        if (!queue_push(&Q, c, a) || !queue_push(&Q, a, d) ||
            !queue_push(&Q, d, b) || !queue_push(&Q, b, c)) { flips = -1; goto out; }
    }
out:
    if (Q.heap) free(Q.ab);
    return flips;
}

/* ---------------------------------------------------------------- driver */
typedef struct { double x, y, z; int id; } s_rkey;

static int cmp_rkey(const void *p, const void *q)
{
    const s_rkey *a = p, *b = q;
    if (a->x != b->x) return a->x < b->x ? -1 : 1;
    if (a->y != b->y) return a->y < b->y ? -1 : 1;
    if (a->z != b->z) return a->z < b->z ? -1 : 1;
    return (a->id > b->id) - (a->id < b->id);
}

static int unit(double v[3])
{
    double l = sqrt(v[0]*v[0] + v[1]*v[1] + v[2]*v[2]);
    if (!(l > 0) || !isfinite(l)) return 0;
    for (int k = 0; k < 3; k++) v[k] /= l;
    return 1;
}

static s_point along(const double p[3], double s, const double d[3])
{
    return (s_point){ .x = p[0] + s * d[0], .y = p[1] + s * d[1], .z = p[2] + s * d[2] };
}

/* Candidate views, best first: e at the facet's size along the unit Newell
 * normal, then along the axes (decreasing |normal component|), both sides. */
static int view_candidates(const s_point *V, const s_loops *L, const int *ord, int n, s_view out[7])
{
    double c[3] = { 0, 0, 0 }, nr[3] = { 0, 0, 0 }, lo[3], hi[3], h = 0;
    for (int k = 0; k < 3; k++) {
        double s = 0;
        lo[k] = hi[k] = V[ord[0]].coords[k];
        for (int i = 0; i < n; i++) {
            double v = V[ord[i]].coords[k];
            s += v;
            if (v < lo[k]) lo[k] = v;
            if (v > hi[k]) hi[k] = v;
        }
        c[k] = s / n;
        h += (hi[k] - lo[k]) * (hi[k] - lo[k]);
    }
    h = sqrt(h);
    for (int k = 0; k < L->nl; k++)
        for (int i = 0; i < L->off[k+1] - L->off[k]; i++) {
            const double *p = V[L->v[L->off[k] + i]].coords, *q = V[lp_next(L, k, i)].coords;
            nr[0] += (p[1] - q[1]) * (p[2] + q[2]);
            nr[1] += (p[2] - q[2]) * (p[0] + q[0]);
            nr[2] += (p[0] - q[0]) * (p[1] + q[1]);
        }
    double nu[3] = { nr[0], nr[1], nr[2] };
    int nc = 0, has_n = unit(nu), axes[3] = { 0, 1, 2 };
    if (has_n) {
        int km = 0;
        for (int k = 1; k < 3; k++) if (fabs(nu[k]) < fabs(nu[km])) km = k;
        double u[3] = { 0, 0, 0 }, w[3];
        u[(km + 2) % 3] = nu[(km + 1) % 3];          /* u = n x axis km */
        u[(km + 1) % 3] = -nu[(km + 2) % 3];
        if (unit(u)) {
            w[0] = nu[1]*u[2] - nu[2]*u[1]; w[1] = nu[2]*u[0] - nu[0]*u[2]; w[2] = nu[0]*u[1] - nu[1]*u[0];
            s_point e = along(c, h, nu);
            out[nc++] = (s_view){ .e = e, .q1 = along(e.coords, h, u), .q2 = along(e.coords, h, w) };
        }
        for (int i = 1; i < 3; i++)                  /* stable sort by decreasing |n_k| */
            for (int j = i; j > 0 && fabs(nr[axes[j]]) > fabs(nr[axes[j-1]]); j--) {
                int t = axes[j]; axes[j] = axes[j-1]; axes[j-1] = t;
            }
    }
    for (int i = 0; i < 3; i++)
        for (int s = 1; s >= -1; s -= 2) {
            int k = axes[i];
            double ax[3] = { 0, 0, 0 }, a1[3] = { 0, 0, 0 }, a2[3] = { 0, 0, 0 };
            ax[k] = 1; a1[k == 0 ? 1 : 0] = 1; a2[k == 2 ? 1 : 2] = 1;
            s_point e = along(c, s * h, ax);
            out[nc++] = (s_view){ .e = e, .q1 = along(e.coords, h, a1), .q2 = along(e.coords, h, a2) };
        }
    return nc;
}

static void reverse(int *v, int n)
{
    for (int i = 0, j = n - 1; i < j; i++, j--) { int t = v[i]; v[i] = v[j]; v[j] = t; }
}

/* Canonical loops: orientation fixed at the first vertex (its smallest-ranked
 * next neighbour beats its smallest-ranked previous one), each loop starts at its
 * first vertex (ties: smaller next), loops sorted by first then second vertex.
 * Returns 1 if the orientation was reversed. */
static int canonical_loops(s_loops *L, const int *rank, int v0, int *tmp, int *tmpoff)
{
    int mn = INT32_MAX, mp = INT32_MAX, rev = 0;
    for (int k = 0; k < L->nl; k++)
        for (int i = 0; i < L->off[k+1] - L->off[k]; i++) {
            if (L->v[L->off[k] + i] != v0) continue;
            int rn = rank[lp_next(L, k, i)], rp = rank[lp_prev(L, k, i)];
            if (rn < mn) mn = rn;
            if (rp < mp) mp = rp;
        }
    if (mp < mn) {
        rev = 1;
        for (int k = 0; k < L->nl; k++) reverse(L->v + L->off[k], L->off[k+1] - L->off[k]);
    }
    for (int k = 0; k < L->nl; k++) {
        int o = L->off[k], n = L->off[k+1] - o, b = 0;
        for (int i = 1; i < n; i++) {
            int ri = rank[L->v[o+i]], rb = rank[L->v[o+b]];
            if (ri < rb || (ri == rb && rank[lp_next(L, k, i)] < rank[lp_next(L, k, b)])) b = i;
        }
        for (int i = 0; i < n; i++) tmp[o + i] = L->v[o + (b + i) % n];
    }
    int *idx = tmpoff;                               /* loop order */
    for (int k = 0; k < L->nl; k++) {
        int j = k;
        for (; j > 0; j--) {
            const int *x = tmp + L->off[k], *y = tmp + L->off[idx[j-1]];
            if (rank[x[0]] > rank[y[0]] || (rank[x[0]] == rank[y[0]] && rank[x[1]] >= rank[y[1]])) break;
            idx[j] = idx[j-1];
        }
        idx[j] = k;
    }
    int m = 0, *off = tmpoff + L->nl;
    for (int k = 0; k < L->nl; k++) {
        int o = L->off[idx[k]], n = L->off[idx[k]+1] - o;
        off[k] = m;
        memcpy(L->v + m, tmp + o, sizeof(int) * (size_t)n);
        m += n;
    }
    off[L->nl] = m;
    memcpy(L->off, off, sizeof(int) * (size_t)(L->nl + 1));
    return rev;
}

int facet_triangulate(const s_point *V, int nv, int nloop, const int *loff, const int *lv,
                      int *tri, int *nflip)
{
    if (nflip) *nflip = 0;
    if (nloop < 1 || loff[0] != 0) return FT_BADINPUT;
    for (int k = 0; k < nloop; k++) if (loff[k+1] - loff[k] < 3) return FT_BADINPUT;
    int m = loff[nloop];
    for (int i = 0; i < m; i++) if (lv[i] < 0 || lv[i] >= nv) return FT_BADINPUT;
    if (nloop == 1 && m == 3) { memcpy(tri, lv, sizeof(int) * 3); return FT_OK; }

    /* One scratch block, on the stack when small: the int arrays, then the rank
     * keys, whose place the flips reuse (the keys are dead by then). */
    int cap = m + 2 * nloop;                         /* loop entries after all bridges */
    size_t ibytes = sizeof(int) * (size_t)(2 * cap + 3 * (nloop + 1) + 3 * nv);
    ibytes = (ibytes + 7) & ~(size_t)7;
    size_t rbytes = sizeof(s_rkey) * (size_t)m, fbytes = lawson_scratch_bytes(FACET_TRI_NTRI(m, nloop));
    size_t bytes = ibytes + (rbytes > fbytes ? rbytes : fbytes);
    uint64_t stk[1024];
    char *blk = bytes <= sizeof stk ? (char *)stk : malloc(bytes);
    if (!blk) return FT_NOMEM;
    int *buf = (int *)blk;
    s_rkey *rk = (s_rkey *)(blk + ibytes);
    void *flip_ws = blk + ibytes;
    int *wv = buf, *tmp = wv + cap, *off = tmp + cap, *tmpoff = off + nloop + 1;
    int *rank = tmpoff + 2 * (nloop + 1), *ord = rank + nv, *cnt = ord + nv;

    /* rank of the vertices used: by coordinates, ties by id */
    for (int v = 0; v < nv; v++) rank[v] = -1;
    int n = 0;
    for (int i = 0; i < m; i++) {
        int v = lv[i];
        if (rank[v] < 0) { rank[v] = 0; rk[n++] = (s_rkey){ V[v].x, V[v].y, V[v].z, v }; }
    }
    qsort(rk, (size_t)n, sizeof(s_rkey), cmp_rkey);
    for (int i = 0; i < n; i++) { ord[i] = rk[i].id; rank[rk[i].id] = i; }

    memcpy(wv, lv, sizeof(int) * (size_t)m);
    memcpy(off, loff, sizeof(int) * (size_t)(nloop + 1));
    s_loops L = { wv, off, nloop };
    int rev = canonical_loops(&L, rank, ord[0], tmp, tmpoff);

    s_view cand[7], W = { 0 };
    int nc = view_candidates(V, &L, ord, n, cand), ok = 0;
    for (int i = 0; i < nc && !ok; i++) {
        W = cand[i]; W.V = V;
        ok = view_accept(&W, &L, ord, n);
    }
    int status = FT_OK;
    if (!ok) { status = FT_NOVIEW; goto out; }
    if (!join_loops(&W, &L, tmp)) { status = FT_BUG; goto out; }

    int np = L.off[1], nt = FACET_TRI_NTRI(m, nloop);
    for (int i = 0; i < np; i++) cnt[L.v[i]] = 0;
    for (int i = 0; i < np; i++) cnt[L.v[i]]++;
    if (!clip_ears(&W, L.v, np, cnt, tri)) { status = FT_BUG; goto out; }

    long flips = lawson(&W, tri, nt, rank, ord, (long)n * (n - 1) / 2, flip_ws);
    if (flips == -1) { status = FT_NOMEM; goto out; }
    if (flips == -2) { status = FT_BUG; goto out; }
    if (nflip) *nflip = (int)flips;
    if (rev)
        for (int t = 0; t < nt; t++) { int x = tri[3*t+1]; tri[3*t+1] = tri[3*t+2]; tri[3*t+2] = x; }
out:
    if (blk != (char *)stk) free(blk);
    return status;
}

const char *facet_tri_status_name(int st)
{
    switch (st) {
    case FT_OK:       return "ok";
    case FT_BADINPUT: return "bad loops";
    case FT_NOVIEW:   return "its rounded boundary crosses itself in every view (a facet thinner than double precision)";
    case FT_NOMEM:    return "out of memory";
    default:          return "internal error of the facet triangulation";
    }
}
