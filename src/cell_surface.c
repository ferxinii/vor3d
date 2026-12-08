/* Cell surfaces of the non-convex route, from the facet fans every piece of a
 * cell emits (surf_vkey.h). Vertices are welded by key and the faces two pieces
 * share cancel. The rest is cut into facets: connected sets of triangles on one
 * plane with one neighbour (a bisector {s, t}, or one region of the domain
 * boundary). Each facet is rebuilt from the corners on its boundary loops and
 * triangulated exactly without new vertices (facet_tri.c). A vertex is a corner
 * unless its key and the domain show it inside a straight edge or inside a facet
 * (vertex_is_corner). Every key has one double in the whole diagram
 * (surf_acc_unify_coords) and vertices are numbered in key order, so the two
 * cells of a bisector facet triangulate the same input and get the same
 * triangles. No coordinate is compared anywhere. */
#include "clip.h"
#include "facet_tri.h"
#include "trimesh.h"
#include "hlibs/UF.h"

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>


/* ---- one double per key ------------------------------------------------- */

typedef struct { int set; s_point p; } s_kcoord;

/* a before b in the order (x, y, z), -0 before +0. */
static bool point_lex_less(s_point a, s_point b)
{
    for (int k = 0; k < 3; k++) {
        double x = a.coords[k], y = b.coords[k];
        if (x != y) return x < y;
        if (signbit(x) != signbit(y)) return signbit(x) != 0;
    }
    return false;
}

int surf_acc_unify_coords(s_surf_acc *acc, int N)
{
    size_t n = 0;
    for (int i = 0; i < N; i++) n += acc[i].vtx.N;
    if (n == 0) return 1;
    s_hash_table h;
    if (!hash_init(&h, sizeof(s_vkey), sizeof(s_kcoord), 2 * n + 1, n,
                   vkey_hash, vkey_equals, NULL)) return 0;
    for (int pass = 0; pass < 2; pass++)          /* 0: smallest copy per key, 1: write it */
        for (int i = 0; i < N; i++) {
            s_surf_vtx *sv = (s_surf_vtx *)acc[i].vtx.items;
            for (size_t v = 0; v < acc[i].vtx.N; v++) {
                s_kcoord *c = (s_kcoord *)hash_get_or_create(&h, &sv[v].key);
                if (!c) { hash_free(&h); return 0; }
                if (pass == 1) sv[v].p = c->p;
                else if (!c->set || point_lex_less(sv[v].p, c->p)) { c->set = 1; c->p = sv[v].p; }
            }
        }
    hash_free(&h);
    return 1;
}


/* ---- corners ------------------------------------------------------------ */

/* False iff the vertex provably lies inside a straight edge of the cell surface
 * or inside a facet: on an interior CDT face or edge only the bisectors through
 * it bound the cell (a Voronoi edge: a line; one bisector: a plane); a boundary
 * edge inside a region adds that region's plane to one bisector (a line); a CDT
 * vertex inside a region (or a Steiner point on a crease) is a corner only on
 * >= 2 bisectors (or >= 1). */
static bool vertex_is_corner(const s_domain_regions *R, const s_surf_vtx *sv)
{
    const s_vkey *k = &sv->key;
    switch (k->tag) {
    case VK_EF: return domain_face_region(R, k->d, k->e, k->f) >= 0;
    case VK_EE: return domain_edge_kind(R, k->d, k->e) >= 0;
    case VK_VB: return domain_edge_kind(R, k->a, k->b) == 1;
    case VK_TV: return domain_vertex_is_corner(R, k->a) || sv->nbis >= 2 ||
                       (sv->nbis == 1 && domain_vertex_on_crease(R, k->a));
    default:    return true;
    }
}


/* ---- assembly ----------------------------------------------------------- */

typedef struct {
    int         Nv;
    s_point    *coords;     /* [Nv] welded vertices, in key order */
    bool       *corner;     /* [Nv] */
    int         Nt;
    s_surf_tri *t;          /* [Nt] triangles left after cancellation (welded ids) */
    s_dynarray  faces;      /* int[3]: output triangles */
    s_dynarray  fnbr;       /* int: their neighbours */
} s_cell_surf;

static void cell_surf_free(s_cell_surf *S)
{
    free(S->coords); free(S->corner); free(S->t);
    dynarray_free(&S->faces); dynarray_free(&S->fnbr);
}

typedef struct { s_vkey key; int first; } s_wvtx;

static int wvtx_cmp(const void *A, const void *B)
{
    return sv_vkey_cmp(((const s_wvtx *)A)->key, ((const s_wvtx *)B)->key);
}

/* Welded ids in key order: wid[v] for every stored vertex v. 1 OK, 0 no memory. */
static int weld_vertices(const s_surf_acc *acc, const s_domain_regions *R, s_cell_surf *S, int *wid)
{
    size_t Nsv = acc->vtx.N;
    const s_surf_vtx *sv = (const s_surf_vtx *)acc->vtx.items;
    s_wvtx *w = malloc(sizeof(s_wvtx) * (Nsv ? Nsv : 1));
    int *rank = malloc(sizeof(int) * (Nsv ? Nsv : 1));
    s_hash_table vh;                                  /* key -> 1 + first-use id */
    int ok = w && rank && hash_init(&vh, sizeof(s_vkey), sizeof(int), 2 * Nsv + 1, Nsv,
                                    vkey_hash, vkey_equals, NULL);
    if (!ok) { free(w); free(rank); return 0; }
    int Nv = 0;
    for (size_t v = 0; v < Nsv && ok; v++) {
        int *slot = (int *)hash_get_or_create(&vh, &sv[v].key);
        if (!slot) { ok = 0; break; }
        if (*slot == 0) { w[Nv] = (s_wvtx){ sv[v].key, (int)v }; *slot = ++Nv; }
        wid[v] = *slot - 1;
    }
    hash_free(&vh);
    S->coords = malloc(sizeof(s_point) * (Nv ? Nv : 1));
    S->corner = calloc(Nv ? Nv : 1, sizeof(bool));
    if (!ok || !S->coords || !S->corner) { free(w); free(rank); return 0; }
    for (int i = 0; i < Nv; i++) rank[i] = i;
    qsort(w, (size_t)Nv, sizeof(s_wvtx), wvtx_cmp);
    for (int i = 0; i < Nv; i++) {
        int old = wid[w[i].first];
        rank[old] = i;
        S->coords[i] = sv[w[i].first].p;
    }
    for (size_t v = 0; v < Nsv; v++) wid[v] = rank[wid[v]];
    /* vertex_is_corner reads the key (one per welded vertex) and grows with nbis:
     * the copy with the most bisectors decides for all copies */
    int *most = rank;                                 /* rank is done */
    for (int i = 0; i < Nv; i++) most[i] = -1;
    for (size_t v = 0; v < Nsv; v++)
        if (most[wid[v]] < 0 || sv[v].nbis > sv[most[wid[v]]].nbis) most[wid[v]] = (int)v;
    for (int i = 0; i < Nv; i++) S->corner[i] = vertex_is_corner(R, &sv[most[i]]);
    S->Nv = Nv;
    free(w); free(rank);
    return 1;
}

/* Triangle cancellation bucket: (plane, sorted vertex ids) -> net orientation
 * (+1 for an even permutation of the sorted ids, -1 odd) and one representative. */
typedef struct tkey { s_pkey plane; int32_t v[3]; } s_tkey;         /* 28B, no pad */
typedef struct tval { s_tkey k; int32_t net; int32_t tri[3]; int32_t nbr; } s_tval;

static size_t tkey_hash(const void *k)
{
    const unsigned char *p = (const unsigned char *)k;
    size_t h = 1469598103934665603ULL;
    for (size_t i = 0; i < sizeof(s_tkey); i++) { h ^= p[i]; h *= 1099511628211ULL; }
    return h;
}
static bool tkey_equals(const void *a, const void *b)
{
    return memcmp(a, b, sizeof(s_tkey)) == 0;
}

/* Cancel opposite copies of the same triangle on the same plane: the faces two
 * pieces of the cell share. 1 OK, 0 no memory. */
static int cancel_shared_faces(const s_surf_acc *acc, const int *wid, s_cell_surf *S)
{
    size_t Ntri = acc->tri.N;
    const s_surf_tri *tris = (const s_surf_tri *)acc->tri.items;
    s_hash_table th;
    if (!hash_init(&th, sizeof(s_tkey), sizeof(s_tval), 2 * Ntri + 1, Ntri,
                   tkey_hash, tkey_equals, NULL)) return 0;
    for (size_t t = 0; t < Ntri; t++) {
        const s_surf_tri *tr = &tris[t];
        int32_t a = wid[tr->v[0]], b = wid[tr->v[1]], c = wid[tr->v[2]];
        if (a == b || b == c || a == c) continue;     /* cannot happen: distinct piece vertices */
        int32_t s0 = a, s1 = b, s2 = c, par = 1;
        if (s0 > s1) { int32_t x = s0; s0 = s1; s1 = x; par = -par; }
        if (s1 > s2) { int32_t x = s1; s1 = s2; s2 = x; par = -par; }
        if (s0 > s1) { int32_t x = s0; s0 = s1; s1 = x; par = -par; }
        s_tkey key; memset(&key, 0, sizeof key);
        key.plane = tr->plane; key.v[0] = s0; key.v[1] = s1; key.v[2] = s2;
        s_tval *r = (s_tval *)hash_get_or_create(&th, &key);
        if (!r) { hash_free(&th); return 0; }
        r->net += par;
        if (r->net != 0 && (r->net > 0) == (par > 0)) {  /* a representative of the net sign */
            r->k = key; r->tri[0] = a; r->tri[1] = b; r->tri[2] = c; r->nbr = tr->nbr;
        }
    }
    size_t nk = th.size;
    s_tval *tv = malloc(sizeof(s_tval) * (nk ? nk : 1));
    if (!tv) { hash_free(&th); return 0; }
    hash_to_array(&th, tv);
    hash_free(&th);
    int n = 0;
    for (size_t i = 0; i < nk; i++) n += abs(tv[i].net);
    S->t = malloc(sizeof(s_surf_tri) * (n ? n : 1));
    if (!S->t) { free(tv); return 0; }
    for (size_t i = 0; i < nk; i++)
        for (int q = 0; q < abs(tv[i].net); q++)
            S->t[S->Nt++] = (s_surf_tri){ tv[i].k.plane, { tv[i].tri[0], tv[i].tri[1], tv[i].tri[2] },
                                          tv[i].nbr };
    free(tv);
    return 1;
}

/* Directed sides a -> b of triangles in facet group g: open addressing, a slot
 * holds 3 t + k (side k of t, read back through the triangle) or -1. */
typedef struct { const s_surf_tri *t; const int *gid; int *slot; size_t mask; } s_sides;

static size_t side_hash(int g, int a, int b)
{
    uint64_t h = (uint64_t)(uint32_t)g * 0x9E3779B97F4A7C15ULL ^ (uint64_t)(uint32_t)a * 0xC2B2AE3D27D4EB4FULL ^
                 (uint64_t)(uint32_t)b * 0x165667B19E3779F9ULL;
    return (size_t)(h >> 17);
}

/* The slot of side (g, a, b): its entry, or the empty slot where it goes. */
static int *side_find(const s_sides *D, int g, int a, int b)
{
    size_t s = side_hash(g, a, b) & D->mask;
    for (; D->slot[s] >= 0; s = (s + 1) & D->mask) {
        int o = D->slot[s], t = o / 3, k = o % 3;
        if (D->gid[t] == g && D->t[t].v[k] == a && D->t[t].v[(k + 1) % 3] == b) break;
    }
    return &D->slot[s];
}

/* Facet group of a triangle: {kind, plane ids or region, nbr}. */
typedef struct { int idx, key[4]; } s_gtri;

static int gtri_cmp(const void *A, const void *B)
{
    const s_gtri *x = A, *y = B;
    for (int k = 0; k < 4; k++) if (x->key[k] != y->key[k]) return x->key[k] < y->key[k] ? -1 : 1;
    return (x->idx > y->idx) - (x->idx < y->idx);
}

/* Scratch of triangulate_facets, freed in one place. */
typedef struct {
    s_gtri *gt; int *gid, *twin; uint8_t *seen;
    int *parent, *urank, *fac, *foff, *ftri;
    int *lv, *loff, *cnt, *tri;
} s_facet_scratch;

static void facet_scratch_free(s_facet_scratch *X)
{
    free(X->gt); free(X->gid); free(X->twin); free(X->seen);
    free(X->parent); free(X->urank); free(X->fac); free(X->foff); free(X->ftri);
    free(X->lv); free(X->loff); free(X->cnt); free(X->tri);
}

/* Next boundary side after side k of triangle t: turn around its end vertex v
 * through the facet's triangles (so a vertex the boundary passes twice is left
 * on the region side each time). -1 if the facet is not a surface there. */
static int next_boundary_side(const s_cell_surf *S, const s_facet_scratch *X, int t, int k, int *out_k)
{
    for (int guard = 0; guard <= S->Nt; guard++) {
        int kk = (k + 1) % 3;                         /* side of t leaving v */
        int o = X->twin[3 * t + kk];                  /* its twin enters v */
        if (o < 0) { *out_k = kk; return t; }
        t = o / 3; k = o % 3;
    }
    return -1;
}

/* Rebuild every facet from its corners and triangulate it into S->faces / S->fnbr.
 * 1 OK, 0 failure (printed unless out of memory). */
static int triangulate_facets(s_cell_surf *S, const s_domain_regions *R, int cell_seed)
{
    const int Nt = S->Nt;
    s_facet_scratch X = {0};
    int ok = 0;
    const char *why = NULL;
    int bad_f = -1;
    X.gt = malloc(sizeof(s_gtri) * Nt);    X.gid = malloc(sizeof(int) * Nt);
    X.twin = malloc(sizeof(int) * 3 * Nt);  X.seen = calloc(3 * Nt, 1);
    X.parent = malloc(sizeof(int) * Nt);   X.urank = malloc(sizeof(int) * Nt);
    X.fac = malloc(sizeof(int) * Nt);      X.ftri = malloc(sizeof(int) * Nt);
    X.lv = malloc(sizeof(int) * 3 * Nt);   X.loff = malloc(sizeof(int) * (3 * Nt + 1));
    X.cnt = calloc(S->Nv ? S->Nv : 1, sizeof(int));
    X.tri = malloc(sizeof(int) * 3 * (5 * Nt + 2));   /* m + 2 nloop - 4 <= 5/3 m, m <= 3 Nt */
    if (!X.gt || !X.gid || !X.twin || !X.seen || !X.parent || !X.urank || !X.fac ||
        !X.ftri || !X.lv || !X.loff || !X.cnt || !X.tri) goto done;

    /* 1. Groups: plane + neighbour; a boundary face plane becomes its region. */
    for (int t = 0; t < Nt; t++) {
        const s_surf_tri *tr = &S->t[t];
        X.gt[t].idx = t;
        if (tr->plane.tag == PK_BIS) {
            X.gt[t].key[0] = PK_BIS; X.gt[t].key[1] = tr->plane.a; X.gt[t].key[2] = tr->plane.b;
        } else {
            int r = domain_face_region(R, tr->plane.a, tr->plane.b, tr->plane.c);
            if (r < 0) { why = "a kept triangle lies on an interior CDT face"; goto done; }
            X.gt[t].key[0] = PK_FACE; X.gt[t].key[1] = r; X.gt[t].key[2] = -1;
        }
        X.gt[t].key[3] = tr->nbr;
    }
    qsort(X.gt, (size_t)Nt, sizeof(s_gtri), gtri_cmp);
    int ng = 0;
    for (int i = 0; i < Nt; i++) {
        if (i > 0 && memcmp(X.gt[i].key, X.gt[i-1].key, sizeof X.gt[i].key)) ng++;
        X.gid[X.gt[i].idx] = ng;
    }

    /* 2. Facets: triangles of a group joined across their twin sides (the reverse
     *    side in the same group; a boundary side has none). */
    size_t cap = 1;                                   /* 3 Nt sides, load <= 1/2 */
    while (cap < 6 * (size_t)Nt) cap <<= 1;
    s_sides D = { S->t, X.gid, malloc(sizeof(int) * cap), cap - 1 };
    if (!D.slot) goto done;
    for (size_t s = 0; s < cap; s++) D.slot[s] = -1;
    for (int t = 0; t < Nt && !why; t++)
        for (int k = 0; k < 3; k++) {
            int *slot = side_find(&D, X.gid[t], S->t[t].v[k], S->t[t].v[(k + 1) % 3]);
            if (*slot >= 0) { why = "two triangles of a facet overlap"; break; }
            *slot = 3 * t + k;
        }
    UF_initialize(Nt, X.parent, X.urank);
    for (int t = 0; t < Nt && !why; t++)
        for (int k = 0; k < 3; k++) {
            int o = *side_find(&D, X.gid[t], S->t[t].v[(k + 1) % 3], S->t[t].v[k]);
            X.twin[3 * t + k] = o;
            if (o >= 0) UF_union(t, o / 3, X.parent, X.urank);
        }
    free(D.slot);
    if (why) goto done;
    int nfac = UF_count_sets_and_label(Nt, X.parent, X.fac);
    X.foff = calloc((size_t)nfac + 1, sizeof(int));
    if (!X.foff) goto done;
    for (int t = 0; t < Nt; t++) X.foff[X.fac[t] + 1]++;
    for (int f = 0; f < nfac; f++) X.foff[f + 1] += X.foff[f];
    {
        int *pos = X.loff;                            /* scratch here, refilled per facet */
        memcpy(pos, X.foff, sizeof(int) * (size_t)nfac);
        for (int t = 0; t < Nt; t++) X.ftri[pos[X.fac[t]]++] = t;
    }

    /* 3. Per facet: boundary loops, corners only, exact triangulation. */
    for (int f = 0; f < nfac; f++) {
        int m = 0, nloop = 0;
        bad_f = f;
        for (int q = X.foff[f]; q < X.foff[f + 1]; q++)
            for (int k0 = 0; k0 < 3; k0++) {
                int t = X.ftri[q], k = k0;
                if (X.twin[3*t + k] >= 0 || X.seen[3*t + k]) continue;
                X.loff[nloop++] = m;
                do {
                    X.seen[3*t + k] = 1;
                    X.lv[m++] = S->t[t].v[k];
                    t = next_boundary_side(S, &X, t, k, &k);
                    if (t < 0 || m > 3 * Nt) { why = "its boundary is not a set of loops"; goto done; }
                } while (!X.seen[3*t + k]);
                if (t != X.ftri[q] || k != k0) { why = "its boundary is not a set of loops"; goto done; }
            }
        X.loff[nloop] = m;
        for (int i = 0; i < m; i++) X.cnt[X.lv[i]]++;
        for (int i = 0; i < m; i++)
            if (!S->corner[X.lv[i]] && X.cnt[X.lv[i]] > 1)
                why = "the boundary passes twice through a vertex that is not a corner";
        for (int i = 0; i < m; i++) X.cnt[X.lv[i]] = 0;
        if (why) goto done;
        int mm = 0;                                   /* drop the non-corners in place */
        for (int l = 0; l < nloop; l++) {
            int start = mm;
            for (int i = X.loff[l]; i < X.loff[l + 1]; i++)
                if (S->corner[X.lv[i]]) X.lv[mm++] = X.lv[i];
            if (mm - start < 3) { why = "a loop with fewer than 3 corners"; goto done; }
            X.loff[l] = start;
        }
        X.loff[nloop] = mm;
        int st = facet_triangulate(S->coords, S->Nv, nloop, X.loff, X.lv, X.tri, NULL);
        if (st == FT_NOMEM) goto done;
        if (st != FT_OK) { why = facet_tri_status_name(st); goto done; }
        int nbr = S->t[X.ftri[X.foff[f]]].nbr;
        for (int i = 0; i < FACET_TRI_NTRI(mm, nloop); i++)
            if (!dynarray_push(&S->faces, &X.tri[3*i]) || !dynarray_push(&S->fnbr, &nbr)) goto done;
    }
    ok = 1;

done:
    if (why) {
        const s_surf_tri *tr = bad_f >= 0 ? &S->t[X.ftri[X.foff[bad_f]]] : NULL;
        if (tr && tr->plane.tag == PK_BIS)
            fprintf(stderr, "vdiagram_from_seeds: surface of cell %d: facet on bisector %d %d: %s; "
                            "no diagram returned\n", cell_seed, tr->plane.a, tr->plane.b, why);
        else if (tr)
            fprintf(stderr, "vdiagram_from_seeds: surface of cell %d: facet on boundary face %d %d %d: %s; "
                            "no diagram returned\n", cell_seed, tr->plane.a, tr->plane.b, tr->plane.c, why);
        else
            fprintf(stderr, "vdiagram_from_seeds: surface of cell %d: %s; no diagram returned\n",
                    cell_seed, why);
    }
    facet_scratch_free(&X);
    return ok;
}

/* Undirected edge -> incident-triangle bucket, for splitting the assembled
 * surface into connected components at non-manifold (pinch) edges. */
typedef struct e2tkey { int32_t lo, hi; } s_e2tkey;
#define SV_EMAXT 12
typedef struct e2tval { int32_t lo, hi, cnt; int32_t t[SV_EMAXT]; } s_e2tval;

static size_t e2t_hash(const void *k)
{
    const unsigned char *p = (const unsigned char *)k;
    size_t h = 1469598103934665603ULL;
    for (size_t i = 0; i < sizeof(s_e2tkey); i++) { h ^= p[i]; h *= 1099511628211ULL; }
    return h;
}
static bool e2t_equals(const void *a, const void *b)
{
    return memcmp(a, b, sizeof(s_e2tkey)) == 0;
}

/* Split S->faces into connected components and build one closed trimesh each.
 * Union triangles across every edge shared by EXACTLY two triangles (a manifold
 * edge); pinch edges (3+ triangles) are left un-unioned, so the lobes fall into
 * separate components, each a closed manifold. 1 OK, 0 failure (printed unless
 * out of memory). */
static int split_components(const s_cell_surf *S, int cell_seed,
                            s_vcell_surface **out_meshes, int *out_n)
{
    int Nf = (int)S->faces.N, Nv = S->Nv;
    const int *F = (const int *)S->faces.items;
    const int *FN = (const int *)S->fnbr.items;
    int *parent = malloc(sizeof(int) * Nf);
    int *rank   = malloc(sizeof(int) * Nf);
    int *labels = malloc(sizeof(int) * Nf);
    s_hash_table e2h;
    if (!parent || !rank || !labels ||
        !hash_init(&e2h, sizeof(s_e2tkey), sizeof(s_e2tval), 2 * 3 * Nf + 1, 3 * Nf,
                   e2t_hash, e2t_equals, NULL)) {
        free(parent); free(rank); free(labels); return 0;
    }
    UF_initialize(Nf, parent, rank);
    int herr = 0;
    for (int t = 0; t < Nf && !herr; t++) for (int k = 0; k < 3; k++) {
        int a = F[3*t+k], b = F[3*t+(k+1)%3];
        s_e2tkey key = { a < b ? a : b, a < b ? b : a };
        s_e2tval *v = (s_e2tval *)hash_get_or_create(&e2h, &key);
        if (!v) { herr = 1; break; }
        if (v->cnt == 0) { v->lo = key.lo; v->hi = key.hi; }
        if (v->cnt < SV_EMAXT) v->t[v->cnt] = t;
        v->cnt++;
    }
    if (!herr) {
        size_t ne = e2h.size;
        s_e2tval *ev = malloc(sizeof(s_e2tval) * (ne ? ne : 1));
        if (!ev) herr = 1;
        else {
            hash_to_array(&e2h, ev);
            for (size_t i = 0; i < ne; i++)
                if (ev[i].cnt == 2) UF_union(ev[i].t[0], ev[i].t[1], parent, rank);
            free(ev);
        }
    }
    hash_free(&e2h);
    if (herr) { free(parent); free(rank); free(labels); return 0; }
    int ncomp = UF_count_sets_and_label(Nf, parent, labels);
    free(parent); free(rank);

    s_vcell_surface *meshes = malloc(sizeof(s_vcell_surface) * ncomp);
    s_point *cc = malloc(sizeof(s_point) * (Nv ? Nv : 1));
    int     *cf = malloc(sizeof(int) * 3 * Nf);
    int     *cn = malloc(sizeof(int) * Nf);
    int     *l2 = malloc(sizeof(int) * (Nv ? Nv : 1));
    int nmesh = 0, ok = meshes && cc && cf && cn && l2;
    for (int i = 0; ok && i < Nv; i++) l2[i] = -1;
    for (int c = 0; ok && c < ncomp; c++) {
        int nv = 0, nf = 0;
        for (int t = 0; t < Nf; t++) {
            if (labels[t] != c) continue;
            for (int k = 0; k < 3; k++) {
                int g = F[3*t+k];
                if (l2[g] < 0) { l2[g] = nv; cc[nv] = S->coords[g]; nv++; }
                cf[3*nf+k] = l2[g];
            }
            cn[nf++] = FN[t];
        }
        s_trimesh m = trimesh_from_arrays(cc, nv, cf, nf);   /* keeps face order */
        int *mn = malloc(sizeof(int) * nf);
        if (mn) memcpy(mn, cn, sizeof(int) * nf);
        if (!trimesh_is_valid(&m) || !mn) {     /* never return output known to be wrong */
            fprintf(stderr, "vdiagram_from_seeds: surface of cell %d: component %d (%d triangles) "
                            "is not closed (or out of memory); no diagram returned\n",
                    cell_seed, c, nf);
            free_trimesh(&m); free(mn);
            ok = 0;
            break;
        }
        meshes[nmesh].mesh = m;
        meshes[nmesh].nbr  = mn;
        nmesh++;
        for (int t = 0; t < Nf; t++) if (labels[t] == c)   /* reset only touched l2 entries */
            for (int k = 0; k < 3; k++) l2[F[3*t+k]] = -1;
    }
    free(cc); free(cf); free(cn); free(l2); free(labels);
    if (!ok) {
        for (int q = 0; q < nmesh; q++) { free_trimesh(&meshes[q].mesh); free(meshes[q].nbr); }
        free(meshes);
        return 0;
    }
    *out_meshes = meshes;
    *out_n = nmesh;
    return 1;
}

int build_cell_surface(const s_surf_acc *acc, const s_domain_regions *R, int cell_seed,
                       s_vcell_surface **out_meshes, int *out_n)
{
    *out_meshes = NULL; *out_n = 0;
    if (acc->tri.N == 0) return 0;
    s_cell_surf S = { 0 };
    S.faces = dynarray_initialize(sizeof(int) * 3, 64);
    S.fnbr  = dynarray_initialize(sizeof(int), 64);
    int *wid = malloc(sizeof(int) * (acc->vtx.N ? acc->vtx.N : 1));
    int r = -1;
    if (wid && S.faces.items && S.fnbr.items && weld_vertices(acc, R, &S, wid) &&
        cancel_shared_faces(acc, wid, &S)) {
        if (S.Nt == 0) r = 0;
        else if (triangulate_facets(&S, R, cell_seed) &&
                 split_components(&S, cell_seed, out_meshes, out_n)) r = 1;
    }
    free(wid);
    cell_surf_free(&S);
    return r;
}
