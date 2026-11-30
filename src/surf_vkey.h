/*
 * Combinatorial vertex keys + per-cell surface assembly for non-convex
 * Voronoi-cell boundary extraction.
 *
 * A surface vertex is identified by the exact combination of constraint planes
 * that meet there, using GLOBAL ids (CDT vertex ids, real-seed ids) that are
 * identical no matter which tet or which cell computes the point.  Two floats
 * for the "same" seam vertex, computed independently in two adjacent pieces,
 * therefore carry the same key and stitch exactly -- no coordinate tolerance.
 *
 * Header-only (static inline), same style as ./hlibs/dynarray.h / ./hlibs/hash.h.
 */
#ifndef VOR3D_SURF_VKEY_H
#define VOR3D_SURF_VKEY_H

#include <stdint.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>
#include <stdbool.h>
#include <math.h>

#include "points.h"
#include "trimesh.h"
#include "vor3d.h"     /* s_vcell_surface */
#include "hlibs/dynarray.h"
#include "hlibs/hash.h"
#include "hlibs/UF.h"
#include "gtests.h"     /* test_insphere, test_orthosphere (seed_dt.c, clip_cdt.c key clusters) */

/* ---- key type ---------------------------------------------------------- */

typedef enum { VK_TV = 0, VK_VB, VK_VV, VK_EF, VK_EE,
               VK_DV, VK_DE, VK_DF } e_vkind;   /* D*: convex route, domain plane classes */

/* Fixed-size POD, no padding (7 x int32 = 28 bytes): safe to memcmp / hash by
 * bytes.  Unused fields are -1.  Fields are canonicalised (sorted) so equal
 * points always produce byte-identical keys. */
typedef struct vkey {
    int32_t tag;
    int32_t a, b, c, d, e, f;
} s_vkey;

/* Per-candidate label: identity key + exact plane incidence (piece_comb.h).
 * fmask bit i set => vertex lies on local tet face i (0..3).
 * bis[k] = partner seed id of a bisector {s, bis[k]} the vertex lies on (-1 unused). */
#define SV_NBIS 12
typedef struct vlabel {
    s_vkey  key;                 /* canonical identity (inc_key in clip_cdt.c) */
    uint8_t fmask;
    uint8_t ovf;                 /* partners dropped because bis[] was full (saturating);
                                    > 0 => incidence incomplete, key may not weld */
    int32_t bis[SV_NBIS];
    int32_t cdt[3];              /* minimal CDT simplex holding the vertex: sorted global
                                    vertex ids (1 vertex, 2 edge, 3 face), -1 unused */
} s_vlabel;

/* One vertex of a piece. */
typedef struct surf_vtx {
    s_vkey  key;
    s_point p;
} s_surf_vtx;

/* Canonical id of the supporting plane of a piece face, using GLOBAL ids so the
 * two tets sharing an interior face (and the several tet-pieces spanning one
 * bisector facet) land on the SAME plane. tag: PK_BIS -> a,b = sorted seed pair;
 * PK_FACE -> a,b,c = sorted CDT face-triangle vertex ids (d unused). */
typedef enum { PK_BIS = 0, PK_FACE } e_pkind;
typedef struct pkey { int32_t tag, a, b, c; } s_pkey;   /* 16 bytes, no padding */

/* One facet-fan triangle: supporting plane, 3 corners (indices into s_surf_acc.vtx)
 * and the cell across it (bisector partner, -1 = domain boundary). */
typedef struct surf_tri {
    s_pkey  plane;
    int32_t v[3];
    int32_t nbr;
} s_surf_tri;

/* Surface accumulator of one cell. */
typedef struct surf_acc {
    s_dynarray vtx;              /* s_surf_vtx, each vertex of a piece once */
    s_dynarray tri;              /* s_surf_tri */
} s_surf_acc;

static inline void surf_acc_free(s_surf_acc *acc)
{
    dynarray_free(&acc->vtx); dynarray_free(&acc->tri);
}

/* Returns 0 on allocation error (*acc zeroed). */
static inline int surf_acc_init(s_surf_acc *acc)
{
    acc->vtx = dynarray_initialize(sizeof(s_surf_vtx), 8);
    acc->tri = dynarray_initialize(sizeof(s_surf_tri), 8);
    if (acc->vtx.items && acc->tri.items) return 1;
    surf_acc_free(acc);
    return 0;
}


/* ---- small canonicalisation helpers ------------------------------------ */

static inline void vk_sort2(int32_t *x, int32_t *y)
{
    if (*x > *y) { int32_t t = *x; *x = *y; *y = t; }
}
static inline void vk_sort3(int32_t *x, int32_t *y, int32_t *z)
{
    vk_sort2(x, y); vk_sort2(y, z); vk_sort2(x, y);
}
static inline void vk_sort4(int32_t *w, int32_t *x, int32_t *y, int32_t *z)
{
    vk_sort2(w, x); vk_sort2(y, z); vk_sort2(w, y); vk_sort2(x, z); vk_sort2(x, y);
}

static inline s_pkey pkey_bis(int s, int t)
{
    int32_t a = s, b = t; vk_sort2(&a, &b);
    return (s_pkey){ PK_BIS, a, b, -1 };
}
static inline s_pkey pkey_face(int v0, int v1, int v2)
{
    int32_t a = v0, b = v1, c = v2; vk_sort3(&a, &b, &c);
    return (s_pkey){ PK_FACE, a, b, c };
}


/* ---- key constructors -------------------------------------------------- */

/* (b) tet vertex: a single global CDT vertex id. */
static inline s_vkey vkey_TV(int v)
{
    return (s_vkey){ VK_TV, v, -1, -1, -1, -1, -1 };
}

/* (d) tet-edge ^ bisector: CDT edge {e0,e1} (global) x seed pair {s,t}. */
static inline s_vkey vkey_VB(int e0, int e1, int s, int t)
{
    int32_t a = e0, b = e1, c = s, d = t;
    vk_sort2(&a, &b); vk_sort2(&c, &d);
    return (s_vkey){ VK_VB, a, b, c, d, -1, -1 };
}

/* (a) Voronoi vertex: circumcentre of DT tet {s,j1,j2,j3} (global seed ids). */
static inline s_vkey vkey_VV(int s, int j1, int j2, int j3)
{
    int32_t a = s, b = j1, c = j2, d = j3;
    vk_sort4(&a, &b, &c, &d);
    return (s_vkey){ VK_VV, a, b, c, d, -1, -1 };
}

/* (c) Voronoi-edge {s,j1,j2} ^ tet-face triangle {t0,t1,t2} (all global). */
static inline s_vkey vkey_EF(int s, int j1, int j2, int t0, int t1, int t2)
{
    int32_t a = s, b = j1, c = j2, d = t0, e = t1, f = t2;
    vk_sort3(&a, &b, &c); vk_sort3(&d, &e, &f);
    return (s_vkey){ VK_EF, a, b, c, d, e, f };
}

/* (c') Voronoi-edge {s,j1,j2} ^ tet-EDGE {e0,e1} (all global): the crossing
 * lies exactly ON a CDT edge (a face-feasibility test returned 0), so the
 * face-based EF key would differ between the two faces sharing the edge.  A
 * line ^ line crossing is unique, so this form is identical in every tet and
 * face around that CDT edge. */
static inline s_vkey vkey_EE(int s, int j1, int j2, int e0, int e1)
{
    int32_t a = s, b = j1, c = j2, d = e0, e = e1;
    vk_sort3(&a, &b, &c); vk_sort2(&d, &e);
    return (s_vkey){ VK_EE, a, b, c, d, e, -1 };
}


/* ---- ./hlibs/hash.h callbacks -------------------------------------------------- */

static inline size_t vkey_hash(const void *k)
{
    const unsigned char *p = (const unsigned char *)k;
    size_t h = 1469598103934665603ULL;              /* FNV-1a 64 */
    for (size_t i = 0; i < sizeof(s_vkey); i++) { h ^= p[i]; h *= 1099511628211ULL; }
    return h;
}
static inline bool vkey_equals(const void *a, const void *b)
{
    return memcmp(a, b, sizeof(s_vkey)) == 0;
}


/* Total order on vkeys (lexicographic on the canonical index fields). */
static inline int sv_vkey_cmp(s_vkey A, s_vkey B)
{
    if (A.tag != B.tag) return A.tag < B.tag ? -1 : 1;
    if (A.a != B.a) return A.a < B.a ? -1 : 1;
    if (A.b != B.b) return A.b < B.b ? -1 : 1;
    if (A.c != B.c) return A.c < B.c ? -1 : 1;
    if (A.d != B.d) return A.d < B.d ? -1 : 1;
    if (A.e != B.e) return A.e < B.e ? -1 : 1;
    if (A.f != B.f) return A.f < B.f ? -1 : 1;
    return 0;
}

/* Label for a fresh candidate: canonical key `k`, tet-face mask, and up to
 * three bisector partners (-1 = unused). Remaining slots are cleared. */
static inline s_vlabel vlabel_make3(s_vkey k, uint8_t fmask, int t1, int t2, int t3)
{
    s_vlabel L;
    L.key = k; L.fmask = fmask; L.ovf = 0;
    L.bis[0] = t1; L.bis[1] = t2; L.bis[2] = t3;
    for (int i = 3; i < SV_NBIS; i++) L.bis[i] = -1;
    L.cdt[0] = L.cdt[1] = L.cdt[2] = -1;
    return L;
}

static inline void vlabel_add_ovf(s_vlabel *dst, int n)
{
    int v = dst->ovf + n;
    dst->ovf = (uint8_t)(v > 255 ? 255 : v);
}

/* Full list: the partner is dropped and counted in ovf (the caller reports it,
 * with context -- clip_cdt.c inc_finish). */
static inline void vlabel_add_bis(s_vlabel *dst, int t)
{
    if (t < 0) return;
    for (int k = 0; k < SV_NBIS; k++) if (dst->bis[k] == t) return;   /* already present */
    for (int k = 0; k < SV_NBIS; k++) if (dst->bis[k] < 0) { dst->bis[k] = t; return; }
    vlabel_add_ovf(dst, 1);
}

static inline int vlabel_has_bis(const s_vlabel *L, int t)
{
    for (int k = 0; k < SV_NBIS; k++) if (L->bis[k] == t) return 1;
    return 0;
}




/* ---- per-cell assembly ----------------------------------------------------
 *
 * Every piece emits the outward fans of its exact facets (piece_comb.h), each
 * triangle tagged with its supporting plane (s_pkey), each vertex with its key. Piece
 * facets are conforming (exact incidence: no T-junctions) and a fan starts at
 * the facet's min-key vertex, so the polygon cell ^ F of an interior CDT face F
 * is emitted twice with the SAME triangles, opposite orientation. The surface
 * is therefore: weld vertices by key, cancel opposite (plane, vertex set)
 * triangle pairs, keep the rest. No coordinate is compared anywhere. */

/* Undirected edge -> incident-triangle bucket, for splitting the assembled
 * surface into connected components at non-manifold (pinch) edges. */
typedef struct e2tkey { int32_t lo, hi; } s_e2tkey;
#define SV_EMAXT 12
typedef struct e2tval { int32_t lo, hi, cnt; int32_t t[SV_EMAXT]; } s_e2tval;

static inline size_t e2t_hash(const void *k)
{
    const unsigned char *p = (const unsigned char *)k;
    size_t h = 1469598103934665603ULL;
    for (size_t i = 0; i < sizeof(s_e2tkey); i++) { h ^= p[i]; h *= 1099511628211ULL; }
    return h;
}
static inline bool e2t_equals(const void *a, const void *b)
{
    return memcmp(a, b, sizeof(s_e2tkey)) == 0;
}

/* Triangle cancellation bucket: (plane, sorted vertex ids) -> net orientation
 * (+1 for an even permutation of the sorted ids, -1 odd) and one representative. */
typedef struct tkey { s_pkey plane; int32_t v[3]; } s_tkey;         /* 28B, no pad */
typedef struct tval { s_tkey k; int32_t net; int32_t tri[3]; int32_t nbr; } s_tval;

static inline size_t tkey_hash(const void *k)
{
    const unsigned char *p = (const unsigned char *)k;
    size_t h = 1469598103934665603ULL;
    for (size_t i = 0; i < sizeof(s_tkey); i++) { h ^= p[i]; h *= 1099511628211ULL; }
    return h;
}
static inline bool tkey_equals(const void *a, const void *b)
{
    return memcmp(a, b, sizeof(s_tkey)) == 0;
}

/* `acc` holds the vertices and facet-fan triangles of every piece of the cell. Assembles the
 * boundary surface and splits it into connected components (a pinched cell yields
 * >1). On success fills *out_meshes (malloc'd array, caller frees each + the
 * array) and *out_n (>= 1). Returns 1 (built), 0 (empty), -1 (alloc, or a component
 * that is not a closed manifold: printed, the caller fails the whole diagram). */
static inline int build_cell_surface(const s_surf_acc *acc, int cell_seed,
                                     s_vcell_surface **out_meshes, int *out_n)
{
    *out_meshes = NULL; *out_n = 0;
    size_t Ntri = acc->tri.N, Nsv = acc->vtx.N;
    const s_surf_tri *tris = (const s_surf_tri *)acc->tri.items;
    const s_surf_vtx *verts = (const s_surf_vtx *)acc->vtx.items;
    if (Ntri == 0) return 0;

    /* 1. Weld vertices by key (exact identity: equal keys <=> same point), numbered
     *    in the order the triangles first use them. */
    s_hash_table vh;                                  /* key -> 1-based vertex id */
    if (!hash_init(&vh, sizeof(s_vkey), sizeof(int), 2 * Nsv + 1, Nsv,
                   vkey_hash, vkey_equals, NULL)) return -1;
    s_point *coords = (s_point *)malloc(sizeof(s_point) * Nsv);
    int     *wid    = (int *)calloc(Nsv, sizeof(int));        /* stored vertex -> welded, 0 unset */
    if (!coords || !wid) { free(coords); free(wid); hash_free(&vh); return -1; }
    int Nv = 0, err = 0;
    for (size_t t = 0; t < Ntri && !err; t++) for (int k = 0; k < 3; k++) {
        int v = tris[t].v[k];
        if (wid[v]) continue;
        int *slot = (int *)hash_get_or_create(&vh, &verts[v].key);
        if (!slot) { err = 1; break; }
        if (*slot == 0) { *slot = ++Nv; coords[Nv - 1] = verts[v].p; }
        wid[v] = *slot;
    }
    hash_free(&vh);
    if (err) { free(coords); free(wid); return -1; }

    /* 2. Cancel opposite copies of the same triangle on the same plane. */
    s_hash_table th;
    if (!hash_init(&th, sizeof(s_tkey), sizeof(s_tval), 2 * Ntri + 1, Ntri,
                   tkey_hash, tkey_equals, NULL)) { free(coords); free(wid); return -1; }
    for (size_t t = 0; t < Ntri && !err; t++) {
        const s_surf_tri *tr = &tris[t];
        int32_t a = wid[tr->v[0]] - 1, b = wid[tr->v[1]] - 1, c = wid[tr->v[2]] - 1;
        if (a == b || b == c || a == c) continue;     /* cannot happen: distinct piece vertices */
        int32_t s0 = a, s1 = b, s2 = c, par = 1;
        if (s0 > s1) { int32_t x = s0; s0 = s1; s1 = x; par = -par; }
        if (s1 > s2) { int32_t x = s1; s1 = s2; s2 = x; par = -par; }
        if (s0 > s1) { int32_t x = s0; s0 = s1; s1 = x; par = -par; }
        s_tkey key; memset(&key, 0, sizeof key);
        key.plane = tr->plane; key.v[0] = s0; key.v[1] = s1; key.v[2] = s2;
        s_tval *r = (s_tval *)hash_get_or_create(&th, &key);
        if (!r) { err = 1; break; }
        if (r->net == 0) { r->k = key; r->tri[0] = a; r->tri[1] = b; r->tri[2] = c; r->nbr = tr->nbr; }
        r->net += par;
        if (r->net != 0 && (r->net > 0) != (par > 0)) {  /* keep a representative of the sign */
            r->tri[0] = a; r->tri[1] = b; r->tri[2] = c; r->nbr = tr->nbr;
        }
    }
    free(wid);
    if (err) { hash_free(&th); free(coords); return -1; }
    size_t nk = th.size;
    s_tval *tv = (s_tval *)malloc(sizeof(s_tval) * (nk ? nk : 1));
    if (!tv) { hash_free(&th); free(coords); return -1; }
    hash_to_array(&th, tv);
    hash_free(&th);
    s_dynarray faces = dynarray_initialize(sizeof(int) * 3, 64);
    s_dynarray fnbr  = dynarray_initialize(sizeof(int), 64);
    if (!faces.items || !fnbr.items) { dynarray_free(&faces); dynarray_free(&fnbr); free(tv); free(coords); return -1; }
    for (size_t i = 0; i < nk && !err; i++) {
        int n = tv[i].net < 0 ? -tv[i].net : tv[i].net;
        for (int q = 0; q < n && !err; q++)
            if (!dynarray_push(&faces, tv[i].tri) || !dynarray_push(&fnbr, &tv[i].nbr)) err = 1;
    }
    free(tv);
    if (err) { dynarray_free(&faces); dynarray_free(&fnbr); free(coords); return -1; }

    int Nf = (int)faces.N;
    if (Nf == 0) { dynarray_free(&faces); dynarray_free(&fnbr); free(coords); return 0; }
    const int *F = (const int *)faces.items;
    const int *FN = (const int *)fnbr.items;

    /* 3. Split into connected components. Union triangles across every edge
     *    shared by EXACTLY two triangles (a manifold edge); pinch edges (3+
     *    triangles) are left un-unioned, so the lobes fall into separate
     *    components -- each of which is a clean closed manifold. */
    int *parent = (int *)malloc(sizeof(int) * Nf);
    int *rank   = (int *)malloc(sizeof(int) * Nf);
    int *labels = (int *)malloc(sizeof(int) * Nf);
    if (!parent || !rank || !labels) {
        free(parent); free(rank); free(labels); dynarray_free(&faces); dynarray_free(&fnbr); free(coords); return -1;
    }
    UF_initialize(Nf, parent, rank);

    s_hash_table e2h;
    if (!hash_init(&e2h, sizeof(s_e2tkey), sizeof(s_e2tval), 2 * 3 * Nf + 1, 3 * Nf,
                   e2t_hash, e2t_equals, NULL)) {
        free(parent); free(rank); free(labels); dynarray_free(&faces); dynarray_free(&fnbr); free(coords); return -1;
    }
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
        s_e2tval *ev = (s_e2tval *)malloc(sizeof(s_e2tval) * (ne ? ne : 1));
        if (!ev) herr = 1;
        else {
            hash_to_array(&e2h, ev);
            for (size_t i = 0; i < ne; i++)
                if (ev[i].cnt == 2) UF_union(ev[i].t[0], ev[i].t[1], parent, rank);
            free(ev);
        }
    }
    hash_free(&e2h);
    if (herr) { free(parent); free(rank); free(labels); dynarray_free(&faces); dynarray_free(&fnbr); free(coords); return -1; }

    int ncomp = UF_count_sets_and_label(Nf, parent, labels);
    free(parent); free(rank);

    /* 4. Build one trimesh per component (compacting its vertices). */
    s_vcell_surface *meshes = (s_vcell_surface *)malloc(sizeof(s_vcell_surface) * ncomp);
    s_point   *cc     = (s_point *)malloc(sizeof(s_point) * Nv);
    int       *cf     = (int *)malloc(sizeof(int) * 3 * Nf);
    int       *cn     = (int *)malloc(sizeof(int) * Nf);
    int       *l2     = (int *)malloc(sizeof(int) * (Nv ? Nv : 1));
    if (!meshes || !cc || !cf || !cn || !l2) {
        free(meshes); free(cc); free(cf); free(cn); free(l2); free(labels);
        dynarray_free(&faces); dynarray_free(&fnbr); free(coords); return -1;
    }
    for (int i = 0; i < Nv; i++) l2[i] = -1;
    int nmesh = 0;
    for (int c = 0; c < ncomp; c++) {
        int nv = 0, nf = 0;
        for (int t = 0; t < Nf; t++) {
            if (labels[t] != c) continue;
            for (int k = 0; k < 3; k++) {
                int g = F[3*t+k];
                if (l2[g] < 0) { l2[g] = nv; cc[nv] = coords[g]; nv++; }
                cf[3*nf+k] = l2[g];
            }
            cn[nf] = FN[t];
            nf++;
        }
        s_trimesh m = trimesh_from_arrays(cc, nv, cf, nf);   /* keeps face order */
        int *mn = (int *)malloc(sizeof(int) * nf);
        if (mn) memcpy(mn, cn, sizeof(int) * nf);
        if (!trimesh_is_valid(&m) || !mn) {     /* never return output known to be wrong */
            fprintf(stderr, "vdiagram_from_seeds: surface of cell %d: component %d (%d triangles) "
                            "is not closed (or out of memory); no diagram returned\n",
                    cell_seed, c, nf);
            free_trimesh(&m); free(mn);
            for (int q = 0; q < nmesh; q++) { free_trimesh(&meshes[q].mesh); free(meshes[q].nbr); }
            free(meshes); free(cc); free(cf); free(cn); free(l2); free(labels);
            dynarray_free(&faces); dynarray_free(&fnbr); free(coords);
            return -1;
        }
        meshes[nmesh].mesh = m;
        meshes[nmesh].nbr  = mn;
        nmesh++;
        for (int t = 0; t < Nf; t++) if (labels[t] == c) /* reset only touched l2 entries */
            for (int k = 0; k < 3; k++) l2[F[3*t+k]] = -1;
    }
    free(cc); free(cf); free(cn); free(l2); free(labels);
    dynarray_free(&faces); dynarray_free(&fnbr); free(coords);

    *out_meshes = meshes;
    *out_n = nmesh;
    return 1;
}

#endif
