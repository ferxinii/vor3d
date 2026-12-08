/*
 * Combinatorial vertex keys + the per-cell surface accumulator for non-convex
 * Voronoi-cell boundary extraction (assembly: cell_surface.c).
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
#include "hlibs/dynarray.h"
#include "hlibs/hash.h"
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
    uint8_t nbis;                /* bisector partners in its cell (saturating) */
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

#endif
