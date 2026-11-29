/* Exact face lattice of one clip piece from the exact incidence of its candidate
 * vertices (theory in piece_comb.c). Private to the diagram code (needs s_vlabel
 * from surf_vkey.h). */
#ifndef VOR3D_PIECE_COMB_H
#define VOR3D_PIECE_COMB_H

#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "points.h"
#include "convh.h"
#include "surf_vkey.h"

typedef enum {
    PC_OK = 0,
    PC_FLAT,         /* all vertices share one plane class (zero volume) */
    PC_INCOMPLETE,   /* a label overflowed SV_NBIS: incidence not trustworthy */
    PC_KEYMISMATCH,  /* key equality disagrees with incidence equality */
    PC_BAD,          /* lattice inconsistent with the theory (bug) */
    PC_NOMEM
} e_pc_status;

/* Convex route: the domain's plane classes (maximal coplanar sets of hull triangles).
 * A label's domain incidence is s_vlabel.cdt: up to 2 sorted class ids, or
 * cdt[0] = -2-v for hull vertex v (its classes are vc[vc_off[v]..vc_off[v+1])). */
typedef struct pc_dom {
    const s_point *P;              /* hull points */
    const int *tri;                /* 3 hull point ids per class (one of its triangles) */
    const int8_t *tsgn;            /* per class: orient3d_dd(Q,A, R,A, W,A) of tri, != 0 */
    s_point W;                     /* a point strictly inside the domain */
    const int *vc_off, *vc;        /* per hull vertex: its sorted classes */
    const int *pair; int npair;    /* adjacent classes: {c1 < c2, A, B, C1, C2} per entry,
                                      sorted; AB a hull edge between them, C1 / C2 the third
                                      vertices of its triangles in c1 / c2 */
} s_pc_dom;

/* Geometry the normal-determinant sign needs. */
typedef struct {
    const s_point *tet;            /* 4 tet vertices */
    s_point s;                     /* cell seed */
    const s_points *seeds;
    int coinc[4];                  /* bisector partner containing tet face f, -1 none */
    const s_pc_dom *dom;           /* convex route (classes from s_vlabel.cdt); NULL: tet faces */
    const int *dco; int ndco;      /* convex route: {class, partner} pairs, class == bisector */
} s_pc_geom;

typedef struct {
    int status;
    const char *why;               /* PC_BAD / PC_KEYMISMATCH reason */
    int nv, nf, ntri;              /* vertices, facets, fan triangles */
    int *vrep;                     /* nv: candidate index representing each vertex */
    int *fplane;                   /* nf: plane class code of each facet */
    int *fcoinc;                   /* nf: bisector facet also lying in tet face 0..3 (coinc)
                                      or in a domain class (4, convex route); else -1 */
    int *foff;                     /* nf+1: facet cycle offsets into fv */
    int *fv;                       /* outward (CCW) cycles, local vertex ids, min key first */
    double volume;                 /* fan volume from the representatives' coordinates */
} s_pcomb;

/* The piece as an s_convh: the lattice vertices (representative coordinates) and
 * the outward facet fans; fnormals are the per-triangle cross products (as
 * volume_convhull expects). Returns 1 OK, 0 allocation error (*out zeroed). */
static inline int pcomb_to_convh(const s_pcomb *P, const s_point *pts, s_convh *out)
{
    memset(out, 0, sizeof(*out));
    out->points.p = (s_point *)malloc(sizeof(s_point) * (size_t)(P->nv ? P->nv : 1));
    out->faces    = (int *)malloc(sizeof(int) * 3 * (size_t)(P->ntri ? P->ntri : 1));
    out->fnormals = (s_point *)malloc(sizeof(s_point) * (size_t)(P->ntri ? P->ntri : 1));
    if (!out->points.p || !out->faces || !out->fnormals) {
        free(out->points.p); free(out->faces); free(out->fnormals);
        memset(out, 0, sizeof(*out));
        return 0;
    }
    out->points.N = P->nv;
    for (int v = 0; v < P->nv; v++) out->points.p[v] = pts[P->vrep[v]];
    int t = 0;
    for (int f = 0; f < P->nf; f++) {
        int o = P->foff[f], k = P->foff[f+1] - o;
        for (int i = 1; i + 1 < k; i++, t++) {
            int a = P->fv[o], b = P->fv[o+i], c = P->fv[o+i+1];
            out->faces[3*t] = a; out->faces[3*t+1] = b; out->faces[3*t+2] = c;
            s_point A = out->points.p[a], B = out->points.p[b], C = out->points.p[c];
            out->fnormals[t] = cross_prod(subtract_points(B, A), subtract_points(C, A));
        }
    }
    out->Nf = t;
    return 1;
}

static inline void pcomb_free(s_pcomb *P)
{
    free(P->vrep); free(P->fplane); free(P->fcoinc); free(P->foff); free(P->fv);
    memset(P, 0, sizeof(*P));
}

/* Adjacent-class entry for domain classes c1 != c2 (NULL if not adjacent). */
static inline const int *pc_dom_pair(const s_pc_dom *D, int c1, int c2)
{
    if (c1 > c2) { int t = c1; c1 = c2; c2 = t; }
    int lo = 0, hi = D->npair - 1;
    while (lo <= hi) {
        int mid = (lo + hi) >> 1;
        const int *e = D->pair + 6 * mid;
        if (e[0] == c1 && e[1] == c2) return e;
        if (e[0] < c1 || (e[0] == c1 && e[1] < c2)) lo = mid + 1; else hi = mid - 1;
    }
    return NULL;
}

/* Build the lattice of the piece whose candidates are pts[0..n) / labels[0..n).
 * Returns P->status. */
int pcomb_build(const s_point *pts, const s_vlabel *labels, int n,
                const s_pc_geom *G, s_pcomb *P);

#endif
