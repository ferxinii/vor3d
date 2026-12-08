/* Cell surfaces of a non-convex domain (washer, L prism), random seeds:
 *   1. corners only: no vertex inside a bisector facet (all its triangles on one
 *      bisector), none inside a Voronoi edge (exactly two bisectors, no boundary
 *      triangle), none inside a flat piece of the domain boundary (its boundary
 *      triangles exactly coplanar, at most one bisector through it);
 *   2. conforming: every triangle of cell i labelled j appears in cell j labelled
 *      i with the same three doubles in reversed order;
 *   3. cdt_tetrahedralize builds on every cell surface.
 * Exit 0 = all pass. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "vor3d.h"
#include "dt.h"
#include "predicates_basic.h"

static unsigned long long rng_state;
static double rnd(void *ctx)
{
    (void)ctx;
    rng_state = rng_state * 6364136223846793005ULL + 1442695040888963407ULL;
    return (double)(rng_state >> 11) / 9007199254740992.0;
}

/* Washer: annulus (r_in < r_out) extruded over z in [-H/2, H/2], K segments. */
static s_trimesh make_washer(double r_in, double r_out, double H, int K)
{
    s_point *pts = malloc(sizeof(s_point) * 4 * K);
    int *fc = malloc(sizeof(int) * 3 * 8 * K);
    for (int k = 0; k < K; k++) {
        double a = 2.0 * M_PI * k / K, c = cos(a), s = sin(a);
        pts[k]         = (s_point){{{ r_out*c, r_out*s, -H/2 }}};
        pts[K + k]     = (s_point){{{ r_out*c, r_out*s,  H/2 }}};
        pts[2*K + k]   = (s_point){{{ r_in*c,  r_in*s,  -H/2 }}};
        pts[3*K + k]   = (s_point){{{ r_in*c,  r_in*s,   H/2 }}};
    }
    int nf = 0;
    for (int k = 0; k < K; k++) {
        int k1 = (k + 1) % K;
        int ob = k, ob1 = k1, ot = K+k, ot1 = K+k1;
        int ib = 2*K+k, ib1 = 2*K+k1, it = 3*K+k, it1 = 3*K+k1;
        int q[8][3] = { {ob, ob1, ot}, {ob1, ot1, ot}, {ib, it, ib1}, {ib1, it, it1},
                        {ot, ot1, it}, {ot1, it1, it}, {ob, ib, ob1}, {ob1, ib, ib1} };
        memcpy(fc + 3 * nf, q, sizeof q); nf += 8;
    }
    s_trimesh m = trimesh_from_arrays(pts, 4 * K, fc, nf);
    free(pts); free(fc);
    return m;
}

static bool coplanar(s_point a, s_point b, s_point c, s_point d)
{
    return orient3d(a.x,a.y,a.z, b.x,b.y,b.z, c.x,c.y,c.z, d.x,d.y,d.z) == 0;
}

/* Vertices of one surface that are not corners (check 1). */
static int count_non_corners(const s_vcell_surface *S)
{
    const s_trimesh *m = &S->mesh;
    int nv = m->points.N, nf = m->Nf, bad = 0;
    int *off = calloc((size_t)nv + 1, sizeof *off), *inc = malloc(sizeof(int) * 3 * nf);
    for (int i = 0; i < 3 * nf; i++) off[m->faces[i] + 1]++;
    for (int v = 0; v < nv; v++) off[v + 1] += off[v];
    int *fill = malloc(sizeof(int) * (nv + 1)); memcpy(fill, off, sizeof(int) * (nv + 1));
    for (int i = 0; i < 3 * nf; i++) inc[fill[m->faces[i]]++] = i / 3;

    for (int v = 0; v < nv; v++) {
        int bis[3], nbis = 0, nbdry = 0, first_bdry = -1;
        for (int k = off[v]; k < off[v + 1]; k++) {
            int f = inc[k], j = S->nbr[f];
            if (j < 0) { nbdry++; if (first_bdry < 0) first_bdry = f; continue; }
            int seen = 0;
            for (int b = 0; b < nbis; b++) seen |= bis[b] == j;
            if (!seen && nbis < 3) bis[nbis++] = j;
        }
        bool flat = false;
        if (nbdry > 0 && nbis <= 1) {
            const int *F = m->faces + 3 * first_bdry;
            s_point a = m->points.p[F[0]], b = m->points.p[F[1]], c = m->points.p[F[2]];
            flat = true;
            for (int k = off[v]; k < off[v + 1] && flat; k++) {
                int f = inc[k];
                if (S->nbr[f] >= 0) continue;
                for (int t = 0; t < 3; t++)
                    if (!coplanar(a, b, c, m->points.p[m->faces[3 * f + t]])) flat = false;
            }
        }
        if ((nbdry == 0 && nbis <= 2) || flat) {
            if (bad < 3) printf("    non-corner vertex %d: %d bisector(s), %d boundary triangles%s\n",
                                v, nbis, nbdry, flat ? " (flat)" : "");
            bad++;
        }
    }
    free(off); free(inc); free(fill);
    return bad;
}

typedef struct { int lo, hi, side; double c[9]; } s_rec;

static int rec_cmp(const void *A, const void *B)
{
    const s_rec *a = A, *b = B;
    if (a->lo != b->lo) return a->lo - b->lo;
    if (a->hi != b->hi) return a->hi - b->hi;
    int c = memcmp(a->c, b->c, sizeof a->c);
    return c ? c : a->side - b->side;
}

/* A triangle as seen from the cell with the smaller index: reversed when seen
 * from the other one, then rotated so its smallest point comes first. */
static void rec_set(s_rec *r, int i, int j, const s_point *P, const int *F)
{
    r->lo = i < j ? i : j; r->hi = i < j ? j : i; r->side = i < j ? 0 : 1;
    const s_point *q[3] = { &P[F[0]], &P[F[r->side ? 2 : 1]], &P[F[r->side ? 1 : 2]] };
    int s = 0;
    for (int k = 1; k < 3; k++) if (memcmp(q[k]->coords, q[s]->coords, 24) < 0) s = k;
    for (int k = 0; k < 3; k++) memcpy(r->c + 3 * k, q[(s + k) % 3]->coords, 24);
}

/* Bisector triangles without their reversed copy in the neighbour (check 2). */
static int count_unmatched(const s_vdiagram *vd)
{
    size_t n = 0, cap = 1024;
    s_rec *R = malloc(cap * sizeof *R);
    for (int i = 0; i < vd->seeds.N; i++)
        for (int c = 0; c < vd->vcells[i].N_surface; c++) {
            const s_vcell_surface *S = &vd->vcells[i].surface[c];
            for (int f = 0; f < S->mesh.Nf; f++) {
                if (S->nbr[f] < 0) continue;
                if (n == cap) R = realloc(R, (cap *= 2) * sizeof *R);
                rec_set(&R[n++], i, S->nbr[f], S->mesh.points.p, S->mesh.faces + 3 * f);
            }
        }
    qsort(R, n, sizeof *R, rec_cmp);
    int bad = 0;
    for (size_t a = 0; a < n; ) {
        size_t b = a + 1;
        while (b < n && R[b].lo == R[a].lo && R[b].hi == R[a].hi &&
               !memcmp(R[b].c, R[a].c, sizeof R[a].c)) b++;
        if (!(b - a == 2 && R[a].side == 0 && R[a + 1].side == 1)) bad++;
        a = b;
    }
    free(R);
    return bad;
}

static int run(const char *name, const s_trimesh *mesh, int N, unsigned long long seed)
{
    s_vor3d_opts o = { .randd01 = rnd, .tol_dup = 1e-12 };
    rng_state = seed;
    s_vor3d_domain D = vor3d_domain_from_trimesh(&o, mesh);
    if (!vor3d_domain_is_valid(&D)) { printf("%s: domain failed\n", name); return 1; }
    s_points S = { 0, malloc(sizeof(s_point) * N) };
    while (S.N < N) {
        s_point x;
        for (int k = 0; k < 3; k++)
            x.coords[k] = D.bbox_min.coords[k] + rnd(NULL) * (D.bbox_max.coords[k] - D.bbox_min.coords[k]);
        if (vor3d_domain_contains(&D, x)) S.p[S.N++] = x;
    }
    s_vdiagram vd = vdiagram_from_seeds(&o, &D, &S, NULL, NULL);
    if (!vdiagram_is_valid(&vd)) { printf("%s: diagram failed\n", name); return 1; }

    int non_corner = 0, cdt_fail = 0, surfaces = 0;
    for (int i = 0; i < vd.seeds.N; i++)
        for (int c = 0; c < vd.vcells[i].N_surface; c++) {
            const s_vcell_surface *Sf = &vd.vcells[i].surface[c];
            surfaces++;
            non_corner += count_non_corners(Sf);
            s_scplx K = cdt_tetrahedralize(&Sf->mesh, 1e-9, false);
            if (!K.head) { printf("    cell %d surface %d: CDT failed\n", i, c); cdt_fail++; }
            else free_complex(&K);
        }
    int unmatched = count_unmatched(&vd);
    int fail = non_corner + unmatched + cdt_fail;
    printf("%-7s N %d: %d surfaces, non-corner vertices %d, unmatched bisector triangles %d, "
           "CDT failures %d  %s\n", name, N, surfaces, non_corner, unmatched, cdt_fail, fail ? "FAIL" : "ok");
    free_vdiagram(&vd); free(S.p); free_vor3d_domain(&D);
    return fail != 0;
}

int main(int argc, char **argv)
{
    (void)argc; (void)argv;
    int fail = 0;
    s_trimesh w = make_washer(1.0, 2.0, 2.0, 24);
    s_trimesh l = trimesh_from_obj("example/meshes/lshape.obj");
    for (int set = 0; set < 2; set++) {
        unsigned long long seed = 0x9E3779B97F4A7C15ULL + 7919ULL * set;
        fail |= run("washer", &w, 200, seed);
        fail |= run("lshape", &l, 200, seed);
    }
    free_trimesh(&w); free_trimesh(&l);
    printf("%s\n", fail ? "FAILED" : "ALL PASS");
    return fail;
}
