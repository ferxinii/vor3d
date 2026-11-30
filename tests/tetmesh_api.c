/* Public delaunay.h API: delaunay_3d / tetrahedralize_trimesh -> s_tetmesh.
 * Checks: positive orientation (exact), neighbor symmetry (neighbors[4t+k] shares the
 * face opposite vertex k), volume == hull / mesh volume, out_kept_idx, points
 * compaction + order, failure results; alpha_shape_3d in-tets (alpha_shape_return_tets).
 * Built and run by CTest (tests/CMakeLists.txt). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "delaunay.h"
#include "alpha.h"
#include "convh.h"
#include "trimesh.h"
#include "points.h"
#include "gtests.h"

static int n_fail = 0;
#define CHECK(c, ...) do { if (!(c)) { n_fail++; printf("  FAIL: " __VA_ARGS__); printf("\n"); } } while (0)

static double urand(unsigned *s) { *s = *s * 1664525u + 1013904223u; return (*s >> 8) / 16777216.0; }

static bool has(const int *v, int x) { return v[0]==x || v[1]==x || v[2]==x || v[3]==x; }

/* Orientation, neighbor symmetry; returns total volume and boundary-face count. */
static double check_mesh(const s_tetmesh *M, int *N_bnd, const char *tag)
{
    double vol = 0.0; int nb = 0, n_neg = 0, n_asym = 0;
    bool *used = calloc((size_t)M->points.N, sizeof(bool));
    for (int t = 0; t < M->N_tets; t++) {
        const int *v = &M->tets[4*t];
        s_point P[4];
        for (int k = 0; k < 4; k++) { P[k] = M->points.p[v[k]]; used[v[k]] = true; }
        if (test_orientation(P, P[3]) <= 0) n_neg++;   /* exact */
        vol += signed_volume_tetra(P);
        for (int k = 0; k < 4; k++) {
            int u = M->neighbors[4*t+k];
            if (u < 0) { nb++; continue; }
            const int *w = &M->tets[4*u];
            int back = -1;
            for (int j = 0; j < 4; j++) if (M->neighbors[4*u+j] == t) back = j;
            bool ok = back >= 0 && !has(w, v[k]) && !has(v, w[back]);
            for (int j = 0; j < 4; j++) if (j != k && !has(w, v[j])) ok = false;
            if (!ok) n_asym++;
        }
    }
    int n_unused = 0;
    for (int i = 0; i < M->points.N; i++) n_unused += !used[i];
    free(used);
    CHECK(n_neg == 0, "%s: %d non-positive tets", tag, n_neg);
    CHECK(n_asym == 0, "%s: %d bad neighbor entries", tag, n_asym);
    CHECK(n_unused == 0, "%s: %d unused points", tag, n_unused);
    *N_bnd = nb;
    return vol;
}

static void test_delaunay(int N, bool weighted, unsigned seed)
{
    char tag[64]; snprintf(tag, sizeof tag, "delaunay N=%d w=%d", N, weighted);
    unsigned s = seed;
    s_point *p = malloc((size_t)(N + 5) * sizeof(s_point));
    double *w = malloc((size_t)(N + 5) * sizeof(double));
    for (int i = 0; i < N; i++) {
        p[i] = (s_point){{{ urand(&s), urand(&s), urand(&s) }}};
        w[i] = weighted ? 0.01 * urand(&s) : 0.0;
    }
    int Nin = N;
    p[Nin] = p[3]; w[Nin++] = w[3];                       /* exact duplicate */
    if (weighted) { p[Nin] = (s_point){{{0.5, 0.5, 0.5}}}; w[Nin++] = -10.0; } /* redundant */
    s_points pts = { Nin, p };
    int *kept = malloc((size_t)Nin * sizeof(int));
    s_tetmesh M = delaunay_3d(&(s_vor3d_opts){ .tol_dup = 1e-12 }, &pts, weighted ? w : NULL, kept);
    CHECK(tetmesh_is_valid(&M), "%s: invalid", tag);
    if (!tetmesh_is_valid(&M)) goto out;
    CHECK((M.weights != NULL) == weighted, "%s: weights presence", tag);

    int nb; double vol = check_mesh(&M, &nb, tag);
    s_convh H = {0};
    convhull_from_points(&pts, &H);
    double vh = volume_convhull(&H);
    CHECK(fabs(vol - vh) < 1e-10 * vh, "%s: vol %.15g vs hull %.15g", tag, vol, vh);
    CHECK(nb == H.Nf || weighted, "%s: %d boundary faces vs %d hull faces", tag, nb, H.Nf);
    free_convhull(&H);

    int n_kept = 0, prev = -1, bad_map = 0, bad_order = 0;
    for (int i = 0; i < Nin; i++) {
        if (kept[i] < 0) continue;
        n_kept++;
        if (kept[i] >= M.points.N || distance(M.points.p[kept[i]], p[i]) != 0.0) bad_map++;
        if (weighted && M.weights[kept[i]] != w[i]) bad_map++;
        if (kept[i] <= prev) bad_order++;
        prev = kept[i];
    }
    CHECK(bad_map == 0, "%s: %d bad kept_idx entries", tag, bad_map);
    CHECK(bad_order == 0, "%s: kept_idx not increasing (order lost)", tag);
    CHECK(n_kept == M.points.N, "%s: %d kept vs %d points", tag, n_kept, M.points.N);
    CHECK((kept[3] == -1) != (kept[N] == -1), "%s: copies kept (%d, %d)", tag, kept[3], kept[N]);
    if (weighted) CHECK(kept[N+1] == -1, "%s: redundant kept (%d)", tag, kept[N+1]);
    printf("  %-28s tets=%6d pts=%5d bnd=%4d vol=%.6f\n", tag, M.N_tets, M.points.N, nb, vol);
out:
    free_tetmesh(&M);
    free(kept); free(p); free(w);
}

static void test_failures(void)
{
    s_point p[5] = { {{{0,0,0}}}, {{{1,0,0}}}, {{{0,1,0}}}, {{{1,1,0}}}, {{{2,3,0}}} };
    int kept[5] = { 7, 7, 7, 7, 7 };
    s_points three = { 3, p };
    s_tetmesh M = delaunay_3d(&(s_vor3d_opts){ .tol_dup = 1e-12 }, &three, NULL, kept);
    CHECK(!tetmesh_is_valid(&M) && M.points.N == 0, "N=3 must fail");
    CHECK(kept[0] == -1 && kept[2] == -1, "N=3 kept must be -1");
    free_tetmesh(&M);
    s_points flat = { 5, p };
    M = delaunay_3d(&(s_vor3d_opts){ .tol_dup = 1e-12 }, &flat, NULL, kept);
    CHECK(!tetmesh_is_valid(&M), "coplanar must fail");
    for (int i = 0; i < 5; i++) CHECK(kept[i] == -1, "coplanar kept[%d] = %d", i, kept[i]);
    free_tetmesh(&M);
    free_tetmesh(&M);  /* idempotent */
    M = tetrahedralize_trimesh(&(s_vor3d_opts){ .tol_dup = 1e-12 }, &(s_trimesh){0});
    CHECK(!tetmesh_is_valid(&M), "empty trimesh must fail");
    free_tetmesh(&M);
    printf("  failures ok\n");
}

static void test_trimesh(const char *name)
{
    char path[256]; snprintf(path, sizeof path, "example/meshes/%s.obj", name);
    s_trimesh T = trimesh_from_obj(path);
    if (!trimesh_is_valid(&T)) { n_fail++; printf("  FAIL: cannot load %s\n", path); return; }
    s_tetmesh M = tetrahedralize_trimesh(&(s_vor3d_opts){ .tol_dup = 1e-12 }, &T);
    CHECK(tetmesh_is_valid(&M), "%s: invalid", name);
    if (tetmesh_is_valid(&M)) {
        int nb; double vol = check_mesh(&M, &nb, name);
        double vm = fabs(volume_trimesh(&T));
        CHECK(fabs(vol - vm) < 1e-9 * vm, "%s: vol %.15g vs mesh %.15g", name, vol, vm);
        CHECK(M.points.N >= T.points.N, "%s: fewer points than mesh", name);
        int moved = 0;
        for (int i = 0; i < T.points.N && i < M.points.N; i++)
            moved += distance(M.points.p[i], T.points.p[i]) != 0.0;
        CHECK(moved == 0, "%s: %d mesh points not at their index", name, moved);
        CHECK(M.points.N > T.points.N || nb == T.Nf, "%s: %d boundary faces vs %d mesh faces",
              name, nb, T.Nf);
        CHECK(M.weights == NULL, "%s: weights set", name);
        printf("  %-28s tets=%6d pts=%5d (mesh %d) bnd=%4d vol=%.6f\n",
               name, M.N_tets, M.points.N, T.points.N, nb, vol);
    }
    free_tetmesh(&M);
    free_trimesh(&T);
}

/* tol_dup is for input points: below their smallest distance it changes nothing,
 * although Steiner points may be closer than that to a vertex. */
static void test_tol_dup(void)
{
    s_trimesh T = trimesh_from_obj("example/meshes/lshape.obj");
    s_tetmesh A = tetrahedralize_trimesh(NULL, &T);
    s_tetmesh B = tetrahedralize_trimesh(&(s_vor3d_opts){ .tol_dup = 0.5 }, &T);   /* spacing 1 */
    CHECK(tetmesh_is_valid(&A) && tetmesh_is_valid(&B), "tol_dup: invalid");
    CHECK(A.points.N == B.points.N && A.N_tets == B.N_tets &&
          memcmp(A.tets, B.tets, (size_t)A.N_tets * 4 * sizeof(int)) == 0, "tol_dup changed the result");
    free_tetmesh(&A); free_tetmesh(&B);
    free_trimesh(&T);
}

/* Two tets that cross: not a valid mesh, must fail cleanly. */
static void test_self_intersecting(void)
{
    s_point p[8] = { {{{0,0,0}}}, {{{1,0,0}}}, {{{0,1,0}}}, {{{0,0,1}}},
                     {{{0.2,0.2,-0.5}}}, {{{0.9,0.3,-0.5}}}, {{{0.3,0.9,-0.5}}}, {{{0.3,0.3,0.3}}} };
    int f[24] = { 0,2,1, 0,1,3, 1,2,3, 0,3,2,  4,6,5, 4,5,7, 5,6,7, 4,7,6 };
    s_trimesh T = trimesh_from_arrays(p, 8, f, 8);
    CHECK(trimesh_is_valid(&T), "crossing tets: constructor");
    s_tetmesh M = tetrahedralize_trimesh(NULL, &T);
    CHECK(!tetmesh_is_valid(&M), "crossing tets must fail");
    free_tetmesh(&M);
    free_trimesh(&T);
}

static int cmp3(const void *a, const void *b) { return memcmp(a, b, 3 * sizeof(int)); }
static void sort3(int *v)
{
    for (int i = 0; i < 2; i++) for (int j = 0; j < 2 - i; j++)
        if (v[j] > v[j+1]) { int t = v[j]; v[j] = v[j+1]; v[j+1] = t; }
}

/* alpha_shape_3d with alpha_shape_return_tets: in-tets tetrahedralize the shape, surface first. */
static void test_alpha_tets(int N, bool weighted, double alpha, unsigned seed)
{
    char tag[64]; snprintf(tag, sizeof tag, "ashape N=%d w=%d a=%g", N, weighted, alpha);
    unsigned s = seed;
    s_point *p = malloc((size_t)N * sizeof(s_point));
    double *w = malloc((size_t)N * sizeof(double));
    for (int i = 0; i < N; i++) {
        p[i] = (s_point){{{ urand(&s), urand(&s), urand(&s) }}};
        w[i] = weighted ? 0.001 * urand(&s) : 0.0;
    }
    s_points pts = { N, p };
    s_alpha_shape off = alpha_shape_3d(&(s_vor3d_opts){ .tol_dup = 1e-12 }, &pts, weighted ? w : NULL, alpha, NULL);
    s_alpha_shape as  = alpha_shape_3d(&(s_vor3d_opts){ .tol_dup = 1e-12, .alpha_shape_return_tets = true }, &pts, weighted ? w : NULL, alpha, NULL);
    CHECK(alpha_shape_is_valid(&as), "%s: invalid", tag);
    CHECK(!tetmesh_is_valid(&off.tets), "%s: tets set without alpha_shape_return_tets", tag);
    if (!alpha_shape_is_valid(&as)) goto out;
    CHECK(tetmesh_is_valid(&as.tets), "%s: no tets", tag);
    CHECK(off.surface.Nf == as.surface.Nf && off.volume == as.volume && off.alpha == as.alpha,
          "%s: alpha_shape_return_tets changed the shape", tag);
    const s_tetmesh *M = &as.tets;
    CHECK((M->weights != NULL) == weighted, "%s: weights presence", tag);

    int nb; double vol = check_mesh(M, &nb, tag);
    CHECK(fabs(vol - as.volume) < 1e-12 * as.volume, "%s: tet vol %.15g vs %.15g", tag, vol, as.volume);
    CHECK(nb == as.surface.Nf, "%s: %d boundary faces vs %d surface faces", tag, nb, as.surface.Nf);
    int moved = 0;
    for (int i = 0; i < as.surface.points.N; i++)
        moved += distance(M->points.p[i], as.surface.points.p[i]) != 0.0;
    CHECK(moved == 0, "%s: %d surface points not at their index", tag, moved);

    /* Boundary faces of the tets == surface triangles (as index sets). */
    int *bf = malloc((size_t)3 * (nb > 0 ? nb : 1) * sizeof(int)), m = 0;
    for (int t = 0; t < M->N_tets; t++)
        for (int k = 0; k < 4; k++) {
            if (M->neighbors[4*t+k] >= 0) continue;
            for (int j = 0, q = 0; j < 4; j++) if (j != k) bf[3*m+q++] = M->tets[4*t+j];
            sort3(&bf[3*m]); m++;
        }
    int *sf = malloc((size_t)3 * as.surface.Nf * sizeof(int));
    memcpy(sf, as.surface.faces, (size_t)3 * as.surface.Nf * sizeof(int));
    for (int f = 0; f < as.surface.Nf; f++) sort3(&sf[3*f]);
    qsort(bf, (size_t)m, 3 * sizeof(int), cmp3);
    qsort(sf, (size_t)as.surface.Nf, 3 * sizeof(int), cmp3);
    CHECK(m == as.surface.Nf && memcmp(bf, sf, (size_t)3 * m * sizeof(int)) == 0,
          "%s: boundary faces differ from surface", tag);
    free(bf); free(sf);
    printf("  %-28s tets=%6d pts=%5d (surf %d) bnd=%4d vol=%.6f\n",
           tag, M->N_tets, M->points.N, as.surface.points.N, nb, vol);
out:
    free_alpha_shape(&as);
    free_alpha_shape(&off);
    free(p); free(w);
}

int main(void)
{
    test_failures();
    test_delaunay(4, false, 1);
    test_delaunay(50, false, 2);
    test_delaunay(2000, false, 3);
    test_delaunay(50, true, 4);
    test_delaunay(2000, true, 5);
    const char *meshes[] = { "torus_coarse", "lshape", "cross", "bowl", "ushape", "trefoil", "torus" };
    for (size_t i = 0; i < sizeof meshes / sizeof *meshes; i++) test_trimesh(meshes[i]);
    test_tol_dup();
    test_self_intersecting();
    test_alpha_tets(500, false, 0.02, 6);
    test_alpha_tets(3000, false, 0.005, 7);
    test_alpha_tets(3000, false, NAN, 8);
    test_alpha_tets(2000, true, 0.005, 9);
    if (n_fail) { printf("%d FAILURES\n", n_fail); return 1; }
    printf("ALL PASS\n");
    return 0;
}
