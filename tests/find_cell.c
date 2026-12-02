/* vdiagram_find_cell, judged exactly: random points of the bbox get -1 iff they
 * are outside the domain; without merging, the cell is an exactly nearest power
 * seed (brute force); with merging, it is the nearest seed or a merged part (a
 * piece of the answer contains the point, at least one such point checked).
 * Cases: lshape and a weighted convex cube with dominating seeds (the piece test
 * missed points in both), trefoil with merged stray components.
 * Built and run by CTest. Exit 0 = all pass. */

#include "vor3d.h"
#include "predicates_lp.h"
#include "predicates_lp_power.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static double rnd(void *ctx) { (void)ctx; return rand() / (RAND_MAX + 1.0); }

/* sign(pow_j(x) - pow_i(x)) */
static int power_cmp(const s_vdiagram *vd, const double *w, s_point x, int i, int j)
{
    s_point a = vd->seeds.p[i], b = vd->seeds.p[j];
    return w ? power_lp2_feasible_T0_T1_S(x.x,x.y,x.z, a.x,a.y,a.z, b.x,b.y,b.z, w[i], w[j])
             : lp2_feasible_T0_T1_S(x.x,x.y,x.z, a.x,a.y,a.z, b.x,b.y,b.z);
}

static bool in_some_piece(const s_vcell *c, s_point x)
{
    for (int p = 0; p < c->N_pieces; p++) {
        e_geom_test t = test_point_in_convhull(&c->pieces[p], x, 0);
        if (t == TEST_IN || t == TEST_BOUNDARY) return true;
    }
    return false;
}

/* mesh NULL = unit cube. grid: G^3 seeds padded around the bbox. */
static int run(const char *mesh, int G, bool weighted, bool merge, int NQ)
{
    srand(7);
    s_vor3d_opts o = { .randd01 = rnd, .tol_dup = 1e-12, .diagram_merge_stray_components = merge };
    s_vor3d_domain D;
    if (!mesh) {
        s_point c[8];
        for (int i = 0; i < 8; i++) c[i] = (s_point){{{ i & 1, (i >> 1) & 1, (i >> 2) & 1 }}};
        D = vor3d_domain_from_points(&(s_points){ 8, c });
    } else {
        s_trimesh m = trimesh_from_obj(mesh);
        D = vor3d_domain_from_trimesh(&o, &m);
        free_trimesh(&m);
    }
    if (!vor3d_domain_is_valid(&D)) { printf("%s: domain FAIL\n", mesh); return 1; }
    s_point lo = D.bbox_min, d = subtract_points(D.bbox_max, lo);
    s_points S = { G * G * G, malloc(sizeof(s_point) * (size_t)(G * G * G)) };
    int k = 0;
    for (int i = 0; i < G; i++) for (int j = 0; j < G; j++) for (int l = 0; l < G; l++)
        S.p[k++] = (s_point){{{ lo.x + d.x * (-.05 + 1.1 * i / (G - 1)),
                                lo.y + d.y * (-.05 + 1.1 * j / (G - 1)),
                                lo.z + d.z * (-.05 + 1.1 * l / (G - 1)) }}};
    double *w = NULL, *wk = NULL, sp = cbrt(d.x * d.y * d.z / S.N);
    if (weighted) {
        w = malloc(sizeof(double) * (size_t)S.N);
        for (int i = 0; i < S.N; i++) w[i] = (i % 7 == 0 && i < 21) ? 4.0 * sp * sp : 0.01 * sp * sp;
    }
    int *kept = malloc(sizeof(int) * (size_t)S.N);
    s_vdiagram vd = vdiagram_from_seeds(&o, &D, &S, w, kept);
    int n_in = 0, n_lost = 0, n_outcell = 0, n_far = 0, n_merged = 0;
    if (vdiagram_is_valid(&vd)) {
        if (w) {
            wk = calloc((size_t)vd.seeds.N, sizeof(double));
            for (int i = 0; i < S.N; i++) if (kept[i] >= 0) wk[kept[i]] = w[i];
        }
        for (int q = 0; q < NQ; q++) {
            s_point x;
            for (int a = 0; a < 3; a++) x.coords[a] = lo.coords[a] + d.coords[a] * rnd(NULL);
            int f = vdiagram_find_cell(&D, &vd, x);
            if (!vor3d_domain_contains(&D, x)) { n_outcell += f >= 0; continue; }
            n_in++;
            if (f < 0) { n_lost++; continue; }
            bool nearest = true;
            for (int j = 0; j < vd.seeds.N && nearest; j++)
                if (j != f && power_cmp(&vd, wk, x, f, j) < 0) nearest = false;
            if (nearest) continue;
            if (merge && in_some_piece(&vd.vcells[f], x)) n_merged++;
            else n_far++;
        }
    }
    int ok = vdiagram_is_valid(&vd) && n_in > 0 && !n_lost && !n_outcell && !n_far && (!merge || n_merged > 0);
    printf("%s grid%d %c m%d: inside %d, lost %d, cell outside %d, not nearest %d, merged %d  %s\n",
           mesh ? mesh : "cube", G, weighted ? 'w' : 'u', merge, n_in, n_lost, n_outcell, n_far,
           n_merged, ok ? "ok" : "FAIL");
    free_vdiagram(&vd);
    free_vor3d_domain(&D);
    free(S.p); free(w); free(wk); free(kept);
    return !ok;
}

int main(void)
{
    int n_fail = 0;
    n_fail += run("example/meshes/lshape.obj", 5, false, false, 20000);
    n_fail += run(NULL, 5, true, false, 20000);
    n_fail += run("example/meshes/trefoil.obj", 7, false, true, 5000);
    return n_fail != 0;
}
