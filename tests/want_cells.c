/* opts.diagram_want_cells: a diagram built with a mask (with and without
 * out_kept_idx, with and without diagram_skip_cell_surfaces) against the same
 * diagram without it. A wanted cell is bitwise the same (volume, pieces,
 * surfaces); any other cell is empty; vd.wanted records the mask by cell and
 * vdiagram_vol_rel_err is NaN; seeds and adjacency are unchanged;
 * vdiagram_find_cell gives the same wanted cell, VDIAGRAM_CELL_UNWANTED for a
 * point of another cell, -1 outside. Masks: every 3rd seed, and a sparse one
 * (every 17th) that leaves most cells unclipped. Cases with random seeds (each
 * with a duplicate seed): a convex cube, lshape, a weighted lshape, trefoil with
 * merged stray components (a stray cluster reaches beyond the wanted cells'
 * neighbours, so the clip takes a second round). Cases with 5^3 seed lattices
 * and merged strays (cospherical seeds, strays received by whole cells):
 * ushape, unweighted and weighted. Built and run by CTest. Exit 0 = all pass. */

#include "vor3d.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static double rnd(void) { return rand() / (RAND_MAX + 1.0); }

static bool same_points(const s_points *a, const s_points *b)
{
    return a->N == b->N && (a->N == 0 || !memcmp(a->p, b->p, sizeof(s_point) * (size_t)a->N));
}

static bool same_ints(const int *a, const int *b, int n)
{
    return n == 0 || !memcmp(a, b, sizeof(int) * (size_t)n);
}

static bool same_cell(const s_vcell *a, const s_vcell *b)
{
    if (a->volume != b->volume || a->N_pieces != b->N_pieces || a->N_surface != b->N_surface)
        return false;
    for (int p = 0; p < a->N_pieces; p++) {
        const s_convh *x = &a->pieces[p], *y = &b->pieces[p];
        if (!same_points(&x->points, &y->points) || x->Nf != y->Nf ||
            !same_ints(x->faces, y->faces, 3 * x->Nf)) return false;
    }
    for (int s = 0; s < a->N_surface; s++) {
        const s_vcell_surface *x = &a->surface[s], *y = &b->surface[s];
        if (!same_points(&x->mesh.points, &y->mesh.points) || x->mesh.Nf != y->mesh.Nf ||
            !same_ints(x->mesh.faces, y->mesh.faces, 3 * x->mesh.Nf) ||
            !same_ints(x->nbr, y->nbr, x->mesh.Nf)) return false;
    }
    return true;
}

static bool is_empty(const s_vcell *c, int i)
{
    return c->seed_id == i && c->volume == 0.0 && c->N_pieces == 0 && !c->pieces &&
           c->N_surface == 0 && !c->surface;
}

/* Masked diagram m against the full diagram f (kept: input seed -> slot). */
static int compare(const char *name, const s_vor3d_domain *D, const s_vdiagram *f,
                   const s_vdiagram *m, const int *kept, const bool *want, int n_in,
                   bool skip_surfaces)
{
    if (!vdiagram_is_valid(m) || !same_points(&f->seeds, &m->seeds) ||
        !same_ints(f->adj_offset, m->adj_offset, f->seeds.N + 1) ||
        !same_ints(f->adj_neighbor, m->adj_neighbor, f->adj_offset[f->seeds.N]) ||
        f->wanted || !m->wanted || isnan(vdiagram_vol_rel_err(f)) ||
        !isnan(vdiagram_vol_rel_err(m))) {
        printf("%s: diagram differs FAIL\n", name);
        return 1;
    }
    int n_bad = 0, n_want = 0;
    for (int i = 0; i < n_in; i++) {
        int k = kept[i];
        if (k < 0) continue;
        const s_vcell *a = &f->vcells[k], *b = &m->vcells[k];
        n_bad += m->wanted[k] != want[i];
        if (!want[i]) { n_bad += !is_empty(b, k); continue; }
        n_want++;
        if (skip_surfaces) {
            s_vcell c = *a;
            c.N_surface = 0; c.surface = NULL;
            n_bad += !same_cell(&c, b);
        } else {
            n_bad += !same_cell(a, b);
        }
    }
    int n_loc = 0, n_unwanted = 0;
    srand(5);
    for (int q = 0; q < 2000; q++) {
        s_point x;
        for (int a = 0; a < 3; a++)
            x.coords[a] = D->bbox_min.coords[a] + (D->bbox_max.coords[a] - D->bbox_min.coords[a]) * rnd();
        int c = vdiagram_find_cell(D, f, x);
        if (c >= 0 && !m->wanted[c]) { c = VDIAGRAM_CELL_UNWANTED; n_unwanted++; }
        n_loc += vdiagram_find_cell(D, m, x) != c;
    }
    int fail = n_bad || n_loc || !n_want || !n_unwanted;
    printf("%-34s cells %3d wanted %3d bad %d find_cell differs %d %s\n", name, f->seeds.N, n_want,
           n_bad, n_loc, fail ? "FAIL" : "OK");
    return fail;
}

/* Seeds of a case: n random seeds in the bbox, the last a copy of the first, or
 * (lattice > 0) a lattice^3 grid over the bbox grown by 5 % on each side. */
static s_points case_seeds(const s_vor3d_domain *D, int n, int lattice)
{
    s_point lo = D->bbox_min, d = subtract_points(D->bbox_max, lo);
    s_points S = { lattice ? lattice * lattice * lattice : n, NULL };
    S.p = malloc(sizeof(s_point) * (size_t)S.N);
    if (lattice) {
        int k = 0;
        for (int i = 0; i < lattice; i++) for (int j = 0; j < lattice; j++) for (int l = 0; l < lattice; l++)
            S.p[k++] = (s_point){{{ lo.x + d.x * (-.05 + 1.1 * i / (lattice - 1)),
                                    lo.y + d.y * (-.05 + 1.1 * j / (lattice - 1)),
                                    lo.z + d.z * (-.05 + 1.1 * l / (lattice - 1)) }}};
        return S;
    }
    for (int i = 0; i < n; i++)
        for (int a = 0; a < 3; a++) S.p[i].coords[a] = lo.coords[a] + d.coords[a] * rnd();
    S.p[n - 1] = S.p[0];
    return S;
}

/* mesh NULL = unit cube. Weights: random (random seeds) or a few heavy seeds
 * (lattice). Each mask (every stride-th seed, and the duplicate) in 3 variants. */
static int run(const char *mesh, int n, int lattice, bool weighted, bool merge)
{
    s_vor3d_opts o = { .tol_dup = 1e-12, .diagram_merge_stray_components = merge };
    s_vor3d_domain D;
    srand(3);
    if (!mesh) {
        s_point c[8];
        for (int i = 0; i < 8; i++) c[i] = (s_point){{{ i & 1, (i >> 1) & 1, (i >> 2) & 1 }}};
        D = vor3d_domain_from_points(&(s_points){ 8, c });
    } else {
        s_trimesh m = trimesh_from_obj(mesh);
        D = vor3d_domain_from_trimesh(&o, &m);
        free_trimesh(&m);
    }
    const char *name = mesh ? strrchr(mesh, '/') + 1 : "cube";
    if (!vor3d_domain_is_valid(&D)) { printf("%s: domain FAIL\n", name); return 1; }

    s_points S = case_seeds(&D, n, lattice);
    n = S.N;
    double *w = weighted ? malloc(sizeof(double) * (size_t)n) : NULL;
    double sp = cbrt(D.volume / n);
    for (int i = 0; w && i < n; i++)
        w[i] = !lattice ? 0.01 * rnd() : (i % 7 == 0 && i < 21) ? 4.0 * sp * sp : 0.01 * sp * sp;
    bool *want = malloc(sizeof(bool) * (size_t)n);
    int *kept = malloc(sizeof(int) * (size_t)n), *kept_m = malloc(sizeof(int) * (size_t)n);

    char label[64];
    int n_fail = 0;
    s_vdiagram f = vdiagram_from_seeds(&o, &D, &S, w, kept);
    if (!vdiagram_is_valid(&f)) { printf("%s: full diagram FAIL\n", name); n_fail++; goto out; }
    for (int stride = 3; stride <= 17; stride += 14) {
        for (int i = 0; i < n; i++) want[i] = i % stride == 0;
        want[n - 1] = true;
        for (int variant = 0; variant < 3; variant++) {
            s_vor3d_opts om = o;
            om.diagram_want_cells = want;
            om.diagram_skip_cell_surfaces = variant == 2;
            s_vdiagram m = vdiagram_from_seeds(&om, &D, &S, w, variant == 0 ? kept_m : NULL);
            if (variant == 0 && !same_ints(kept, kept_m, n)) { printf("%s: kept differs FAIL\n", name); n_fail++; }
            snprintf(label, sizeof label, "%s%s%s 1/%d %s", name, lattice ? " lattice" : "",
                     weighted ? " w" : "", stride,
                     variant == 0 ? "mask" : variant == 1 ? "mask, no kept" : "mask, no surf");
            n_fail += compare(label, &D, &f, &m, kept, want, n, variant == 2);
            free_vdiagram(&m);
        }
    }
    free_vdiagram(&f);
out:
    free_points(&S); free(w); free(want); free(kept); free(kept_m);
    free_vor3d_domain(&D);
    return n_fail;
}

int main(void)
{
    int n_fail = 0;
    n_fail += run(NULL, 60, 0, false, false);
    n_fail += run("example/meshes/lshape.obj", 80, 0, false, false);
    n_fail += run("example/meshes/lshape.obj", 80, 0, true, false);
    n_fail += run("example/meshes/trefoil.obj", 125, 0, false, true);
    n_fail += run("example/meshes/ushape.obj", 0, 5, false, true);
    n_fail += run("example/meshes/ushape.obj", 0, 5, true, true);
    printf("%s\n", n_fail ? "FAIL" : "ALL OK");
    return n_fail != 0;
}
