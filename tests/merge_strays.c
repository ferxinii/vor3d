/* diagram_merge_stray_components, judged from public output: the unmerged diagram's
 * surface components are the nodes; a triangle of component c (cell i) labelled j
 * links c to the component of j that has a triangle labelled i containing its
 * centroid; weight = shared area. Flooding from the seeds' components (largest
 * weight first) gives each stray's owner, so merged volume = own seed component +
 * the strays received, under one closed surface with no triangle facing its own
 * cell. Cases (5^3 seed lattices): ushape, unweighted and weighted,
 * whose strays touch whole (never clipped) cells; trefoil, where the largest
 * shared area and the longest shared boundary disagree. Built and run by CTest.
 * Exit 0 = all pass. */

#include "vor3d.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static double rnd(void *ctx) { (void)ctx; return rand() / (RAND_MAX + 1.0); }

static void tri(const s_vcell_surface *s, int t, s_point f[3])
{
    for (int k = 0; k < 3; k++) f[k] = s->mesh.points.p[s->mesh.faces[3*t+k]];
}

/* min barycentric coordinate of q in triangle f, projected along its dominant normal axis */
static double bary_min(const s_point f[3], s_point q)
{
    s_point n = cross_prod(subtract_points(f[1], f[0]), subtract_points(f[2], f[0]));
    int ax = fabs(n.x) > fabs(n.y) ? (fabs(n.x) > fabs(n.z) ? 0 : 2) : (fabs(n.y) > fabs(n.z) ? 1 : 2);
    int u = (ax + 1) % 3, v = (ax + 2) % 3;
    double d = (f[1].coords[u]-f[0].coords[u])*(f[2].coords[v]-f[0].coords[v])
             - (f[2].coords[u]-f[0].coords[u])*(f[1].coords[v]-f[0].coords[v]);
    if (d == 0) return -INFINITY;
    double l[3];
    for (int k = 0; k < 3; k++) {
        const s_point *A = &f[(k+1)%3], *B = &f[(k+2)%3];
        l[k] = ((A->coords[u]-q.coords[u])*(B->coords[v]-q.coords[v])
              - (B->coords[u]-q.coords[u])*(A->coords[v]-q.coords[v])) / d;
    }
    return fmin(l[0], fmin(l[1], l[2]));
}

static bool in_surface(const s_vcell_surface *s, s_point x)
{
    e_geom_test t = point_in_trimesh(&s->mesh, x);
    return t == TEST_IN || t == TEST_BOUNDARY;
}

/* The point that names a cell's own component: its seed, or, when no component holds
 * the seed (seed outside the domain), the centroid of its largest piece. */
static s_point seed_point(const s_vdiagram *vd, int i)
{
    const s_vcell *c = &vd->vcells[i];
    for (int s = 0; s < c->N_surface; s++)
        if (in_surface(&c->surface[s], vd->seeds.p[i])) return vd->seeds.p[i];
    int big = 0;
    for (int p = 1; p < c->N_pieces; p++)
        if (volume_convhull(&c->pieces[p]) > volume_convhull(&c->pieces[big])) big = p;
    return convhull_volume_centroid(&c->pieces[big]);
}

static int run(const char *mesh, int G, bool weighted)
{
    srand(7);
    s_trimesh m = trimesh_from_obj(mesh);
    s_vor3d_domain D = vor3d_domain_from_trimesh(&(s_vor3d_opts){ .randd01 = rnd }, &m);
    free_trimesh(&m);
    if (!vor3d_domain_is_valid(&D)) { printf("%s: domain FAIL\n", mesh); return 1; }
    s_point lo = D.bbox_min, d = subtract_points(D.bbox_max, lo);
    s_points S = { G * G * G, malloc(sizeof(s_point) * (size_t)(G * G * G)) };
    int k = 0;
    for (int i = 0; i < G; i++) for (int j = 0; j < G; j++) for (int l = 0; l < G; l++)
        S.p[k++] = (s_point){{{ lo.x + d.x * (-.05 + 1.1 * i / (G - 1)),
                                lo.y + d.y * (-.05 + 1.1 * j / (G - 1)),
                                lo.z + d.z * (-.05 + 1.1 * l / (G - 1)) }}};
    double *w = NULL, sp = cbrt(d.x * d.y * d.z / S.N);
    if (weighted) {
        w = malloc(sizeof(double) * (size_t)S.N);
        for (int i = 0; i < S.N; i++) w[i] = (i % 7 == 0 && i < 21) ? 4.0 * sp * sp : 0.01 * sp * sp;
    }
    s_vdiagram v[2];
    for (int mo = 0; mo < 2; mo++)
        v[mo] = vdiagram_from_seeds(&(s_vor3d_opts){ .randd01 = rnd, .tol_dup = 1e-12,
                                                     .diagram_merge_stray_components = mo }, &D, &S, w, NULL);
    int ok = vdiagram_is_valid(&v[0]) && vdiagram_is_valid(&v[1]) && v[0].seeds.N == v[1].seeds.N;
    int n_stray = 0, n_unres = 0, n_bad = 0, n_split = 0;
    double min_margin = INFINITY;
    if (ok) {
        int N = v[0].seeds.N, Nn = 0;
        int *off = malloc(sizeof(int) * (size_t)(N + 1));
        for (int i = 0; i < N; i++) { off[i] = Nn; Nn += v[0].vcells[i].N_surface; }
        off[N] = Nn;
        double *W = calloc((size_t)Nn * (size_t)Nn, sizeof(double)), *vol = malloc(sizeof(double) * (size_t)Nn);
        int *cell = malloc(sizeof(int) * (size_t)Nn), *label = malloc(sizeof(int) * (size_t)Nn);
        for (int i = 0; i < N; i++)
            for (int s = 0; s < v[0].vcells[i].N_surface; s++) {
                const s_vcell_surface *cs = &v[0].vcells[i].surface[s];
                int u = off[i] + s;
                cell[u] = i;
                vol[u] = v[0].vcells[i].N_surface == 1 ? v[0].vcells[i].volume : volume_trimesh(&cs->mesh);
                label[u] = v[0].vcells[i].N_surface == 1 || in_surface(cs, seed_point(&v[0], i)) ? i : -1;
                n_stray += label[u] < 0;
                for (int k = 0; k < cs->mesh.Nf; k++) {
                    int j = cs->nbr[k];
                    if (j < 0) continue;
                    s_point f[3], g;
                    tri(cs, k, f);
                    for (int a = 0; a < 3; a++) g.coords[a] = (f[0].coords[a] + f[1].coords[a] + f[2].coords[a]) / 3;
                    int best = -1;
                    double bb = -INFINITY;
                    for (int d = 0; d < v[0].vcells[j].N_surface; d++) {
                        const s_vcell_surface *ds = &v[0].vcells[j].surface[d];
                        for (int q = 0; q < ds->mesh.Nf; q++) {
                            if (ds->nbr[q] != i) continue;
                            s_point h[3];
                            tri(ds, q, h);
                            double b = bary_min(h, g);
                            if (b > bb) { bb = b; best = d; }
                        }
                    }
                    if (best < 0 || bb < -1e-6) { n_unres++; continue; }
                    double a = area_triangle(f);
                    int x = off[j] + best;
                    W[(size_t)u * Nn + x] += a; W[(size_t)x * Nn + u] += a;
                }
            }
        /* flood: largest weight first, ties to the lower owner, then the lower node */
        for (;;) {
            int bu = -1, bv = -1;
            double bw = 0;
            for (int u = 0; u < Nn; u++) {
                if (label[u] < 0) continue;
                for (int x = 0; x < Nn; x++) {
                    double wt = W[(size_t)u * Nn + x];
                    if (label[x] >= 0 || wt <= 0) continue;
                    if (wt > bw || (wt == bw && (label[u] < label[bu] || (label[u] == label[bu] && x < bv))))
                        { bw = wt; bu = u; bv = x; }
                }
            }
            if (bu < 0) break;
            for (int u = 0; u < Nn; u++)        /* best competing owner for bv */
                if (label[u] >= 0 && label[u] != label[bu] && W[(size_t)u * Nn + bv] > 0)
                    min_margin = fmin(min_margin, (bw - W[(size_t)u * Nn + bv]) / bw);
            label[bv] = label[bu];
        }
        for (int i = 0; i < N; i++) {       /* merged: one closed surface, never facing itself */
            const s_vcell *c = &v[1].vcells[i];
            int self = 0;
            for (int s = 0; s < c->N_surface; s++)
                for (int t = 0; t < c->surface[s].mesh.Nf; t++) self += c->surface[s].nbr[t] == i;
            n_split += c->N_surface > 1 || self > 0;
        }
        double *expect = calloc((size_t)N, sizeof(double));
        for (int u = 0; u < Nn; u++) expect[label[u] >= 0 ? label[u] : cell[u]] += vol[u];
        for (int i = 0; i < N; i++)
            if (fabs(v[1].vcells[i].volume - expect[i]) > 1e-9 * fmax(fabs(expect[i]), 1e-12)) n_bad++;
        free(off); free(W); free(vol); free(cell); free(label); free(expect);
    }
    ok = ok && n_stray > 0 && n_unres == 0 && n_bad == 0 && n_split == 0;
    printf("%s grid%d %c: strays %d, unresolved triangles %d, wrong volume %d, split or self-facing %d, "
           "min weight margin %.2g  %s\n", mesh, G, weighted ? 'w' : 'u', n_stray, n_unres, n_bad, n_split,
           min_margin, ok ? "ok" : "FAIL");
    free_vdiagram(&v[0]); free_vdiagram(&v[1]);
    free_vor3d_domain(&D);
    free(S.p); free(w);
    return !ok;
}

int main(void)
{
    int n_fail = 0;
    n_fail += run("example/meshes/ushape.obj", 5, false);
    n_fail += run("example/meshes/ushape.obj", 5, true);
    n_fail += run("example/meshes/trefoil.obj", 5, false);
    return n_fail != 0;
}
