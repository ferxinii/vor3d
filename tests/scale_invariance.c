/* Scale invariance.
 *
 * Every scene is built at scales s = 2^-20, 2^-10, 1, 2^10, 2^20 and compared
 * against s = 1.  Power-of-two scales are exact in floating point, so every
 * exact predicate sees exactly the same decisions at every scale: any
 * difference comes from an absolute epsilon / tolerance somewhere.
 *   - combinatorics (counts, index arrays, adjacency, kept_idx) must be identical;
 *   - a quantity of length dimension k (volume k=3, alpha k=2, ...) must satisfy
 *     |q(s)/s^k - q(1)| <= 1e-9 * mag  (mag = size of that quantity at s = 1).
 * Tolerances the caller sets are distances, so they are passed as TOL*s.
 *
 * Translation: the box and trefoil diagrams are also built at s = 2^-10 shifted
 * by dy = 4096 and compared against dy = 0 (same combinatorics, volumes within
 * 1e-7). Their inputs are snapped to a dyadic grid so the shift is exact. The
 * trefoil skips piece / surface counts: the CDT's Steiner points are rounded
 * floats, so its tets may differ after the shift (cell volumes may not). Float vertex solves must work relative to a nearby point: an absolute
 * |t|^2 - |s|^2 form loses eps*|x|^2 and fails this by orders of magnitude.
 *
 * Scenes: convex box diagram (unweighted + weighted), non-convex trefoil diagram,
 * CDT of a closed mesh, delaunay_3d (unweighted + weighted), alpha shape (auto
 * alpha) + alpha complex, medial axis (vertices only, and scattered samples),
 * volume of unions of balls.
 *
 * Built and run by CTest (tests/CMakeLists.txt).
 * Exit 0 = all scales agree. */

#include "vor3d.h"
#include "delaunay.h"
#include "alpha.h"
#include "medax.h"
#include "volsph.h"
#include "dynarray.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

/* ---- API adapters: the only place that changes with the public signatures --- */
static const double TOL     = 1e-12;   /* a distance at s = 1: passed as TOL*s */

static s_trimesh load_obj(const char *path) { return trimesh_from_obj(path); }
static s_trimesh mesh_from_arrays(const s_point *p, int Np, const int *f, int Nf)
{ return trimesh_from_arrays(p, Np, f, Nf); }
static s_vor3d_domain dom_points(const s_points *p, double s)
{ (void)s; return vor3d_domain_from_points(p); }
static s_vor3d_domain dom_mesh(const s_trimesh *m, double s)
{ return vor3d_domain_from_trimesh(&(s_vor3d_opts){ .tol_dup = TOL * s }, m); }
static s_vdiagram diagram(const s_points *seeds, const double *w,
                          const s_vor3d_domain *d, double s, int *kept)
{ return vdiagram_from_seeds(&(s_vor3d_opts){ .tol_dup = TOL * s }, d, seeds, w, kept); }
static s_tetmesh cdt(const s_trimesh *m, double s)
{ return tetrahedralize_trimesh(&(s_vor3d_opts){ .tol_dup = TOL * s }, m); }
static s_tetmesh dt(const s_points *p, const double *w, double s, int *kept)
{ return delaunay_3d(&(s_vor3d_opts){ .tol_dup = TOL * s }, p, w, kept); }
static s_alpha_shape ashape(const s_points *p, double alpha, double s, int *kept)
{ return alpha_shape_3d(&(s_vor3d_opts){ .tol_dup = TOL * s, .alpha_shape_return_tets = true }, p, NULL, alpha, kept); }
static s_alpha_complex acomplex(const s_points *p, double alpha, double s)
{ return alpha_complex_3d(&(s_vor3d_opts){ .tol_dup = TOL * s }, p, NULL, alpha, NULL); }
static s_medax medax(const s_trimesh *m, double r_sample, double (*rnd)(void *),
                     void *rctx, double s)
{ return medax_from_trimesh(&(s_vor3d_opts){ .tol_dup = TOL * s, .randd01 = rnd, .rctx = rctx, .medax_sample_spacing = r_sample, .medax_return_graph = true }, m); }
static double volsph(const s_points *c, const double *r, double s, double *contrib)
{
    double v = volume_union_spheres(&(s_vor3d_opts){ .tol_dup = TOL * s }, c, r, contrib);
    return v;
}
static double volsph3(const s_point c[3], const double r[3], double *contrib)
{ return volume_union_3_spheres(c[0], r[0], c[1], r[1], c[2], r[2], true, contrib); }
/* --------------------------------------------------------------------------- */

static uint64_t rng_state;
static void   rseed(uint64_t s) { rng_state = s * 0x9E3779B97F4A7C15ull + 1; }
static double rnd01(void) {
    rng_state ^= rng_state << 13; rng_state ^= rng_state >> 7; rng_state ^= rng_state << 17;
    return (double)(rng_state >> 11) * 0x1.0p-53;
}
static double rnd01_cb(void *c) { (void)c; return rnd01(); }
static double rnd(double a, double b) { return a + (b - a) * rnd01(); }

/* A digest: integers (exact) and dimension-reduced doubles (with a magnitude). */
typedef struct { int ni, nd, ci, cd; int *iv; double *dv, *mag; } s_digest;
static void push_i(s_digest *g, int v) {
    if (g->ni == g->ci) { g->ci = g->ci ? 2 * g->ci : 256; g->iv = realloc(g->iv, g->ci * sizeof(int)); }
    g->iv[g->ni++] = v;
}
static void push_iv(s_digest *g, const int *v, int n) { push_i(g, n); for (int i = 0; i < n; i++) push_i(g, v ? v[i] : -7); }
/* q has length dimension k at scale s; stored as q / s^k. */
static void push_d(s_digest *g, double q, int k, double s, double mag) {
    if (g->nd == g->cd) {
        g->cd = g->cd ? 2 * g->cd : 256;
        g->dv = realloc(g->dv, g->cd * sizeof(double)); g->mag = realloc(g->mag, g->cd * sizeof(double));
    }
    g->dv[g->nd] = q / pow(s, k); g->mag[g->nd] = mag; g->nd++;
}
static void free_digest(s_digest *g) { free(g->iv); free(g->dv); free(g->mag); memset(g, 0, sizeof *g); }

static int n_fail = 0, n_cmp = 0;
static void compare_tol(const char *scene, const char *lbl, const s_digest *ref,
                        const s_digest *g, double tol)
{
    n_cmp++;
    int bad = 0;
    if (ref->ni != g->ni) { printf("  FAIL %-14s %-6s int count %d vs %d\n", scene, lbl, g->ni, ref->ni); bad = 1; }
    else for (int i = 0; i < g->ni; i++) if (g->iv[i] != ref->iv[i]) {
        printf("  FAIL %-14s %-6s int[%d] = %d vs %d   context:", scene, lbl, i, g->iv[i], ref->iv[i]);
        for (int j = (i > 6 ? i - 6 : 0); j < i + 4 && j < g->ni; j++) printf(" %d/%d", g->iv[j], ref->iv[j]);
        printf("\n"); bad = 1; break;
    }
    double worst = 0;
    if (!bad && ref->nd != g->nd) { printf("  FAIL %-14s %-6s double count %d vs %d\n", scene, lbl, g->nd, ref->nd); bad = 1; }
    if (!bad) for (int i = 0; i < g->nd; i++) {
        double a = g->dv[i], b = ref->dv[i], m = ref->mag[i] > 0 ? ref->mag[i] : 1;
        double e = (isnan(a) && isnan(b)) ? 0 : fabs(a - b) / m;
        if (!(e <= worst)) worst = isnan(e) ? INFINITY : e;
    }
    if (!bad && worst > tol) { printf("  FAIL %-14s %-6s max rel deviation %.3g\n", scene, lbl, worst); bad = 1; }
    if (!bad) printf("  ok   %-14s %-6s (%d ints, %d doubles, max rel dev %.3g)\n", scene, lbl, g->ni, g->nd, worst);
    n_fail += bad;
}

static void compare(const char *scene, double s, const s_digest *ref, const s_digest *g)
{
    char lbl[16]; snprintf(lbl, sizeof lbl, "s=2^%d", (int)log2(s));
    compare_tol(scene, lbl, ref, g, 1e-9);
}

static s_points scaled_points(const s_point *p, int N, double s) {
    s_points out = { N, malloc((size_t)(N > 0 ? N : 1) * sizeof(s_point)) };
    for (int i = 0; i < N; i++) for (int k = 0; k < 3; k++) out.p[i].coords[k] = p[i].coords[k] * s;
    return out;
}
static s_trimesh scaled_mesh(const s_trimesh *m, double s) {
    s_points p = scaled_points(m->points.p, m->points.N, s);
    s_trimesh out = mesh_from_arrays(p.p, p.N, m->faces, m->Nf);
    free_points(&p);
    return out;
}

/* mesh_counts = 0 drops the piece / surface-mesh counts (they follow the CDT,
 * whose float Steiner points are not translation invariant). */
static void digest_diagram(s_digest *g, const s_vdiagram *vd, const int *kept, int Nin, double s,
                           double mag, int mesh_counts) {
    push_i(g, vdiagram_is_valid(vd));
    if (!vdiagram_is_valid(vd)) return;
    push_iv(g, kept, Nin);
    push_i(g, vd->seeds.N);
    push_iv(g, vd->adj_offset, vd->seeds.N + 1);
    push_iv(g, vd->adj_neighbor, vd->adj_offset[vd->seeds.N]);
    push_d(g, vd->domain_volume, 3, s, mag);
    push_d(g, vdiagram_vol_rel_err(vd), 0, s, 1);
    for (int i = 0; i < vd->seeds.N; i++) {
        const s_vcell *c = &vd->vcells[i];
        push_i(g, c->seed_id);
        if (mesh_counts) {
            push_i(g, c->N_pieces); push_i(g, c->N_surface);
            for (int j = 0; j < c->N_surface; j++) { push_i(g, c->surface[j].mesh.points.N); push_i(g, c->surface[j].mesh.Nf); }
        }
        push_d(g, c->volume, 3, s, mag);
    }
}
static void digest_tetmesh(s_digest *g, const s_tetmesh *t, double s, double mag) {
    push_i(g, tetmesh_is_valid(t));
    push_i(g, t->points.N);
    push_iv(g, t->tets, 4 * t->N_tets);
    push_iv(g, t->neighbors, 4 * t->N_tets);
    for (int i = 0; i < t->points.N; i++) for (int k = 0; k < 3; k++) push_d(g, t->points.p[i].coords[k], 1, s, mag);
}

/* ---- scenes: each fills a digest for scale s ---- */

/* Snap x to the grid s*2^-30: commutes with power-of-two scaling, and keeps
 * x + dy exact for |dy| <= 2^22 s, so a translated scene is an exact translate. */
static double snap(double x, double s) { return ldexp(nearbyint(ldexp(x / s, 30)), -30) * s; }

static void scene_box(s_digest *g, double s, int weighted, double dy) {
    s_point k[8]; for (int i = 0; i < 8; i++) k[i] = (s_point){{{ (i & 1) * s, (i >> 1 & 1) * s + dy, (i >> 2 & 1) * s }}};
    s_points kp = { 8, k };
    s_vor3d_domain d = dom_points(&kp, s);
    push_i(g, vor3d_domain_is_valid(&d));
    enum { N = 64 };
    s_point sd[N]; double w[N];
    rseed(11 + weighted);
    for (int i = 0; i < N; i++) {
        sd[i] = (s_point){{{ snap(rnd(.05, .95) * s, s), snap(rnd(.05, .95) * s, s) + dy,
                             snap(rnd(.05, .95) * s, s) }}};
        w[i] = rnd(0, 0.02) * s * s;
    }
    s_points sp = { N, sd }; int kept[N];
    s_vdiagram vd = diagram(&sp, weighted ? w : NULL, &d, s, kept);
    digest_diagram(g, &vd, kept, N, s, 1.0, 1);
    free_vdiagram(&vd); free_vor3d_domain(&d);
}

static s_trimesh g_trefoil, g_torus, g_cross;
static double bbox_diag(const s_trimesh *m, s_point *lo, s_point *hi) {
    *lo = *hi = m->points.p[0];
    for (int i = 1; i < m->points.N; i++) for (int k = 0; k < 3; k++) {
        lo->coords[k] = fmin(lo->coords[k], m->points.p[i].coords[k]);
        hi->coords[k] = fmax(hi->coords[k], m->points.p[i].coords[k]);
    }
    return sqrt(pow(hi->x - lo->x, 2) + pow(hi->y - lo->y, 2) + pow(hi->z - lo->z, 2));
}

static void scene_trefoil(s_digest *g, double s, double dy, int mesh_counts) {
    s_points mp = scaled_points(g_trefoil.points.p, g_trefoil.points.N, s);
    for (int i = 0; i < mp.N; i++) {
        for (int k = 0; k < 3; k++) mp.p[i].coords[k] = snap(mp.p[i].coords[k], s);
        mp.p[i].y += dy;
    }
    s_trimesh m = mesh_from_arrays(mp.p, mp.N, g_trefoil.faces, g_trefoil.Nf);
    free_points(&mp);
    push_i(g, trimesh_is_valid(&m));
    s_vor3d_domain d = dom_mesh(&m, s);
    push_i(g, vor3d_domain_is_valid(&d));
    double mag = volume_trimesh(&g_trefoil);
    push_d(g, d.volume, 3, s, mag);
    s_point lo, hi; bbox_diag(&g_trefoil, &lo, &hi);
    enum { N = 30 };
    s_point sd[N];
    rseed(21);
    for (int i = 0; i < N; i++) for (int k = 0; k < 3; k++)
        sd[i].coords[k] = snap(rnd(lo.coords[k], hi.coords[k]) * s, s) + (k == 1 ? dy : 0);
    s_points sp = { N, sd }; int kept[N];
    s_vdiagram vd = diagram(&sp, NULL, &d, s, kept);
    digest_diagram(g, &vd, kept, N, s, mag, mesh_counts);
    free_vdiagram(&vd); free_vor3d_domain(&d); free_trimesh(&m);
}

static void scene_cdt(s_digest *g, double s) {
    s_point lo, hi; double diag = bbox_diag(&g_cross, &lo, &hi);
    s_trimesh m = scaled_mesh(&g_cross, s);
    s_tetmesh t = cdt(&m, s);
    digest_tetmesh(g, &t, s, diag);
    free_tetmesh(&t); free_trimesh(&m);
}

static void scene_dt(s_digest *g, double s, int weighted) {
    enum { N = 600 };
    s_point p[N]; double w[N];
    rseed(31 + weighted);
    for (int i = 0; i < N; i++) {
        p[i] = (s_point){{{ rnd(0, 1) * s, rnd(0, 1) * s, rnd(0, 1) * s }}};
        w[i] = rnd(0, 0.01) * s * s;
    }
    /* a few exact duplicates and a coplanar grid layer (degenerate input) */
    for (int i = 0; i < 10; i++) p[N - 1 - i] = p[i];
    for (int i = 0; i < 25; i++) p[100 + i] = (s_point){{{ (i % 5) * 0.25 * s, (i / 5) * 0.25 * s, 0.5 * s }}};
    s_points P = { N, p }; int kept[N];
    s_tetmesh t = dt(&P, weighted ? w : NULL, s, kept);
    push_iv(g, kept, N);
    digest_tetmesh(g, &t, s, 1.0);
    free_tetmesh(&t);
}

static s_points torus_cloud(int N, double s) {
    s_points P = { N, malloc(N * sizeof(s_point)) };
    rseed(41);
    for (int i = 0; i < N; ) {
        double x = rnd(-1.5, 1.5), y = rnd(-1.5, 1.5), z = rnd(-.5, .5);
        double q = sqrt(x * x + y * y) - 1.0;
        if (q * q + z * z > 0.25) continue;
        P.p[i++] = (s_point){{{ x * s, y * s, z * s }}};
    }
    return P;
}

static void scene_alpha(s_digest *g, double s) {
    enum { N = 800 };
    s_points P = torus_cloud(N, s); int kept[N];
    s_alpha_shape as = ashape(&P, NAN, s, kept);
    push_i(g, alpha_shape_is_valid(&as));
    if (alpha_shape_is_valid(&as)) {
        push_iv(g, kept, N);
        push_i(g, as.N_components); push_i(g, as.N_promoted); push_i(g, as.N_pts_dropped);
        push_i(g, as.surface.points.N); push_iv(g, as.surface.faces, 3 * as.surface.Nf);
        push_iv(g, as.tets.tets, 4 * as.tets.N_tets);
        push_d(g, as.alpha, 2, s, 0.1);
        push_d(g, as.volume, 3, s, 1.0);
        /* alpha complex at the auto alpha, and at 4x it */
        for (int k = 0; k < 2; k++) {
            s_alpha_complex ac = acomplex(&P, as.alpha * (k ? 4 : 1), s);
            push_i(g, alpha_complex_is_valid(&ac));
            push_iv(g, ac.tets, 4 * ac.N_tets);
            push_iv(g, ac.faces, 3 * ac.N_faces);
            push_iv(g, ac.edges, 2 * ac.N_edges);
            free_alpha_complex(&ac);
        }
    }
    free_alpha_shape(&as); free_points(&P);
}

static void scene_medax(s_digest *g, double s, int scatter) {
    s_point lo, hi; double diag = bbox_diag(&g_torus, &lo, &hi);
    s_trimesh m = scaled_mesh(&g_torus, s);
    rseed(51);
    s_medax ma = medax(&m, scatter ? 0.02 * diag * s : 0, scatter ? rnd01_cb : NULL, NULL, s);
    push_i(g, medax_is_valid(&ma));
    if (medax_is_valid(&ma)) {
        push_i(g, ma.verts.N);
        for (int i = 0; i < ma.verts.N; i++) {
            for (int k = 0; k < 3; k++) push_d(g, ma.verts.p[i].coords[k], 1, s, diag);
            push_d(g, ma.radius[i], 1, s, diag);
        }
        push_iv(g, ma.graph ? ma.graph->adj_off : NULL, ma.graph ? ma.graph->N + 1 : 0);
        push_iv(g, ma.graph ? ma.graph->adj : NULL, ma.graph ? ma.graph->adj_off[ma.graph->N] : 0);
    }
    free_medax(&ma); free_trimesh(&m);
}

static void scene_volsph(s_digest *g, double s) {
    int sizes[] = { 3, 8, 40 };
    for (int t = 0; t < 3; t++) {
        int N = sizes[t];
        s_point c[40]; double r[40], contrib[40];
        rseed(61 + t);
        for (int i = 0; i < N; i++) {
            c[i] = (s_point){{{ rnd(0, 1) * s, rnd(0, 1) * s, rnd(0, 1) * s }}};
            r[i] = rnd(0.2, 0.4) * s;
        }
        c[N - 1] = c[0];   /* one exact duplicate centre, smaller ball */
        r[N - 1] = 0.5 * r[0];
        s_points P = { N, c };
        double v = volsph(&P, r, s, contrib);
        push_d(g, v, 3, s, 1.0);
        for (int i = 0; i < N; i++) push_d(g, contrib[i], 3, s, 1.0);
        if (N == 3) {
            double c3[3];
            push_d(g, volsph3(c, r, c3), 3, s, 1.0);
            for (int i = 0; i < 3; i++) push_d(g, c3[i], 3, s, 1.0);
        }
    }
}

int main(void)
{
    g_trefoil = load_obj("example/meshes/trefoil.obj");
    g_torus = load_obj("example/meshes/torus_coarse.obj");
    g_cross = load_obj("example/meshes/cross.obj");
    if (!trimesh_is_valid(&g_trefoil) || !trimesh_is_valid(&g_torus) || !trimesh_is_valid(&g_cross)) {
        fprintf(stderr, "cannot load meshes (run from the repo root)\n");
        return 2;
    }
    const double scales[] = { 0x1p-20, 0x1p-10, 0x1p10, 0x1p20 };

#define RUN(name, call) do {                                              \
        s_digest ref = {0}; { double s = 1; s_digest *g = &ref; call; }   \
        for (int si = 0; si < 4; si++) {                                  \
            double s = scales[si]; s_digest cur = {0}, *g = &cur;         \
            call; compare(name, s, &ref, &cur); free_digest(&cur);        \
        }                                                                 \
        free_digest(&ref);                                                \
    } while (0)

    RUN("box",            scene_box(g, s, 0, 0));
    RUN("box_weighted",   scene_box(g, s, 1, 0));
    RUN("trefoil_ncvx",   scene_trefoil(g, s, 0, 1));
    RUN("cdt_cross",      scene_cdt(g, s));
    RUN("dt",             scene_dt(g, s, 0));
    RUN("dt_weighted",    scene_dt(g, s, 1));
    RUN("alpha",          scene_alpha(g, s));
    RUN("medax_verts",    scene_medax(g, s, 0));
    RUN("medax_scatter",  scene_medax(g, s, 1));
    RUN("volsph",         scene_volsph(g, s));

    /* translation: dy = 0 vs dy = 4096 at s = 2^-10 */
#define RUN_T(name, call) do {                                            \
        double s = 0x1p-10, dy; s_digest ref = {0}, cur = {0}, *g;        \
        dy = 0;    g = &ref; call;                                        \
        dy = 4096; g = &cur; call;                                        \
        compare_tol(name, "dy=4096", &ref, &cur, 1e-7);                   \
        free_digest(&ref); free_digest(&cur);                             \
    } while (0)
    RUN_T("box",          scene_box(g, s, 0, dy));
    RUN_T("box_weighted", scene_box(g, s, 1, dy));
    RUN_T("trefoil_ncvx", scene_trefoil(g, s, dy, 0));

    free_trimesh(&g_trefoil); free_trimesh(&g_torus); free_trimesh(&g_cross);
    printf("scale_invariance: %d/%d comparisons agree\n", n_cmp - n_fail, n_cmp);
    return n_fail ? 1 : 0;
}
