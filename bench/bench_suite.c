/* Performance baseline harness for the whole library (MEDAX_SPEEDUP_PLAN.md
 * refactor).  Times every pipeline with deterministic inputs so speed-ups can
 * be measured after each optimization step.  Run via bench/bench.sh <label>.
 *
 * Benchmarks:
 *   winding_10k    : 10k inside/outside queries on the mesh (Fix 1 target)
 *   dt_20k/dt_100k : unweighted incremental DT of random points (Fix 2 target)
 *   rt_20k         : weighted (regular) DT of random balls
 *   dt_100k_rng / vor_box_2k_rng : same with a walk RNG (indirect-call cost)
 *   vor_box_2k     : convex Voronoi (vor3d_diagram, convex domain) of 2k seeds in a cube
 *   cdt_mesh       : exact CDT (tetrahedralize_interior_trimesh) of the mesh
 *   medax_mesh     : medax_from_trimesh on the mesh (MEDAX_PROFILE=1 for stages)
 *   ncvx_mesh_50   : nonconvex Voronoi, 50 seeds in the mesh (domain prebuilt)
 *   volsph_1k      : volume_union_spheres of 1000 random balls
 *
 * Usage: bench_suite <mesh.obj> [filter-substring]
 * Output: one "BENCH <name> <seconds> <detail>" line per benchmark on stdout.
 * Deterministic: srand(BENCH_SEED) before every benchmark.  bench/bench.sh
 * passes example/meshes/trefoil.obj.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include "vor3d.h"
#include "dt.h"
#include "medax.h"
#include "volsph.h"
#include "trimesh.h"
#include "points.h"
#include "dynarray.h"
#include "random.h"
static double rnd01(void *c) { return random_uniform_double(c); }

#define BENCH_SEED 12345
static const double TOL = 1e-12;

static double wall(void)
{
    struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t);
    return (double)t.tv_sec + 1e-9 * (double)t.tv_nsec;
}

static double cb_randd01(void *ctx) { (void)ctx; return (double)rand() / RAND_MAX; }

static double rnd(double lo, double hi)
{ return lo + (hi - lo) * ((double)rand() / RAND_MAX); }

static s_points random_points_cube(int N, double lo, double hi)
{
    s_points out = { .N = N, .p = malloc((size_t)N * sizeof(s_point)) };
    for (int i = 0; i < N; i++)
        out.p[i] = (s_point){ .x = rnd(lo, hi), .y = rnd(lo, hi), .z = rnd(lo, hi) };
    return out;
}

static void report(const char *name, double secs, const char *detail)
{ printf("BENCH %-14s %10.3f s   %s\n", name, secs, detail ? detail : ""); fflush(stdout); }

static int want(const char *filter, const char *name)
{ return !filter || strstr(name, filter) != NULL; }

/* ---- individual benchmarks ---------------------------------------------- */

static void bench_winding(const s_trimesh *mesh)
{
    srand(BENCH_SEED);
    s_point lo = mesh->points.p[0], hi = mesh->points.p[0];
    for (int i = 1; i < mesh->points.N; i++) {
        s_point p = mesh->points.p[i];
        if (p.x < lo.x) lo.x = p.x;  if (p.x > hi.x) hi.x = p.x;
        if (p.y < lo.y) lo.y = p.y;  if (p.y > hi.y) hi.y = p.y;
        if (p.z < lo.z) lo.z = p.z;  if (p.z > hi.z) hi.z = p.z;
    }
    const int NQ = 10000;
    s_point *q = malloc((size_t)NQ * sizeof(s_point));
    for (int i = 0; i < NQ; i++)
        q[i] = (s_point){ .x = rnd(lo.x, hi.x), .y = rnd(lo.y, hi.y), .z = rnd(lo.z, hi.z) };

    double t0 = wall();
    int inside = 0;
    for (int i = 0; i < NQ; i++) inside += point_in_trimesh_winding(mesh, q[i]);
    double dt = wall() - t0;

    char d[128]; snprintf(d, sizeof d, "%.1f us/query, %d/%d inside", 1e6 * dt / NQ, inside, NQ);
    report("winding_10k", dt, d);
    free(q);
}

static void bench_dt(const char *name, int N, int weighted)
{
    srand(BENCH_SEED);
    s_points pts = random_points_cube(N, 0.0, 1.0);
    if (strstr(name, "morton")) {          /* pre-sorted insertion order */
        int *perm = malloc((size_t)N * sizeof(int));
        s_point *sorted = malloc((size_t)N * sizeof(s_point));
        points_morton_permutation(&pts, perm);
        for (int i = 0; i < N; i++) sorted[i] = pts.p[perm[i]];
        free(pts.p); pts.p = sorted; free(perm);
    }
    double *w = NULL;
    if (weighted) {
        w = malloc((size_t)N * sizeof(double));
        for (int i = 0; i < N; i++) { double r = rnd(0.001, 0.01); w[i] = r * r; }
    }

    s_random_context rc = random_initialize(BENCH_SEED);
    bool rng = strstr(name, "rng") != NULL;
    double t0 = wall();
    s_dt_builder b = dt_builder_begin(&pts, w, TOL, NULL, NULL, rng ? rnd01 : NULL, &rc);
    int Nreal = 0;
    s_scplx dt = dt_builder_end(&b, false, &Nreal, NULL, 0);
    double el = wall() - t0;

    char d[128];
    snprintf(d, sizeof d, "%.1f us/pt, %d tets, Nreal=%d", 1e6 * el / N, dt.N_ncells, Nreal);
    report(name, el, d);
    free_complex(&dt);
    free_points(&pts);
    free(w);
}

static void bench_vor_box(const char *name)
{
    srand(BENCH_SEED);
    const int N = 2000;
    s_point corners[8];
    for (int k = 0; k < 8; k++)
        corners[k] = (s_point){ .x = (k&1) ? 1.0 : 0.0,
                                .y = (k&2) ? 1.0 : 0.0,
                                .z = (k&4) ? 1.0 : 0.0 };
    s_points cpts = { .N = 8, .p = corners };
    s_vor3d_domain dom = vor3d_domain_from_points(&cpts);
    s_points seeds = random_points_cube(N, 0.05, 0.95);   /* all strictly inside */
    s_random_context rc = random_initialize(BENCH_SEED);
    bool rng = strstr(name, "rng") != NULL;
    double t0 = wall();
    s_vdiagram vd = vor3d_diagram(&seeds, NULL, &dom, &(s_vor3d_opts){ .tol_dup = TOL, .randd01 = rng ? rnd01 : NULL, .rctx = &rc }, NULL,
                                  false, false);
    double el = wall() - t0;

    char d[128];
    snprintf(d, sizeof d, "%d cells, %.2f ms/cell", vd.seeds.N, 1e3 * el / (vd.seeds.N > 0 ? vd.seeds.N : 1));
    report(name, el, d);
    free_vdiagram(&vd);
    free_points(&seeds);
    free_vor3d_domain(&dom);
}

static void bench_cdt(const s_trimesh *mesh)
{
    srand(BENCH_SEED);
    s_trimesh copy = copy_trimesh(mesh);   /* CDT mutates the working mesh */
    double t0 = wall();
    s_scplx cdt = tetrahedralize_interior_trimesh(&copy, TOL);
    double el = wall() - t0;

    char d[128];
    snprintf(d, sizeof d, "%d tets, %d pts (in: Nv=%d Nf=%d)",
             cdt.N_ncells, cdt.points.N, mesh->points.N, mesh->Nf);
    report("cdt_mesh", el, d);
    free_complex(&cdt);
    free_trimesh(&copy);
}

static void bench_medax(const s_trimesh *mesh, double r_rel)
{
    srand(BENCH_SEED);
    s_point lo = mesh->points.p[0], hi = mesh->points.p[0];
    for (int i = 1; i < mesh->points.N; i++) {
        s_point p = mesh->points.p[i];
        if (p.x < lo.x) lo.x = p.x;  if (p.x > hi.x) hi.x = p.x;
        if (p.y < lo.y) lo.y = p.y;  if (p.y > hi.y) hi.y = p.y;
        if (p.z < lo.z) lo.z = p.z;  if (p.z > hi.z) hi.z = p.z;
    }
    double diag = sqrt((hi.x-lo.x)*(hi.x-lo.x) + (hi.y-lo.y)*(hi.y-lo.y)
                       + (hi.z-lo.z)*(hi.z-lo.z));

    double t0 = wall();
    s_medax ma = medax_from_trimesh(mesh, r_rel * diag,
                                    0, 0, &(s_vor3d_opts){ .tol_dup = TOL, .randd01 = cb_randd01 }, true);
    double el = wall() - t0;

    char d[128];
    snprintf(d, sizeof d, "r_rel=%g, %d medial pts", r_rel, ma.verts.N);
    report("medax_mesh", el, d);
    free_medax(&ma);
}

static void bench_ncvx(const s_trimesh *mesh)
{
    srand(BENCH_SEED);
    /* Domain build == CDT (+copies); timed separately so the clip is isolated. */
    double t0 = wall();
    s_vor3d_domain domain = vor3d_domain_from_trimesh(mesh, &(s_vor3d_opts){ .tol_dup = TOL }, 0);
    double el_dom = wall() - t0;
    if (!vor3d_domain_is_valid(&domain)) {
        report("ncvx_domain", el_dom, "FAILED");
        return;
    }
    report("ncvx_domain", el_dom, "(CDT + hull + copies)");

    /* 50 seeds inside the mesh, rejection-sampled from the bbox. */
    s_point lo = domain.bbox_min, hi = domain.bbox_max;
    const int NS = 50;
    s_point *sp = malloc((size_t)NS * sizeof(s_point));
    int n = 0;
    while (n < NS) {
        s_point p = { .x = rnd(lo.x, hi.x), .y = rnd(lo.y, hi.y), .z = rnd(lo.z, hi.z) };
        if (point_in_trimesh_winding(&domain.surface, p)) sp[n++] = p;
    }
    s_points seeds = { .N = NS, .p = sp };
    t0 = wall();
    s_vdiagram vd = vor3d_diagram(&seeds, NULL, &domain, &(s_vor3d_opts){ .tol_dup = TOL }, NULL, true, false);
    double el = wall() - t0;

    char d[128];
    snprintf(d, sizeof d, "%d seeds, %.2f ms/cell", NS, 1e3 * el / NS);
    report("ncvx_mesh_50", el, d);
    free_vdiagram(&vd);
    free(sp);
    free_vor3d_domain(&domain);
}

static void bench_volsph(void)
{
    srand(BENCH_SEED);
    const int N = 1000;
    s_points centers = random_points_cube(N, 0.0, 1.0);
    double *radii = malloc((size_t)N * sizeof(double));
    for (int i = 0; i < N; i++) radii[i] = rnd(0.05, 0.15);

    double t0 = wall();
    double vol = volume_union_spheres(&centers, radii, &(s_vor3d_opts){ .tol_dup = TOL }, NULL);
    double el = wall() - t0;

    char d[128]; snprintf(d, sizeof d, "vol=%.6f", vol);
    report("volsph_1k", el, d);
    free(radii);
    free_points(&centers);
}

/* ------------------------------------------------------------------------- */

int main(int argc, char **argv)
{
    if (argc < 2) {
        fprintf(stderr, "usage: %s <mesh.obj> [filter-substring]\n", argv[0]);
        return 1;
    }
    const char *filter = (argc > 2) ? argv[2] : NULL;

    s_trimesh mesh = trimesh_from_obj(argv[1]);
    if (!trimesh_is_valid(&mesh)) {
        fprintf(stderr, "could not load mesh %s\n", argv[1]);
        return 1;
    }
    printf("# mesh: %s  Nv=%d Nf=%d\n", argv[1], mesh.points.N, mesh.Nf);

    if (want(filter, "winding_10k")) bench_winding(&mesh);
    if (want(filter, "dt_20k"))      bench_dt("dt_20k", 20000, 0);
    if (want(filter, "dt_100k"))     bench_dt("dt_100k", 100000, 0);
    if (want(filter, "dt_100k_morton")) bench_dt("dt_100k_morton", 100000, 0);
    if (want(filter, "rt_20k"))      bench_dt("rt_20k", 20000, 1);
    if (want(filter, "dt_100k_rng")) bench_dt("dt_100k_rng", 100000, 0);
    if (want(filter, "vor_box_2k"))  bench_vor_box("vor_box_2k");
    if (want(filter, "vor_box_2k_rng")) bench_vor_box("vor_box_2k_rng");
    if (want(filter, "cdt_mesh"))    bench_cdt(&mesh);
    if (want(filter, "medax_mesh"))  bench_medax(&mesh, 0.01);
    if (want(filter, "ncvx_mesh"))   bench_ncvx(&mesh);
    if (want(filter, "volsph_1k"))   bench_volsph();

    free_trimesh(&mesh);
    return 0;
}
