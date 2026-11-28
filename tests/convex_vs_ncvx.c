/* Cross-validation of the two clip kernels behind vor3d_diagram.
 *
 * The same CONVEX closed mesh is turned into two domains:
 *   - vor3d_domain_from_trimesh -> detected convex -> convex kernel
 *     (clip_convex_hull, no CDT);
 *   - a hand-built non-convex domain over the same mesh (interior CDT,
 *     is_convex = false) -> forces the CDT kernel (clip_domain).
 * Both diagrams are built from identical seeds/weights and compared:
 *   - same kept-seed map (out_kept_idx) and seed count;
 *   - identical combinatorial adjacency (both come from the same seed DT);
 *   - per-cell volume agreement |v_cvx - v_ncvx| <= 1e-9 * domain volume;
 *   - volume conservation on both routes (|vol_rel_err| <= 1e-9);
 *   - every non-empty convex cell has a surface whose volume matches the cell.
 * Cases: unweighted / weighted, seeds inside / partly outside the domain,
 * weighted with heavily dominating seeds (empty + power-redundant cells),
 * and tiny seed counts (1-4, incl. coplanar).
 * Also checks vor3d_domain_contains against the winding number.
 *
 * Built and run by CTest (tests/CMakeLists.txt). Exit 0 = all pass. */

#include "vor3d.h"
#include "dt.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static const double TOL = 1e-12;
static int n_fail = 0, n_checks = 0;
#define CHECK(cond, ...) do { n_checks++; if (!(cond)) { n_fail++;                \
        fprintf(stderr, "FAIL: " __VA_ARGS__); fprintf(stderr, "\n"); } } while (0)

/* pinned LCG */
static unsigned long long rs = 0x9E3779B97F4A7C15ULL;
static double u01(void)
{
    rs = rs * 6364136223846793005ULL + 1442695040888963407ULL;
    return (double)(rs >> 11) / 9007199254740992.0;
}

/* Non-convex-kernel domain over a (convex) mesh: same fields the library's
 * non-convex builder fills, with is_convex forced false. */
static s_vor3d_domain forced_ncvx_domain(const s_trimesh *mesh)
{
    s_vor3d_domain d = {0};
    d.is_convex = false;
    d.surface   = copy_trimesh(mesh);
    s_vor3d_domain hull = vor3d_domain_from_points(&mesh->points);
    d.convh            = hull.convh;              /* take the hull fields only */
    d.convh_vertex_avg = hull.convh_vertex_avg;
    d.bbox_min         = hull.bbox_min;
    d.bbox_max         = hull.bbox_max;
    free_trimesh(&hull.surface);
    d.cdt       = malloc(sizeof *d.cdt);
    *d.cdt      = tetrahedralize_interior_trimesh(mesh, TOL);
    d.cdt_has_exterior = false;
    for (s_ncell *nc = d.cdt->head; nc; nc = nc->next) {
        if (!nc->interior) continue;
        s_point v[4];
        extract_vertices_ncell(d.cdt, nc, v);
        d.volume += fabs(signed_volume_tetra(v));
    }
    return d;
}

static int cmp_int(const void *a, const void *b)
{ int x = *(const int *)a, y = *(const int *)b; return (x > y) - (x < y); }

/* Adjacency of cell i as a sorted list (CSR order is not guaranteed equal). */
static int sorted_nbrs(const s_vdiagram *vd, int i, int *out)
{
    int n = vd->adj_offset[i+1] - vd->adj_offset[i];
    if (n == 0) return 0;   /* adj_neighbor may be NULL when no cell has neighbours */
    memcpy(out, vd->adj_neighbor + vd->adj_offset[i], sizeof(int) * (size_t)n);
    qsort(out, (size_t)n, sizeof(int), cmp_int);
    return n;
}

static void compare(const char *tag, const s_vor3d_domain *dc, const s_vor3d_domain *dn,
                    const s_points *seeds, const double *w)
{
    int N = seeds->N;
    int *kc = malloc(sizeof(int) * (size_t)N), *kn = malloc(sizeof(int) * (size_t)N);
    s_vdiagram vc = vor3d_diagram(seeds, w, dc, &(s_vor3d_opts){ .tol_dup = TOL }, kc, true, false);
    s_vdiagram vn = vor3d_diagram(seeds, w, dn, &(s_vor3d_opts){ .tol_dup = TOL }, kn, false, false);

    CHECK(vdiagram_is_valid(&vc), "%s: convex route failed", tag);
    CHECK(vdiagram_is_valid(&vn), "%s: ncvx route failed", tag);
    if (!vdiagram_is_valid(&vc) || !vdiagram_is_valid(&vn)) goto out;

    CHECK(vc.is_convex && !vn.is_convex, "%s: wrong kernel flags", tag);
    CHECK(vc.seeds.N == vn.seeds.N, "%s: kept %d vs %d", tag, vc.seeds.N, vn.seeds.N);
    int kmis = 0;
    for (int i = 0; i < N; i++) if (kc[i] != kn[i]) kmis++;
    CHECK(kmis == 0, "%s: out_kept_idx differs at %d seeds", tag, kmis);
    if (vc.seeds.N != vn.seeds.N) goto out;

    double V = dc->volume;
    CHECK(fabs(vc.vol_rel_err) <= 1e-9, "%s: convex vol_rel_err %.3e", tag, vc.vol_rel_err);
    CHECK(fabs(vn.vol_rel_err) <= 1e-9, "%s: ncvx vol_rel_err %.3e", tag, vn.vol_rel_err);

    int M = vc.seeds.N, n_empty = 0, vbad = 0, abad = 0, sbad = 0;
    double worst = 0;
    int *a = malloc(sizeof(int) * (size_t)(M + 1));   /* degree <= M-1 */
    int *b = malloc(sizeof(int) * (size_t)(M + 1));
    for (int i = 0; i < M; i++) {
        double d = fabs(vc.vcells[i].volume - vn.vcells[i].volume);
        if (d > worst) worst = d;
        if (d > 1e-9 * V) vbad++;
        if (vc.vcells[i].N_pieces == 0) n_empty++;

        int na = vc.adj_offset[i+1] - vc.adj_offset[i];
        int nb = vn.adj_offset[i+1] - vn.adj_offset[i];
        if (na != nb) { abad++; }
        else {
            sorted_nbrs(&vc, i, a); sorted_nbrs(&vn, i, b);
            if (memcmp(a, b, sizeof(int) * (size_t)na) != 0) abad++;
        }

        if (vc.vcells[i].N_pieces > 0) {
            if (vc.vcells[i].N_surface != 1) sbad++;
            else {
                double sv = volume_trimesh(&vc.vcells[i].surface[0]);
                if (fabs(sv - vc.vcells[i].volume) > 1e-9 * V) sbad++;
            }
        }
    }
    free(a); free(b);
    CHECK(vbad == 0, "%s: %d cells disagree in volume (worst %.3e, V=%g)", tag, vbad, worst, V);
    CHECK(abad == 0, "%s: %d cells disagree in adjacency", tag, abad);
    CHECK(sbad == 0, "%s: %d convex cells with missing/wrong surface", tag, sbad);
    int n_drop = 0;
    for (int i = 0; i < N; i++) if (kc[i] < 0) n_drop++;
    printf("  %-34s N=%4d kept=%4d dropped=%3d empty=%3d worst|dv|=%.1e rel_err cvx=%+.1e ncvx=%+.1e\n",
           tag, N, M, n_drop, n_empty, worst, vc.vol_rel_err, vn.vol_rel_err);
out:
    free_vdiagram(&vc); free_vdiagram(&vn);
    free(kc); free(kn);
}

/* N seeds uniform in the domain's bbox scaled by `grow` about its centre
 * (grow > 1 puts some seeds outside the domain). */
static s_points random_seeds(const s_vor3d_domain *d, int N, double grow)
{
    s_point mn = d->bbox_min, mx = d->bbox_max;
    s_points s = { N, malloc(sizeof(s_point) * (size_t)N) };
    for (int i = 0; i < N; i++)
        for (int k = 0; k < 3; k++) {
            double c = 0.5 * (mn.coords[k] + mx.coords[k]), h = 0.5 * (mx.coords[k] - mn.coords[k]);
            s.p[i].coords[k] = c + grow * h * (2 * u01() - 1);
        }
    return s;
}

static void run_domain(const char *name, const s_trimesh *mesh)
{
    printf("=== %s (Nf=%d)\n", name, mesh->Nf);
    s_vor3d_domain dc = vor3d_domain_from_trimesh(mesh, &(s_vor3d_opts){ .tol_dup = TOL }, 0);
    s_vor3d_domain dn = forced_ncvx_domain(mesh);
    CHECK(vor3d_domain_is_valid(&dc) && dc.is_convex, "%s: not detected convex", name);
    CHECK(vor3d_domain_is_valid(&dn), "%s: forced ncvx domain invalid", name);
    if (!vor3d_domain_is_valid(&dc) || !vor3d_domain_is_valid(&dn)) goto out;
    CHECK(fabs(dc.volume - dn.volume) <= 1e-12 * dc.volume,
          "%s: domain volumes differ %.17g vs %.17g", name, dc.volume, dn.volume);
    double scale = 0;   /* squared bbox diagonal: weights are in length^2 */
    for (int k = 0; k < 3; k++) {
        double e = dc.bbox_max.coords[k] - dc.bbox_min.coords[k];
        scale += e * e;
    }

    char tag[96];
    for (int trial = 0; trial < 5; trial++) {
        int N = 300;
        s_points s = random_seeds(&dc, N, 0.95);
        snprintf(tag, sizeof tag, "unweighted inside #%d", trial);
        compare(tag, &dc, &dn, &s, NULL);
        free_points(&s);

        s = random_seeds(&dc, N, 1.4);
        snprintf(tag, sizeof tag, "unweighted +outside #%d", trial);
        compare(tag, &dc, &dn, &s, NULL);

        double *w = malloc(sizeof(double) * (size_t)N);
        for (int i = 0; i < N; i++) w[i] = 1e-3 * scale * u01();
        snprintf(tag, sizeof tag, "weighted +outside #%d", trial);
        compare(tag, &dc, &dn, &s, w);

        for (int i = 0; i < N; i += 37) w[i] = 0.05 * scale;   /* dominators */
        snprintf(tag, sizeof tag, "weighted dominators #%d", trial);
        compare(tag, &dc, &dn, &s, w);
        free(w); free_points(&s);
    }

    for (int N = 1; N <= 4; N++) {
        s_points s = random_seeds(&dc, N, 0.9);
        snprintf(tag, sizeof tag, "tiny N=%d", N);
        compare(tag, &dc, &dn, &s, NULL);
        free_points(&s);
    }
    {   /* 4 coplanar seeds */
        s_points s = random_seeds(&dc, 4, 0.9);
        for (int i = 0; i < 4; i++) s.p[i].z = 0.5 * (dc.bbox_min.z + dc.bbox_max.z);
        compare("coplanar N=4", &dc, &dn, &s, NULL);
        free_points(&s);
    }

    {   /* containment vs winding number */
        int dis = 0, tot = 5000;
        s_points q = random_seeds(&dc, tot, 1.3);
        for (int i = 0; i < tot; i++)
            if (vor3d_domain_contains(&dc, q.p[i], 0) !=
                (point_in_trimesh_winding(mesh, q.p[i]) == 1)) dis++;
        CHECK(dis == 0, "%s: contains disagrees with winding at %d / %d points", name, dis, tot);
        free_points(&q);
    }
out:
    free_vor3d_domain(&dc); free_vor3d_domain(&dn);
}

int main(void)
{
    /* unit cube, 12 triangles */
    s_point c[8];
    for (int i = 0; i < 8; i++) c[i] = (s_point){{{ i & 1, (i >> 1) & 1, (i >> 2) & 1 }}};
    int f[36] = { 0,1,3, 0,3,2,  4,5,7, 4,7,6,  0,1,5, 0,5,4,
                  2,3,7, 2,7,6,  0,2,6, 0,6,4,  1,3,7, 1,7,5 };
    s_trimesh cube = trimesh_from_arrays(c, 8, f, 12);
    run_domain("cube", &cube);
    free_trimesh(&cube);

    /* faceted sphere: hull surface of lat/long points */
    int nT = 10, nP = 16, n = 0;
    s_point *sp = malloc(sizeof(s_point) * (size_t)(2 + nP * (nT - 1)));
    for (int i = 0; i <= nT; i++) {
        double th = M_PI * i / nT;
        if (i == 0 || i == nT) { sp[n++] = (s_point){{{ 0, 0, 1.5 * cos(th) }}}; continue; }
        for (int j = 0; j < nP; j++) {
            double ph = 2 * M_PI * j / nP;
            sp[n++] = (s_point){{{ 1.5*sin(th)*cos(ph), 1.5*sin(th)*sin(ph), 1.5*cos(th) }}};
        }
    }
    s_points pts = { n, sp };
    s_vor3d_domain hull = vor3d_domain_from_points(&pts);
    run_domain("sphere", &hull.surface);
    free_vor3d_domain(&hull);
    free(sp);

    printf("%s: %d / %d checks failed\n", n_fail ? "FAIL" : "ALL PASS", n_fail, n_checks);
    return n_fail ? 1 : 0;
}
