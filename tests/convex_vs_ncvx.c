/* Cross-validation of the two clip kernels behind vdiagram_from_seeds.
 *
 * The same CONVEX closed mesh is turned into two domains:
 *   - vor3d_domain_from_trimesh -> detected convex -> convex kernel
 *     (clip_convex_domain, no CDT);
 *   - a hand-built non-convex domain over the same mesh (interior CDT,
 *     is_convex = false) -> forces the CDT kernel (clip_cdt_domain).
 * Both diagrams are built from identical seeds/weights and compared:
 *   - same kept-seed map (out_kept_idx) and seed count;
 *   - identical combinatorial adjacency (both come from the same seed DT);
 *   - per-cell volume agreement |v_cvx - v_ncvx| <= 1e-9 * domain volume;
 *   - volume conservation on both routes (|vol_rel_err| <= 1e-9);
 *   - every non-empty convex cell has a surface whose volume matches the cell;
 *   - per-face neighbour labels: every label is a DT neighbour, the area of cell i
 *     towards j equals that of j towards i (convex), the per-(cell, neighbour) and
 *     per-cell boundary areas agree between the routes, and the boundary areas sum
 *     to the domain's surface area.
 * Cases: unweighted / weighted, seeds inside / partly outside the domain,
 * weighted with heavily dominating seeds (empty + power-redundant cells),
 * tiny seed counts (1-4, incl. coplanar) and grid (cospherical) seeds, on a cube,
 * a faceted sphere and hand-triangulated polytopes whose flat facets are fans
 * (vertices inside facets / on edges, an apex on 12 facets).
 * Also checks vor3d_domain_contains against point_in_trimesh.
 *
 * Built and run by CTest (tests/CMakeLists.txt). Exit 0 = all pass. */

#include "vor3d.h"
#include "dt.h"
#include "clip.h"
#include "convh.h"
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
    d.bbox_min         = hull.bbox_min;
    d.bbox_max         = hull.bbox_max;
    free_trimesh(&hull.surface);
    int *steiner_edge = NULL;
    d.cdt       = malloc(sizeof *d.cdt);
    *d.cdt      = cdt_tetrahedralize_with_steiner_edges(mesh, TOL, false, true, &steiner_edge);
    d.regions   = domain_regions_build(mesh, d.cdt, steiner_edge);
    free(steiner_edge);
    for (s_ncell *nc = d.cdt->head; nc; nc = nc->next) {
        if (!nc->interior) continue;
        s_point v[4];
        extract_vertices_ncell(d.cdt, nc, v);
        d.volume += fabs(signed_volume_tetra(v));
    }
    trimesh_inside_grid_build(&d.surface, 128, &d.grid);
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

/* Areas of cell i's surface triangles by label: a[k] towards adj neighbour k (the
 * cell's sorted adjacency slice), a[nadj] towards the domain boundary. Returns the
 * number of triangles labelled with a non-neighbour. */
static int face_areas(const s_vdiagram *vd, int i, double *a)
{
    int o = vd->adj_offset[i], n = vd->adj_offset[i+1] - o, bad = 0;
    for (int k = 0; k <= n; k++) a[k] = 0.0;
    const s_vcell *c = &vd->vcells[i];
    for (int q = 0; q < c->N_surface; q++) {
        const s_trimesh *m = &c->surface[q].mesh;
        const int *nb = c->surface[q].nbr;
        if (!nb) { bad++; continue; }
        for (int f = 0; f < m->Nf; f++) {
            s_point A = m->points.p[m->faces[3*f]], B = m->points.p[m->faces[3*f+1]],
                    C = m->points.p[m->faces[3*f+2]];
            s_point x = cross_prod(subtract_points(B, A), subtract_points(C, A));
            double ar = 0.5 * sqrt(norm_squared(x));
            if (nb[f] < 0) { a[n] += ar; continue; }
            int lo = 0, hi = n - 1, k = -1;
            while (lo <= hi) {
                int mid = (lo + hi) / 2, v = vd->adj_neighbor[o + mid];
                if (v == nb[f]) { k = mid; break; }
                if (v < nb[f]) lo = mid + 1; else hi = mid - 1;
            }
            if (k < 0) bad++; else a[k] += ar;
        }
    }
    return bad;
}

static double domain_area(const s_vor3d_domain *d)
{
    double A = 0;
    for (int f = 0; f < d->surface.Nf; f++) {
        s_point P = d->surface.points.p[d->surface.faces[3*f]], Q = d->surface.points.p[d->surface.faces[3*f+1]],
                R = d->surface.points.p[d->surface.faces[3*f+2]];
        A += 0.5 * sqrt(norm_squared(cross_prod(subtract_points(Q, P), subtract_points(R, P))));
    }
    return A;
}

static void compare(const char *tag, const s_vor3d_domain *dc, const s_vor3d_domain *dn,
                    const s_points *seeds, const double *w)
{
    int N = seeds->N;
    int *kc = malloc(sizeof(int) * (size_t)N), *kn = malloc(sizeof(int) * (size_t)N);
    s_vdiagram vc = vdiagram_from_seeds(&(s_vor3d_opts){ .tol_dup = TOL }, dc, seeds, w, kc);
    s_vdiagram vn = vdiagram_from_seeds(&(s_vor3d_opts){ .tol_dup = TOL }, dn, seeds, w, kn);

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
    CHECK(fabs(vdiagram_vol_rel_err(&vc)) <= 1e-9, "%s: convex vol_rel_err %.3e", tag, vdiagram_vol_rel_err(&vc));
    CHECK(fabs(vdiagram_vol_rel_err(&vn)) <= 1e-9, "%s: ncvx vol_rel_err %.3e", tag, vdiagram_vol_rel_err(&vn));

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
                double sv = volume_trimesh(&vc.vcells[i].surface[0].mesh);
                if (fabs(sv - vc.vcells[i].volume) > 1e-9 * V) sbad++;
            }
        }
    }
    free(a); free(b);

    /* face areas by neighbour label */
    double L2 = 0;
    for (int k = 0; k < 3; k++) { double e = dc->bbox_max.coords[k] - dc->bbox_min.coords[k]; L2 += e * e; }
    int maxdeg = 0;
    for (int i = 0; i < M; i++) if (vc.adj_offset[i+1] - vc.adj_offset[i] > maxdeg) maxdeg = vc.adj_offset[i+1] - vc.adj_offset[i];
    double *ac = malloc(sizeof(double) * (size_t)vc.adj_offset[M] + sizeof(double) * (size_t)M);
    double *an = malloc(sizeof(double) * (size_t)(maxdeg + 1));
    int lbad_c = 0, lbad_n = 0, arbad = 0, symbad = 0;
    double bsum = 0, aworst = 0;
    for (int i = 0; i < M; i++) {
        int o = vc.adj_offset[i], n = vc.adj_offset[i+1] - o;
        double *ai = ac + o + i;                         /* n + 1 slots per cell */
        lbad_c += face_areas(&vc, i, ai);
        lbad_n += face_areas(&vn, i, an);
        for (int k = 0; k <= n; k++) {
            double d = fabs(ai[k] - an[k]);
            if (d > aworst) aworst = d;
            if (d > 1e-9 * L2) arbad++;
        }
        bsum += ai[n];
    }
    for (int i = 0; i < M; i++) {
        int o = vc.adj_offset[i], n = vc.adj_offset[i+1] - o;
        for (int k = 0; k < n; k++) {
            int j = vc.adj_neighbor[o + k];
            int oj = vc.adj_offset[j], nj = vc.adj_offset[j+1] - oj, kk = -1;
            for (int q = 0; q < nj; q++) if (vc.adj_neighbor[oj + q] == i) kk = q;
            if (kk < 0 || fabs(ac[o + i + k] - ac[oj + j + kk]) > 1e-12 * L2) symbad++;
        }
    }
    free(ac); free(an);
    double DA = domain_area(dc);
    CHECK(lbad_c == 0, "%s: convex: %d triangles labelled with a non-neighbour (or no nbr)", tag, lbad_c);
    CHECK(lbad_n == 0, "%s: ncvx: %d triangles labelled with a non-neighbour (or no nbr)", tag, lbad_n);
    CHECK(arbad == 0, "%s: %d (cell, label) areas disagree (worst %.3e)", tag, arbad, aworst);
    CHECK(symbad == 0, "%s: convex: %d neighbour areas not symmetric", tag, symbad);
    CHECK(fabs(bsum - DA) <= 1e-12 * DA, "%s: convex boundary area %.17g vs domain %.17g", tag, bsum, DA);
    CHECK(vbad == 0, "%s: %d cells disagree in volume (worst %.3e, V=%g)", tag, vbad, worst, V);
    CHECK(abad == 0, "%s: %d cells disagree in adjacency", tag, abad);
    CHECK(sbad == 0, "%s: %d convex cells with missing/wrong surface", tag, sbad);
    int n_drop = 0;
    for (int i = 0; i < N; i++) if (kc[i] < 0) n_drop++;
    printf("  %-34s N=%4d kept=%4d dropped=%3d empty=%3d worst|dv|=%.1e |da|=%.1e rel_err cvx=%+.1e ncvx=%+.1e\n",
           tag, N, M, n_drop, n_empty, worst, aworst, vdiagram_vol_rel_err(&vc), vdiagram_vol_rel_err(&vn));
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

/* Seeds on the dyadic grid (i + 1/2) / n of the domain's bbox, i in [-pad, n + pad). */
static s_points grid_seeds(const s_vor3d_domain *d, int n, int pad)
{
    int m = n + 2 * pad;
    s_points s = { m * m * m, malloc(sizeof(s_point) * (size_t)(m * m * m)) };
    int q = 0;
    for (int i = 0; i < m; i++) for (int j = 0; j < m; j++) for (int k = 0; k < m; k++) {
        int ijk[3] = { i - pad, j - pad, k - pad };
        for (int c = 0; c < 3; c++)
            s.p[q].coords[c] = d->bbox_min.coords[c] +
                (d->bbox_max.coords[c] - d->bbox_min.coords[c]) * (ijk[c] + 0.5) / n;
        q++;
    }
    return s;
}

/* mesh: the domain surface; cvx_ch: the convex domain's own triangulation (NULL:
 * built from the mesh). */
static void run_domain(const char *name, const s_trimesh *mesh, const s_convh *cvx_ch,
                       int ntrial, int grid)
{
    printf("=== %s (Nf=%d)\n", name, mesh->Nf);
    s_vor3d_domain dc = cvx_ch ? vor3d_domain_from_convh(cvx_ch)
                               : vor3d_domain_from_trimesh(&(s_vor3d_opts){ .tol_dup = TOL }, mesh);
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
    for (int trial = 0; trial < ntrial; trial++) {
        int N = 300;
        s_points s = random_seeds(&dc, N, 0.95);
        snprintf(tag, sizeof tag, "unweighted inside #%d", trial);
        compare(tag, &dc, &dn, &s, NULL);
        free_points(&s);

        s = random_seeds(&dc, N, 1.4);
        if (trial == 0) compare("unweighted +outside", &dc, &dn, &s, NULL);   /* weighted below covers the rest */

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

    if (grid) {   /* cospherical seeds; with pad, bisectors on domain faces / through hull edges */
        s_points s = grid_seeds(&dc, 4, 0);
        compare("grid 4^3", &dc, &dn, &s, NULL);
        free_points(&s);
        s = grid_seeds(&dc, 4, 1);
        compare("grid 4^3 + outside layer", &dc, &dn, &s, NULL);
        free_points(&s);
    }

    {   /* containment vs the exact test */
        int dis = 0, tot = 5000;
        s_points q = random_seeds(&dc, tot, 1.3);
        for (int i = 0; i < tot; i++)
            if (vor3d_domain_contains(&dc, q.p[i]) !=
                (point_in_trimesh(mesh, q.p[i]) != TEST_OUT)) dis++;
        CHECK(dis == 0, "%s: contains disagrees with point_in_trimesh at %d / %d points", name, dis, tot);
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
    run_domain("cube", &cube, NULL, 2, 1);
    free_trimesh(&cube);

    /* polytopes with fan-triangulated flat facets, as their own convex triangulation */
    for (int shape = 0; shape < 3; shape++) {
        s_point P[64]; int F[3 * 128], np = 0, nf = 0;
#define TRI(a, b, c) do { F[3*nf] = (a); F[3*nf+1] = (b); F[3*nf+2] = (c); nf++; } while (0)
        const char *name;
        if (shape == 0) {          /* cube, each face a fan from its centre through the edge midpoints */
            name = "cube, fan faces + edge midpoints";
            int id[3][3][3];
            for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) {
                id[i][j][k] = -1;
                if (i == 1 && j == 1 && k == 1) continue;
                id[i][j][k] = np; P[np++] = (s_point){{{ 0.5 * i, 0.5 * j, 0.5 * k }}};
            }
            /* ring of the 8 boundary points of face (axis a, side h), CCW seen from outside */
            for (int a = 0; a < 3; a++) for (int h = 0; h < 3; h += 2) {
                int ring[8][2] = { {0,0},{2,0},{2,2},{0,2}, {1,0},{2,1},{1,2},{0,1} };
                int order[8] = { 0, 4, 1, 5, 2, 6, 3, 7 };
                int r[8];
                for (int q = 0; q < 8; q++) {
                    int u = ring[order[q]][0], v = ring[order[q]][1], x[3];
                    x[a] = h; x[(a+1)%3] = u; x[(a+2)%3] = v;
                    r[q] = id[x[0]][x[1]][x[2]];
                }
                int x[3]; x[a] = h; x[(a+1)%3] = 1; x[(a+2)%3] = 1;
                int ctr = id[x[0]][x[1]][x[2]];
                for (int q = 0; q < 8; q++) {
                    if (h == 2) TRI(ctr, r[q], r[(q+1)%8]); else TRI(ctr, r[(q+1)%8], r[q]);
                }
            }
        } else if (shape == 1) {   /* 12-gon pyramid, base a fan from its centre */
            name = "12-gon pyramid";
            int n = 12;
            for (int q = 0; q < n; q++) P[np++] = (s_point){{{ cos(2*M_PI*q/n), sin(2*M_PI*q/n), 0 }}};
            int apex = np; P[np++] = (s_point){{{ 0.1, -0.05, 1.3 }}};
            int ctr = np; P[np++] = (s_point){{{ 0, 0, 0 }}};
            for (int q = 0; q < n; q++) { TRI(q, (q+1)%n, apex); TRI(ctr, (q+1)%n, q); }
        } else {                   /* hexagonal prism, caps fans from their centres */
            name = "hexagonal prism";
            int n = 6;
            for (int z = 0; z < 2; z++) for (int q = 0; q < n; q++)
                P[np++] = (s_point){{{ cos(2*M_PI*q/n), sin(2*M_PI*q/n), 0.8 * z }}};
            int c0 = np; P[np++] = (s_point){{{ 0, 0, 0 }}};
            int c1 = np; P[np++] = (s_point){{{ 0, 0, 0.8 }}};
            for (int q = 0; q < n; q++) {
                int a = q, b = (q+1)%n;
                TRI(c0, b, a); TRI(c1, n + a, n + b);
                TRI(a, b, n + b); TRI(a, n + b, n + a);
            }
        }
#undef TRI
        s_convh ch = {0};
        ch.points = (s_points){ np, malloc(sizeof(s_point) * (size_t)np) };
        memcpy(ch.points.p, P, sizeof(s_point) * (size_t)np);
        ch.faces = malloc(sizeof(int) * 3 * (size_t)nf); memcpy(ch.faces, F, sizeof(int) * 3 * (size_t)nf);
        ch.Nf = nf;
        ch.fnormals = malloc(sizeof(s_point) * (size_t)nf);
        for (int q = 0; q < nf; q++)
            ch.fnormals[q] = cross_prod(subtract_points(P[F[3*q+1]], P[F[3*q]]),
                                        subtract_points(P[F[3*q+2]], P[F[3*q]]));
        s_trimesh m = trimesh_from_arrays(P, np, F, nf);
        CHECK(convex_hull_winding_valid(&ch), "%s: test polytope badly wound", name);
        run_domain(name, &m, &ch, 1, shape == 0);
        free_trimesh(&m); free_convhull(&ch);
    }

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
    run_domain("sphere", &hull.surface, NULL, 2, 0);
    free_vor3d_domain(&hull);
    free(sp);

    printf("%s: %d / %d checks failed\n", n_fail ? "FAIL" : "ALL PASS", n_fail, n_checks);
    return n_fail ? 1 : 0;
}
