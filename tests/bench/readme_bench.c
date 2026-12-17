/* readme_bench.c -- the README performance/accuracy section: Voronoi diagrams of N random
 * seeds in the six gallery domains, N = 1k .. 100k.
 *
 * Timed: CPU time of vdiagram_from_seeds only (domain built once beforehand), single thread, unweighted,
 * diagram_merge_stray_components = false (cell surfaces are always built). Accuracy: vdiagram_vol_rel_err(&vd), i.e. 1 - (sum of cell
 * volumes) / (domain volume). Seeds: uniform in the domain (srand(12345) per run).
 *
 * Output: two Markdown tables on stdout (time, error), and perf_time.png / perf_error.png
 * (log-log, needs gnuplot) in OUT_DIR. ~10 min for the full sweep on an Apple M-series.
 *
 * Usage: tests/bench/readme_bench.sh [OUT_DIR=docs/img] [N_max=100000] */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include "vor3d.h"
#include "plot/vor3d_plot.h"

#define N_DOM 6
#define N_SIZES 5
static const int SIZES[N_SIZES] = { 1000, 3000, 10000, 30000, 100000 };
static const char *NAMES[N_DOM]  = { "cube", "sphere", "torus", "cross", "trefoil", "hollow sphere" };
static const char *MESHES[N_DOM] = { NULL, NULL, "torus", "cross", "trefoil", "bowl" };
static const char *COLORS[N_DOM] = { "#4E79A7", "#F28E2B", "#E15759", "#59A14F", "#B07AA1", "#76B7B2" };

static double cpu_now(void)
{   /* CPU time of this process: the run is single-threaded, and CPU time is immune to
     * machine sleep and to other load (wall time is not). */
    struct timespec t;
    clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

static double rnd(void) { return (double)rand() / ((double)RAND_MAX + 1.0); }

static s_vor3d_domain make_domain(int i)
{
    if (i == 0) {   /* unit cube */
        s_point c[8];
        for (int k = 0; k < 8; k++) c[k] = (s_point){{{ k & 1, (k >> 1) & 1, (k >> 2) & 1 }}};
        return vor3d_domain_from_points(&(s_points){ 8, c });
    }
    if (i == 1) {   /* polyhedral unit sphere (642 vertices) */
        s_points sp = r3d_icosphere((s_point){{{ 0, 0, 0 }}}, 1.0, 3, NULL, NULL);
        s_vor3d_domain d = vor3d_domain_from_points(&sp);
        free_points(&sp);
        return d;
    }
    char path[512];
    snprintf(path, sizeof path, "%s/%s.obj", MESH_DIR, MESHES[i]);
    s_trimesh T = trimesh_from_obj(path);
    s_vor3d_domain d = vor3d_domain_from_trimesh(&(s_vor3d_opts){ .tol_dup = 1e-12 }, &T);
    free_trimesh(&T);
    return d;
}

/* Returns the time of vdiagram_from_seeds; *err = vol_rel_err. Exits on failure. */
static double run(const s_vor3d_domain *d, int N, double *err)
{
    srand(12345);
    s_points S = { 0, malloc(sizeof(s_point) * N) };
    while (S.N < N) {
        s_point p;
        for (int k = 0; k < 3; k++)
            p.coords[k] = d->bbox_min.coords[k] + (d->bbox_max.coords[k] - d->bbox_min.coords[k]) * rnd();
        if (vor3d_domain_contains(d, p)) S.p[S.N++] = p;
    }
    double t0 = cpu_now();
    s_vdiagram vd = vdiagram_from_seeds(&(s_vor3d_opts){ .tol_dup = 1e-12 }, d, &S, NULL, NULL);
    double t = cpu_now() - t0;
    if (!vdiagram_is_valid(&vd) || vd.seeds.N != N) { fprintf(stderr, "diagram failed (N = %d)\n", N); exit(1); }
    *err = vdiagram_vol_rel_err(&vd);
    free_vdiagram(&vd);
    free_points(&S);
    return t;
}

static void table(const char *title, int n_sizes, double v[N_DOM][N_SIZES], const char *fmt)
{
    printf("\n%s\n\n| Domain |", title);
    for (int j = 0; j < n_sizes; j++) printf(" %dk |", SIZES[j] / 1000);
    printf("\n|---|");
    for (int j = 0; j < n_sizes; j++) printf("---|");
    printf("\n");
    for (int i = 0; i < N_DOM; i++) {
        printf("| %s |", NAMES[i]);
        for (int j = 0; j < n_sizes; j++) { printf(" "); printf(fmt, v[i][j]); printf(" |"); }
        printf("\n");
    }
}

static void graph(const char *path, const char *ylabel, int n_sizes, double v[N_DOM][N_SIZES],
                  const char *extra_cmd, double ref_y0, const char *ref_title)
{
    s_gplot *g = gplot_start(GPLOT_PNG_2D, path, .size = { 900, 520 }, .font_size = 13);
    gplot_config(g, "set logscale xy", "set grid xtics ytics mxtics mytics lc rgb '#dddddd'",
                 "set xlabel 'number of cells'", "set format x '10^{%L}'", "set format y '10^{%L}'",
                 "set key outside right top noautotitle", "set border 3", "set tics nomirror",
                 "set xrange [700:140000]");
    char cmd[256];
    snprintf(cmd, sizeof cmd, "set ylabel '%s'", ylabel);
    gplot_config(g, cmd);
    if (extra_cmd) gplot_config(g, extra_cmd);
    double x[N_SIZES], y[N_SIZES];
    for (int i = 0; i < N_DOM; i++) {
        int n = 0;
        for (int j = 0; j < n_sizes; j++)
            if (v[i][j] > 0) { x[n] = SIZES[j]; y[n] = v[i][j]; n++; }   /* log axis: skip 0 */
        gplot_draw_2d(g, n, x, y, .with = GPLOT_LINESPOINTS, .lw = 2, .pt = 7, .ps = 1.1,
                      .color = COLORS[i], .title = NAMES[i]);
    }
    if (ref_title) {   /* reference line through (1000, ref_y0) */
        double rx[2] = { 1000, 100000 }, ry[2];
        ry[0] = ref_y0;
        ry[1] = strcmp(ref_title, "linear in N") == 0 ? ref_y0 * 100 : ref_y0;
        gplot_draw_2d(g, 2, rx, ry, .with = GPLOT_LINES, .lw = 1.5, .dt = 2, .color = "#555555",
                      .title = ref_title);
    }
    gplot_end(g);
    printf("wrote %s\n", path);
}

int main(int argc, char **argv)
{
    const char *out = argc > 1 ? argv[1] : "docs/img";
    int N_max = argc > 2 ? atoi(argv[2]) : 100000, n_sizes = 0;
    while (n_sizes < N_SIZES && SIZES[n_sizes] <= N_max) n_sizes++;

    static double T[N_DOM][N_SIZES], E[N_DOM][N_SIZES];
    for (int i = 0; i < N_DOM; i++) {
        s_vor3d_domain d = make_domain(i);
        if (!vor3d_domain_is_valid(&d)) { fprintf(stderr, "invalid domain %s\n", NAMES[i]); return 1; }
        for (int j = 0; j < n_sizes; j++) {
            double e;
            T[i][j] = run(&d, SIZES[j], &e);
            E[i][j] = fabs(e);
            fprintf(stderr, "%-14s %6d cells  %8.2f s  vol_rel_err %+.1e\n", NAMES[i], SIZES[j], T[i][j], e);
        }
        free_vor3d_domain(&d);
    }

    table("CPU time of vdiagram_from_seeds (seconds, single thread):", n_sizes, T, "%.2f");
    table("|1 - sum of cell volumes / domain volume|:", n_sizes, E, "%.0e");
    printf("\n");

    char path[1024];
    snprintf(path, sizeof path, "%s/perf_time.png", out);
    graph(path, "time (s)", n_sizes, T, NULL, T[0][0], "linear in N");
    snprintf(path, sizeof path, "%s/perf_error.png", out);
    graph(path, "relative volume error", n_sizes, E, "set yrange [1e-16:1e-12]", 2.220446049250313e-16,
          "double precision epsilon");
    return 0;
}
