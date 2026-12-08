/* facet_triangulate on small facets with known answers.
 *   - square with collinear boundary vertices, polygon with 2 holes, a hole touching
 *     the outer loop at a vertex, two holes touching each other (planar, z = 0):
 *     triangle count, every loop edge used once, every other edge twice (opposite),
 *     every triangle strictly CCW, area = polygon area, constrained Delaunay;
 *   - the 2-hole polygon (generic coordinates) rotated and translated (rounded):
 *     same triangles as the planar one;
 *   - 12 cocircular points: no flip, same triangles for every rotation and for the
 *     reversed loop;
 *   - a convex chain on a parabola: flips made, at most n(n-1)/2, Delaunay;
 *   - a bow-tie loop: FT_NOVIEW; a 2-vertex loop: FT_BADINPUT.
 * Built and run by CTest. Exit 0 = pass. */

#include "facet_tri.h"
#include "predicates_basic.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MAXV 64
#define MAXT (3 * MAXV)

static int failures = 0;
#define CHECK(cond, ...) do { if (!(cond)) { printf("FAIL %s: ", name); printf(__VA_ARGS__); printf("\n"); failures++; return; } } while (0)

typedef struct {
    s_point V[MAXV];
    int nv, nloop, loff[8], lv[MAXV];
} s_facet;

/* Loops given as 2D points (z = 0); equal points get the same id. */
static void facet_add_loop(s_facet *F, int n, const double (*xy)[2])
{
    if (F->nloop == 0) F->loff[0] = 0;
    int m = F->loff[F->nloop];
    for (int i = 0; i < n; i++) {
        int id = -1;
        for (int v = 0; v < F->nv; v++)
            if (F->V[v].x == xy[i][0] && F->V[v].y == xy[i][1]) id = v;
        if (id < 0) { id = F->nv++; F->V[id] = (s_point){ .x = xy[i][0], .y = xy[i][1], .z = 0 }; }
        F->lv[m++] = id;
    }
    F->loff[++F->nloop] = m;
}

/* Twice the signed area of a 2D loop (shoelace). */
static double loop_area2(int n, const double (*xy)[2])
{
    double a = 0;
    for (int i = 0; i < n; i++) {
        int j = (i + 1) % n;
        a += xy[i][0] * xy[j][1] - xy[j][0] * xy[i][1];
    }
    return a;
}

static int tri_cmp(const void *p, const void *q) { return memcmp(p, q, 3 * sizeof(int)); }

/* Triangles rotated to start at their smallest id (reversed first if flip), sorted. */
static void canon(int *t, int nt, int flip)
{
    for (int i = 0; i < nt; i++) {
        int *x = t + 3*i;
        if (flip) { int s = x[1]; x[1] = x[2]; x[2] = s; }
        int k = 0;
        for (int q = 1; q < 3; q++) if (x[q] < x[k]) k = q;
        int a = x[k], b = x[(k+1)%3], c = x[(k+2)%3];
        x[0] = a; x[1] = b; x[2] = c;
    }
    qsort(t, (size_t)nt, 3 * sizeof(int), tri_cmp);
}

/* Directed edge (a, b) uses among the triangles. */
static int edge_uses(const int *t, int nt, int a, int b)
{
    int u = 0;
    for (int i = 0; i < nt; i++)
        for (int q = 0; q < 3; q++) u += t[3*i+q] == a && t[3*i+(q+1)%3] == b;
    return u;
}

static int is_loop_edge(const s_facet *F, int a, int b)
{
    for (int k = 0; k < F->nloop; k++)
        for (int i = F->loff[k]; i < F->loff[k+1]; i++) {
            int j = i + 1 == F->loff[k+1] ? F->loff[k] : i + 1;
            if (F->lv[i] == a && F->lv[j] == b) return 1;
        }
    return 0;
}

/* Combinatorial check: loop edges once, other edges once in each direction. */
static int edges_ok(const s_facet *F, const int *t, int nt)
{
    for (int i = 0; i < nt; i++)
        for (int q = 0; q < 3; q++) {
            int a = t[3*i+q], b = t[3*i+(q+1)%3];
            if (edge_uses(t, nt, a, b) != 1) return 0;
            if (!is_loop_edge(F, a, b) && edge_uses(t, nt, b, a) != 1) return 0;
        }
    for (int k = 0; k < F->nloop; k++)
        for (int i = F->loff[k]; i < F->loff[k+1]; i++) {
            int j = i + 1 == F->loff[k+1] ? F->loff[k] : i + 1;
            if (edge_uses(t, nt, F->lv[i], F->lv[j]) != 1) return 0;
        }
    return 1;
}

/* Planar checks (z = 0, loops with the region on the left): strictly CCW
 * triangles, total area, every interior edge locally Delaunay. */
static void check_planar(const char *name, const s_facet *F, const int *t, int nt, double area2)
{
    double sum = 0;
    for (int i = 0; i < nt; i++) {
        s_point a = F->V[t[3*i]], b = F->V[t[3*i+1]], c = F->V[t[3*i+2]];
        CHECK(orient2d(a.x, a.y, b.x, b.y, c.x, c.y) > 0, "triangle %d not CCW", i);
        sum += (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
    }
    CHECK(sum == area2, "twice the area %g, expected %g", sum, area2);
    for (int i = 0; i < nt; i++)
        for (int q = 0; q < 3; q++) {
            int a = t[3*i+q], b = t[3*i+(q+1)%3], c = t[3*i+(q+2)%3];
            for (int j = 0; j < nt; j++)
                for (int r = 0; r < 3; r++) {
                    if (t[3*j+r] != b || t[3*j+(r+1)%3] != a) continue;
                    s_point A = F->V[a], B = F->V[b], C = F->V[c], D = F->V[t[3*j+(r+2)%3]];
                    CHECK(powertest_n2_k3_unweighted(A.x, A.y, B.x, B.y, C.x, C.y, D.x, D.y) >= 0,
                          "edge %d-%d not Delaunay", a, b);
                }
        }
}

static int run(const char *name, const s_facet *F, int *t, int *nflip)
{
    int st = facet_triangulate(F->V, F->nv, F->nloop, F->loff, F->lv, t, nflip);
    if (st != FT_OK) { printf("FAIL %s: status %d\n", name, st); failures++; return -1; }
    int nt = FACET_TRI_NTRI(F->loff[F->nloop], F->nloop);
    if (!edges_ok(F, t, nt)) { printf("FAIL %s: edges\n", name); failures++; return -1; }
    return nt;
}

static void test_planar(const char *name, const s_facet *F, double area2)
{
    int t[3 * MAXT], nflip, nt = run(name, F, t, &nflip);
    if (nt < 0) return;
    check_planar(name, F, t, nt, area2);
    printf("%s: %d triangles, %d flips\n", name, nt, nflip);
}

static void collinear_square(void)
{
    s_facet F = { 0 };
    double sq[16][2];
    for (int i = 0; i < 4; i++) {
        sq[i][0] = i;          sq[i][1] = 0;
        sq[4+i][0] = 4;        sq[4+i][1] = i;
        sq[8+i][0] = 4 - i;    sq[8+i][1] = 4;
        sq[12+i][0] = 0;       sq[12+i][1] = 4 - i;
    }
    facet_add_loop(&F, 16, (const double (*)[2])sq);
    test_planar("collinear_square", &F, 32);
}

static void two_holes(s_facet *F, double jitter)
{
    double out[5][2] = { { 0, 0 }, { 10, 0 }, { 10, 10 }, { 5, 11 }, { 0, 10 } };
    double h1[4][2]  = { { 2, 2 }, { 2, 4 }, { 4, 4 }, { 4, 2 } };          /* clockwise */
    double h2[3][2]  = { { 6, 5 }, { 7, 8 }, { 8, 6 } };                    /* clockwise */
    double (*L[3])[2] = { out, h1, h2 };
    int n[3] = { 5, 4, 3 }, k = 0;
    for (int l = 0; l < 3; l++)
        for (int i = 0; i < n[l]; i++, k++) {          /* generic coordinates if jitter > 0 */
            L[l][i][0] += jitter * sin(1.7 * k + 0.3);
            L[l][i][1] += jitter * cos(2.3 * k + 0.1);
        }
    for (int l = 0; l < 3; l++) facet_add_loop(F, n[l], (const double (*)[2])L[l]);
}

static void touching(void)
{
    /* a triangular hole touching the outer loop at (2, 0): one loop through it twice */
    s_facet F = { 0 };
    double a[8][2] = { { 0, 0 }, { 2, 0 }, { 1, 2 }, { 3, 2 }, { 2, 0 }, { 4, 0 }, { 4, 4 }, { 0, 4 } };
    facet_add_loop(&F, 8, (const double (*)[2])a);
    test_planar("hole_touching_outer", &F, 32 - 4);

    /* two triangular holes touching at (3, 3): one figure-8 hole loop */
    s_facet G = { 0 };
    double out[4][2] = { { 0, 0 }, { 6, 0 }, { 6, 6 }, { 0, 6 } };
    double h[6][2] = { { 3, 3 }, { 1, 2 }, { 1, 4 }, { 3, 3 }, { 5, 4 }, { 5, 2 } };
    facet_add_loop(&G, 4, (const double (*)[2])out);
    facet_add_loop(&G, 6, (const double (*)[2])h);
    test_planar("holes_touching", &G, 72 - 4 - 4);
}

static void rounded(void)
{
    const char *name = "rounded_two_holes";
    s_facet F = { 0 };
    two_holes(&F, 0.1);
    int t0[3 * MAXT], t1[3 * MAXT];
    int nt = run(name, &F, t0, NULL);
    if (nt < 0) return;
    /* rotation by 0.7 rad about (1, 2, 3) / |.|, scale 0.1, shift 0.3: every coordinate rounded */
    double ax[3] = { 1, 2, 3 }, l = sqrt(14.0), th = 0.7, c = cos(th), s = sin(th);
    double x = ax[0] / l, y = ax[1] / l, z = ax[2] / l;
    double R[3][3] = { { c + x*x*(1-c),   x*y*(1-c) - z*s, x*z*(1-c) + y*s },
                       { y*x*(1-c) + z*s, c + y*y*(1-c),   y*z*(1-c) - x*s },
                       { z*x*(1-c) - y*s, z*y*(1-c) + x*s, c + z*z*(1-c) } };
    s_facet G = F;
    int flat = 1;
    for (int v = 0; v < F.nv; v++) {
        for (int r = 0; r < 3; r++)
            G.V[v].coords[r] = 0.1 * (R[r][0] * F.V[v].x + R[r][1] * F.V[v].y + R[r][2] * F.V[v].z) + 0.3;
    }
    for (int v = 3; v < G.nv && flat; v++)
        flat = orient3d(G.V[0].x, G.V[0].y, G.V[0].z, G.V[1].x, G.V[1].y, G.V[1].z,
                        G.V[2].x, G.V[2].y, G.V[2].z, G.V[v].x, G.V[v].y, G.V[v].z) == 0;
    CHECK(!flat, "rotated facet is still exactly planar (no rounding to test)");
    if (run(name, &G, t1, NULL) < 0) return;
    canon(t0, nt, 0); canon(t1, nt, 0);
    CHECK(!memcmp(t0, t1, sizeof(int) * 3 * (size_t)nt), "rounded facet gives other triangles");
    printf("%s: %d triangles, same as planar\n", name, nt);
}

static void cocircular(void)
{
    const char *name = "cocircular";
    double c[12][2] = { { 5, 0 }, { 4, 3 }, { 3, 4 }, { 0, 5 }, { -3, 4 }, { -4, 3 },
                        { -5, 0 }, { -4, -3 }, { -3, -4 }, { 0, -5 }, { 3, -4 }, { 4, -3 } };
    s_facet F = { 0 };
    facet_add_loop(&F, 12, (const double (*)[2])c);
    int t0[3 * MAXT], t1[3 * MAXT], nflip;
    int nt = run(name, &F, t0, &nflip);
    if (nt < 0) return;
    check_planar(name, &F, t0, nt, loop_area2(12, (const double (*)[2])c));
    CHECK(nflip == 0, "%d flips on cocircular points", nflip);
    canon(t0, nt, 0);
    for (int rot = 0; rot < 24; rot++) {               /* 12 rotations, both orientations */
        s_facet G = F;
        for (int i = 0; i < 12; i++)
            G.lv[i] = rot < 12 ? F.lv[(i + rot) % 12] : F.lv[(12 + rot - i) % 12];
        if (run(name, &G, t1, NULL) < 0) return;
        canon(t1, nt, rot >= 12);
        CHECK(!memcmp(t0, t1, sizeof(int) * 3 * (size_t)nt), "input rotation %d changes the result", rot);
    }
    printf("%s: %d triangles, 0 flips, 24 inputs agree\n", name, nt);
}

static void parabola(void)
{
    const char *name = "parabola";
    double p[20][2];                                   /* convex chain, closed by the long edge: CCW */
    for (int i = 0; i < 20; i++) { p[i][0] = i; p[i][1] = i * i / 8.0; }
    s_facet F = { 0 };
    facet_add_loop(&F, 20, (const double (*)[2])p);
    int t[3 * MAXT], nflip, nt = run(name, &F, t, &nflip);
    if (nt < 0) return;
    check_planar(name, &F, t, nt, loop_area2(20, (const double (*)[2])p));
    CHECK(nflip > 0 && nflip <= 20 * 19 / 2, "%d flips (bound %d)", nflip, 20 * 19 / 2);
    printf("%s: %d triangles, %d flips (bound %d)\n", name, nt, nflip, 20 * 19 / 2);
}

static void failures_expected(void)
{
    const char *name = "bad_input";
    s_facet F = { 0 };
    double bow[4][2] = { { 0, 0 }, { 2, 2 }, { 2, 0 }, { 0, 2 } };
    facet_add_loop(&F, 4, (const double (*)[2])bow);
    int t[3 * MAXT];
    int st = facet_triangulate(F.V, F.nv, F.nloop, F.loff, F.lv, t, NULL);
    CHECK(st == FT_NOVIEW, "bow-tie: status %d, expected FT_NOVIEW", st);
    int loff[2] = { 0, 2 };
    st = facet_triangulate(F.V, F.nv, 1, loff, F.lv, t, NULL);
    CHECK(st == FT_BADINPUT, "2-vertex loop: status %d, expected FT_BADINPUT", st);
    printf("%s: bow-tie and 2-vertex loop refused\n", name);
}

int main(void)
{
    collinear_square();
    s_facet F = { 0 };
    two_holes(&F, 0);
    test_planar("two_holes", &F, 2 * (105 - 4) - 5);
    touching();
    rounded();
    cocircular();
    parabola();
    failures_expected();
    if (failures) { printf("%d FAILED\n", failures); return 1; }
    printf("all passed\n");
    return 0;
}
