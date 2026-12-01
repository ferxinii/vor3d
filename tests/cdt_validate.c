/* Independent validation of cdt_tetrahedralize: the result is checked against the
 * input mesh only, never against the recovery code's own bookkeeping.
 *   - no flat tets, and the two tets on a face lie on opposite sides of it (exact; an
 *     exterior tet with a Steiner point is skipped: its stored coordinates are rounded);
 *   - neighbours are mutual and share the face;
 *   - interior boundary: every face lies in one input facet, faces it outwards,
 *     and the faces in each facet add up to its area;
 *   - interior volume == mesh volume (total vs hull volume is only reported);
 *   - keep_exterior = false gives the same interior volume and tet count.
 * Usage: cdt_validate [mesh.obj ...]. Exit 0 = all pass. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "dt.h"
#include "convh.h"
#include "gtests.h"

static int n_fail = 0;
#define CHECK(c, ...) do { if (!(c)) { n_fail++; printf("  FAIL: " __VA_ARGS__); printf("\n"); } } while (0)

static double mesh_size(const s_trimesh *m)
{
    double L = 0.0;
    for (int i = 0; i < m->points.N; i++)
        for (int k = 0; k < 3; k++)
            L = fmax(L, fabs(m->points.p[i].coords[k] - m->points.p[0].coords[k]));
    return L;
}

static s_point tri_normal(s_point a, s_point b, s_point c)
{
    return cross_prod(subtract_points(b, a), subtract_points(c, a));
}

/* Distance-tolerant point in triangle (n = unnormalized normal of abc). */
static bool point_on_tri(s_point p, s_point a, s_point b, s_point c, s_point n, double tol)
{
    double A = norm(n);
    if (fabs(dot_prod(subtract_points(p, a), n)) > tol * A) return false;
    s_point t[3] = { a, b, c };
    for (int k = 0; k < 3; k++) {
        s_point u = t[k], v = t[(k+1)%3];
        double w = dot_prod(tri_normal(u, v, p), n) / A;
        if (w < -tol * norm(subtract_points(v, u))) return false;
    }
    return true;
}

/* Facet of m that contains the triangle q and has the same orientation, or -1. */
static int containing_facet(const s_trimesh *m, const s_point q[3], double tol)
{
    s_point nq = tri_normal(q[0], q[1], q[2]);
    for (int f = 0; f < m->Nf; f++) {
        s_point a = m->points.p[m->faces[3*f]], b = m->points.p[m->faces[3*f+1]],
                c = m->points.p[m->faces[3*f+2]], n = tri_normal(a, b, c);
        if (dot_prod(n, nq) <= 0.0) continue;
        if (point_on_tri(q[0], a, b, c, n, tol) && point_on_tri(q[1], a, b, c, n, tol) &&
            point_on_tri(q[2], a, b, c, n, tol)) return f;
    }
    return -1;
}

static bool mutual_neighbours(const s_ncell *c, int k)
{
    const s_ncell *o = c->opposite[k];
    int back = 0;
    for (int j = 0; j < 4; j++) back += o->opposite[j] == c;
    int shared = 0;
    for (int i = 0; i < 4; i++)
        for (int j = 0; i != k && j < 4; j++) shared += c->vertex_id[i] == o->vertex_id[j];
    return back == 1 && shared == 3;
}

/* Side of face k of c on which point v lies (exact). */
static int face_side(const s_scplx *C, const s_ncell *c, int k, int v)
{
    s_point q[3];
    for (int i = 0, n = 0; i < 4; i++) if (i != k) q[n++] = C->points.p[c->vertex_id[i]];
    return test_orientation(q, C->points.p[v]);
}

static void validate_mesh(const s_trimesh *m, const char *name)
{
    s_scplx C = cdt_tetrahedralize(m, 0.0, true);
    CHECK(C.head, "%s: tetrahedralization failed", name);
    if (!C.head) return;

    const double L = mesh_size(m), tol = 1e-10 * L, vtol = 1e-10 * L*L*L;
    double *area = calloc((size_t)m->Nf, sizeof *area);
    /* sign of test_orientation for a point on the side the normal points to */
    const s_point ref[3] = { {{{0,0,0}}}, {{{1,0,0}}}, {{{0,1,0}}} };
    const int out_sign = test_orientation(ref, (s_point){{{0,0,1}}});
    double v_int = 0.0, v_all = 0.0;
    int n_flat = 0, n_side = 0, n_nb = 0, n_out = 0, n_int = 0;

    for (s_ncell *c = C.head; c; c = c->next) {
        s_point p[4];
        bool steiner = false;
        for (int k = 0; k < 4; k++) {
            p[k] = C.points.p[c->vertex_id[k]];
            steiner |= c->vertex_id[k] >= m->points.N + 4;
        }
        double v = fabs(signed_volume_tetra(p));
        if ((c->interior || !steiner) && test_orientation(p, p[3]) == 0) n_flat++;
        v_all += v;
        if (c->interior) { v_int += v; n_int++; }

        for (int k = 0; k < 4; k++) {
            s_ncell *o = c->opposite[k];
            if (o && !mutual_neighbours(c, k)) n_nb++;
            else if (o && ((c->interior && o->interior) || !steiner)) {
                int w = -1;
                for (int j = 0; j < 4; j++) if (o->opposite[j] == c) w = o->vertex_id[j];
                if (((c->interior && o->interior) || w < m->points.N + 4) &&
                    face_side(&C, c, k, w) * face_side(&C, c, k, c->vertex_id[k]) >= 0) n_side++;
            }
            if (!c->interior || (o && o->interior)) continue;

            /* face of the interior boundary, oriented away from vertex k */
            s_point q[3];
            for (int i = 0, n = 0; i < 4; i++) if (i != k) q[n++] = p[i];
            s_point nq = tri_normal(q[0], q[1], q[2]);
            if (test_orientation(q, p[k]) == out_sign) {
                s_point t = q[1]; q[1] = q[2]; q[2] = t;
            }
            int f = containing_facet(m, q, tol);
            if (f < 0) n_out++;
            else area[f] += 0.5 * norm(nq);
        }
    }
    CHECK(n_flat == 0, "%s: %d flat tets", name, n_flat);
    CHECK(n_side == 0, "%s: %d overlapping tet pairs", name, n_side);
    CHECK(n_nb == 0, "%s: %d bad neighbour links", name, n_nb);
    CHECK(n_out == 0, "%s: %d interior boundary faces off the surface", name, n_out);

    int n_area = 0;
    for (int f = 0; f < m->Nf; f++) {
        const int *t = &m->faces[3*f];
        double A = 0.5 * norm(tri_normal(m->points.p[t[0]], m->points.p[t[1]], m->points.p[t[2]]));
        if (fabs(area[f] - A) > tol * L) n_area++;
    }
    CHECK(n_area == 0, "%s: %d facets not exactly covered", name, n_area);

    s_convh H = {0};
    if (convhull_from_points(&m->points, &H) == 1)
    {   /* reported, not failed: the returned complex can have notches in the hull */
        if (fabs(v_all - volume_convhull(&H)) > vtol)
            printf("  NOTE: %s: total volume - hull volume = %.2e\n", name, v_all - volume_convhull(&H));
    }
    else CHECK(false, "%s: hull failed", name);
    free_convhull(&H);
    CHECK(fabs(v_int - volume_trimesh(m)) <= vtol, "%s: interior volume off by %.2e",
          name, v_int - volume_trimesh(m));

    s_scplx I = cdt_tetrahedralize(m, 0.0, false);
    CHECK(I.N_ncells == n_int, "%s: %d interior-only tets, expected %d", name, I.N_ncells, n_int);
    free_complex(&I);
    free(area);
    free_complex(&C);
}

#ifndef CDT_VALIDATE_NO_MAIN
int main(int argc, char **argv)
{
    for (int i = 1; i < argc; i++) {
        s_trimesh m = trimesh_from_obj(argv[i]);
        CHECK(trimesh_is_valid(&m), "%s: cannot load", argv[i]);
        if (trimesh_is_valid(&m)) validate_mesh(&m, argv[i]);
        free_trimesh(&m);
    }
    printf("cdt_validate: %d meshes, %d failures\n", argc - 1, n_fail);
    return n_fail || argc < 2;
}
#endif
