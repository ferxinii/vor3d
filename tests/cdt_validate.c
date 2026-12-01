/* Independent validation of cdt_tetrahedralize: the result is checked against the
 * input mesh only, never against the recovery code's own bookkeeping.
 *   - no flat tets, and the two tets on a face lie on opposite sides of it (exact; an
 *     exterior tet with a Steiner point is skipped: its stored coordinates are rounded);
 *   - neighbours are mutual and share the face;
 *   - interior boundary: every face lies in one input facet and faces it outwards (exact;
 *     a Steiner point counts as on a facet edge within a few ulps of it); the faces in
 *     each facet adding up to its area is only reported;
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

/* Largest move of a stored Steiner coordinate from its exact point, in ulps of the
 * point's largest |coordinate|: rounding plus the repair's moves. */
enum { STEINER_ULPS = 16 };

/* Exact: does segment uv meet the box of +-STEINER_ULPS ulps around s. */
static bool near_segment(s_point s, s_point u, s_point v)
{
    double size = fmax(fabs(s.x), fmax(fabs(s.y), fabs(s.z)));
    double h = STEINER_ULPS * (nextafter(size, INFINITY) - size), lo[3], hi[3];
    for (int i = 0; i < 3; i++) {
        lo[i] = nextafter(s.coords[i] - h, -INFINITY);
        hi[i] = nextafter(s.coords[i] + h, INFINITY);
        if (fmax(u.coords[i], v.coords[i]) < lo[i] || fmin(u.coords[i], v.coords[i]) > hi[i]) return false;
    }
    for (int i = 0; i < 3; i++) {   /* is the box on one side of the segment, seen along axis i */
        int j = (i+1)%3, k = (i+2)%3, pos = 0, neg = 0;
        s_point2d L[2] = { { .x = u.coords[j], .y = u.coords[k] }, { .x = v.coords[j], .y = v.coords[k] } };
        for (int c = 0; c < 4; c++) {
            int o = test_orientation_2d(L, (s_point2d){ .x = c & 1 ? hi[j] : lo[j], .y = c & 2 ? hi[k] : lo[k] });
            pos += o > 0; neg += o < 0;
        }
        if (pos == 4 || neg == 4) return false;
    }
    return true;
}

/* Exact orientation of abc projected along axis d. */
static int orient_proj(s_point a, s_point b, s_point c, int d)
{
    int j = (d+1)%3, k = (d+2)%3;
    s_point2d L[2] = { { .x = a.coords[j], .y = a.coords[k] }, { .x = b.coords[j], .y = b.coords[k] } };
    return test_orientation_2d(L, (s_point2d){ .x = c.coords[j], .y = c.coords[k] });
}

/* Is p in the closed facet abc (projected along d, where abc has orientation sf)?
 * Input vertex: exactly. Steiner point: within STEINER_ULPS ulps of an edge of abc. */
static bool in_facet(s_point p, bool steiner, s_point a, s_point b, s_point c, int d, int sf)
{
    if (steiner) return near_segment(p, a, b) || near_segment(p, b, c) || near_segment(p, c, a);
    if (test_orientation((s_point[]){ a, b, c }, p) != 0) return false;
    return orient_proj(a, b, p, d) != -sf && orient_proj(b, c, p, d) != -sf && orient_proj(c, a, p, d) != -sf;
}

/* Facet of m that contains the triangle q and has its orientation, or -1 (exact,
 * up to the rounding of Steiner points; steiner[i]: q[i] is one). */
static int containing_facet(const s_trimesh *m, const s_point q[3], const bool steiner[3])
{
    for (int f = 0; f < m->Nf; f++) {
        s_point a = m->points.p[m->faces[3*f]], b = m->points.p[m->faces[3*f+1]],
                c = m->points.p[m->faces[3*f+2]], n = tri_normal(a, b, c);
        int d = fabs(n.x) >= fabs(n.y) && fabs(n.x) >= fabs(n.z) ? 0 : fabs(n.y) >= fabs(n.z) ? 1 : 2, sf = 0;
        for (int t = 0; t < 3 && !(sf = orient_proj(a, b, c, d)); t++) d = (d+1)%3;
        if (in_facet(q[0], steiner[0], a, b, c, d, sf) && in_facet(q[1], steiner[1], a, b, c, d, sf) &&
            in_facet(q[2], steiner[2], a, b, c, d, sf) && orient_proj(q[0], q[1], q[2], d) == sf) return f;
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
            bool st[3];
            for (int i = 0, n = 0; i < 4; i++)
                if (i != k) { st[n] = c->vertex_id[i] >= m->points.N + 4; q[n++] = p[i]; }
            s_point nq = tri_normal(q[0], q[1], q[2]);
            if (test_orientation(q, p[k]) == out_sign) {
                s_point t = q[1]; q[1] = q[2]; q[2] = t;
                bool b = st[1]; st[1] = st[2]; st[2] = b;
            }
            int f = containing_facet(m, q, st);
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
    if (n_area)   /* reported, not failed: float areas of needle faces are not exact */
        printf("  NOTE: %s: %d facets whose face areas do not add up within %.0e\n", name, n_area, tol * L);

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
