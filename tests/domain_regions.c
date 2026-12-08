/* Boundary regions of a non-convex domain (domain_regions_build), on axis-aligned
 * meshes where each region is known independently: a flat patch is (axis, side,
 * plane offset) plus connectivity.
 *   - a 2 x 2 x 2 box, each side split into 8 triangles (centre + edge midpoints),
 *     built as a CDT domain: 6 regions, 20 corners (box corners + edge midpoints);
 *   - lshape: 8 regions; ushape: 10 (its two prong ends are coplanar, not joined).
 * Every mesh: corner flags = faces of >= 2 planes at the vertex; every boundary CDT
 * face lies on the plane of its region; every boundary edge is a crease iff its two
 * boundary faces lie on different planes; lookups of every face / edge succeed.
 * Usage: domain_regions lshape.obj ushape.obj. Built and run by CTest. Exit 0 = pass. */

#include "vor3d.h"
#include "clip.h"
#include "dt.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* Plane of an axis-aligned face: 2 * axis + side, and the offset along axis. */
static int face_plane(const s_trimesh *m, int f, double *off)
{
    s_point n = m->fnormals[f];
    int ax = fabs(n.x) >= fabs(n.y) ? (fabs(n.x) >= fabs(n.z) ? 0 : 2) : (fabs(n.y) >= fabs(n.z) ? 1 : 2);
    *off = m->points.p[m->faces[3*f]].coords[ax];
    return 2 * ax + (n.coords[ax] > 0);
}

static int check(const char *name, const s_trimesh *m, const s_scplx *cdt,
                 const s_domain_regions *R, int want_regions, int want_corners)
{
    int bad = 0;
    if (!R) { printf("%s: no regions  FAIL\n", name); return 1; }
    const int nf = m->Nf;
    int *rplane = malloc(sizeof(int) * (size_t)R->N_regions);
    double *roff = malloc(sizeof(double) * (size_t)R->N_regions);
    for (int r = 0; r < R->N_regions; r++) rplane[r] = -1;

    /* One plane per region; faces of different regions that share an edge differ in plane. */
    for (int f = 0; f < nf; f++) {
        double off; int pl = face_plane(m, f, &off), r = R->face_region[f];
        if (rplane[r] < 0) { rplane[r] = pl; roff[r] = off; }
        else bad += rplane[r] != pl || roff[r] != off;
        for (int j = 0; j < 3; j++) {
            int g = m->adjacency[3*f + j];
            double og; int pg = face_plane(m, g, &og);
            bad += (R->face_region[g] == r) != (pg == pl && og == off);
        }
    }
    int nbad_regions = bad;

    /* Corners: faces of >= 2 planes at the vertex. */
    int *vpl = malloc(sizeof(int) * (size_t)m->points.N);
    char *cor = calloc((size_t)m->points.N, 1);
    for (int v = 0; v < m->points.N; v++) vpl[v] = -1;
    for (int f = 0; f < nf; f++) {
        double off; int pl = face_plane(m, f, &off);
        for (int k = 0; k < 3; k++) {
            int v = m->faces[3*f + k];
            if (vpl[v] < 0) vpl[v] = pl; else if (vpl[v] != pl) cor[v] = 1;
        }
    }
    int ncorner = 0, nbad_corner = 0;
    for (int v = 0; v < m->points.N; v++) {
        ncorner += domain_vertex_is_corner(R, v + 4);
        nbad_corner += domain_vertex_is_corner(R, v + 4) != cor[v];
    }

    /* Boundary CDT faces on their region's plane; lookups; crease edges. */
    int nbf = 0, nbad_face = 0, nbad_edge = 0, ncrease = 0;
    for (const s_ncell *nc = cdt->head; nc; nc = nc->next) {
        if (!nc->interior) continue;
        for (int f = 0; f < 4; f++) {
            bool bnd = !nc->opposite[f] || !nc->opposite[f]->interior;
            int t[3], n = 0;
            for (int k = 0; k < 4; k++) if (k != f) t[n++] = nc->vertex_id[k];
            int r = domain_face_region(R, t[2], t[0], t[1]);
            if (!bnd) { nbad_face += r >= 0; continue; }
            nbf++;
            if (r < 0) { nbad_face++; continue; }
            int ax = rplane[r] / 2;
            for (int k = 0; k < 3; k++)
                nbad_face += fabs(cdt->points.p[t[k]].coords[ax] - roff[r]) > 1e-12;
            /* Edge crease iff the boundary face across it is on another plane. */
            for (int k = 0; k < 3; k++) {
                int a = t[k], b = t[(k+1)%3], kind = domain_edge_kind(R, b, a);
                if (kind < 0) { nbad_edge++; continue; }
                ncrease += kind;
                /* the other boundary face at ab: walk the boundary faces of the tets around ab */
                int other = -1;
                for (const s_ncell *mc = cdt->head; mc && other < 0; mc = mc->next) {
                    if (!mc->interior) continue;
                    for (int g = 0; g < 4 && other < 0; g++) {
                        if (mc->opposite[g] && mc->opposite[g]->interior) continue;
                        int s[3], q = 0, has = 0;
                        for (int k2 = 0; k2 < 4; k2++) if (k2 != g) s[q++] = mc->vertex_id[k2];
                        for (int k2 = 0; k2 < 3; k2++) has += (s[k2] == a) + (s[k2] == b);
                        int same = 0;
                        for (int k2 = 0; k2 < 3; k2++) same += s[k2] == t[0] || s[k2] == t[1] || s[k2] == t[2];
                        if (has == 2 && same < 3) other = domain_face_region(R, s[0], s[1], s[2]);
                    }
                }
                nbad_edge += other < 0 || kind != (rplane[other] != rplane[r] || roff[other] != roff[r]);
            }
        }
    }
    ncrease /= 2;   /* each edge seen from both faces */

    int ok = R->N_regions == want_regions && (want_corners < 0 || ncorner == want_corners) &&
             nbad_regions == 0 && nbad_corner == 0 && nbad_face == 0 && nbad_edge == 0 &&
             R->N_bface == nbf && R->N_bedge * 2 == 3 * nbf;
    printf("%s: %d regions (want %d), %d corners, %d boundary faces, %d edges (%d creases); "
           "bad: regions %d corners %d faces %d edges %d  %s\n",
           name, R->N_regions, want_regions, ncorner, nbf, R->N_bedge, ncrease,
           nbad_regions, nbad_corner, nbad_face, nbad_edge, ok ? "ok" : "FAIL");
    free(rplane); free(roff); free(vpl); free(cor);
    return !ok;
}

/* 2 x 2 x 2 box, each side = centre + 4 edge midpoints + 4 corners, 8 triangles. */
static s_trimesh split_box(void)
{
    static s_point P[26];
    static int F[6 * 8 * 3];
    int np = 0, nf = 0;
    for (int ax = 0; ax < 3; ax++)
        for (int side = 0; side < 2; side++) {
            int u = (ax + 1) % 3, v = (ax + 2) % 3;
            int id[3][3];
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 3; j++) {
                    s_point p = {0};
                    p.coords[ax] = 2.0 * side; p.coords[u] = i; p.coords[v] = j;
                    int k = 0;
                    while (k < np && (P[k].x != p.x || P[k].y != p.y || P[k].z != p.z)) k++;
                    if (k == np) P[np++] = p;
                    id[i][j] = k;
                }
            for (int i = 0; i < 2; i++)
                for (int j = 0; j < 2; j++) {
                    int a = id[i][j], b = id[i+1][j], c = id[i+1][j+1], d = id[i][j+1];
                    int q[2][3] = { { a, b, c }, { a, c, d } };
                    for (int t = 0; t < 2; t++) {   /* (u, v, ax) is right-handed: CCW seen from +ax */
                        int *o = F + 3 * nf++;
                        o[0] = q[t][0];
                        o[1] = side ? q[t][1] : q[t][2];
                        o[2] = side ? q[t][2] : q[t][1];
                    }
                }
        }
    return trimesh_from_arrays(P, np, F, nf);
}

int main(int argc, char **argv)
{
    int n_fail = 0;

    s_trimesh box = split_box();
    int *se = NULL;
    s_scplx cdt = cdt_tetrahedralize_with_steiner_edges(&box, 0.0, false, false, &se);
    s_domain_regions *R = cdt.head ? domain_regions_build(&box, &cdt, se) : NULL;
    n_fail += !trimesh_is_valid(&box) || !cdt.head || check("split box", &box, &cdt, R, 6, 20);
    domain_regions_free(R);
    free(se);
    free_complex(&cdt);
    free_trimesh(&box);

    const int want[2] = { 8, 10 };
    for (int i = 1; i < argc && i <= 2; i++) {
        s_trimesh m = trimesh_from_obj(argv[i]);
        s_vor3d_domain D = vor3d_domain_from_trimesh(NULL, &m);
        n_fail += D.is_convex || !vor3d_domain_is_valid(&D) ||
                  check(argv[i], &D.surface, D.cdt, D.regions, want[i-1], -1);
        free_vor3d_domain(&D);
        free_trimesh(&m);
    }
    return n_fail != 0 || argc != 3;
}
