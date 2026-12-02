/* vor3d_domain_contains on non-convex domains, judged by the exact point_in_trimesh:
 * the centroid of every interior tet is inside (slivers skipped: their rounded
 * centroid can be outside), every mesh vertex is inside (on the boundary), and
 * random points of the bbox agree with point_in_trimesh (boundary = inside).
 * Usage: domain_contains mesh.obj ... Built and run by CTest. Exit 0 = all pass. */

#include "vor3d.h"
#include "scplx.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(int argc, char **argv)
{
    int n_fail = argc < 2;
    srand(1);
    for (int i = 1; i < argc; i++) {
        s_trimesh m = trimesh_from_obj(argv[i]);
        s_vor3d_domain D = vor3d_domain_from_trimesh(NULL, &m);
        int n = 0, n_out = 0;
        for (const s_ncell *c = D.cdt ? D.cdt->head : NULL; c; c = c->next) {
            if (!c->interior) continue;
            s_point p = {0}, v[4];
            for (int k = 0; k < 4; k++) v[k] = D.cdt->points.p[c->vertex_id[k]];
            if (fabs(signed_volume_tetra(v)) < 1e-12 * D.volume) continue;
            for (int k = 0; k < 4; k++)
                for (int a = 0; a < 3; a++)
                    p.coords[a] += 0.25 * v[k].coords[a];
            n++;
            if (!vor3d_domain_contains(&D, p)) n_out++;
        }
        int n_vout = 0;
        for (int k = 0; k < m.points.N; k++) n_vout += !vor3d_domain_contains(&D, m.points.p[k]);
        int n_dis = 0, n_q = 20000;
        for (int k = 0; k < n_q; k++) {
            s_point p;
            for (int a = 0; a < 3; a++) {
                double lo = D.bbox_min.coords[a], hi = D.bbox_max.coords[a];
                p.coords[a] = lo + (hi - lo) * (1.1 * rand() / (double)RAND_MAX - 0.05);
            }
            n_dis += vor3d_domain_contains(&D, p) != (point_in_trimesh(&m, p) != TEST_OUT);
        }
        int ok = n > 0 && n_out == 0 && n_vout == 0 && n_dis == 0;
        printf("%s: centroids %d of %d outside, vertices %d of %d outside, %d of %d disagree  %s\n",
               argv[i], n_out, n, n_vout, m.points.N, n_dis, n_q, ok ? "ok" : "FAIL");
        n_fail += !ok;
        free_vor3d_domain(&D);
        free_trimesh(&m);
    }
    return n_fail != 0;
}
