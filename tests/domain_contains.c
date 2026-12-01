/* vor3d_domain_contains on non-convex domains: the centroid of every interior tet is
 * inside, with and without the exterior tets stored. Not judged: slivers, whose
 * rounded centroid can be outside the domain.
 * Usage: domain_contains mesh.obj ... Built and run by CTest. Exit 0 = all pass. */

#include "vor3d.h"
#include "scplx.h"
#include <stdio.h>
#include <math.h>

int main(int argc, char **argv)
{
    int n_fail = argc < 2;
    for (int i = 1; i < argc; i++) {
        s_trimesh m = trimesh_from_obj(argv[i]);
        for (int keep = 0; keep < 2; keep++) {
            s_vor3d_opts opts = { .domain_store_exterior_tets = keep };
            s_vor3d_domain D = vor3d_domain_from_trimesh(&opts, &m);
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
                if (!vor3d_domain_contains(&D, p, 0)) n_out++;
            }
            int ok = n > 0 && n_out == 0;
            printf("%s, exterior stored %d: %d of %d outside  %s\n", argv[i], keep, n_out, n, ok ? "ok" : "FAIL");
            n_fail += !ok;
            free_vor3d_domain(&D);
        }
        free_trimesh(&m);
    }
    return n_fail != 0;
}
