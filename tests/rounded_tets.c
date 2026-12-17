/* Meshes whose constrained Delaunay tetrahedralization is right for the exact Steiner
 * points, but has tets that their rounding flattens or inverts. Swaps repair them,
 * except in slot_3, slot_4 and ushape, which also need moves of Steiner points. (No
 * mesh is known that neither repairs, so the failure in that case is not tested.)
 * cdt_thin_slot (1e-9 wide) instead has facets whose cavity fill must not have holes.
 * Checked on the stored coordinates, with and without the exterior tets: no interior
 * tet is flat, interior neighbours are on opposite sides of their common face, links
 * are mutual, the volume is the mesh's; and a diagram is built.
 * Usage: rounded_tets mesh.obj ... Built and run by CTest. Exit 0 = all pass. */

#include "vor3d.h"
#include "dt.h"
#include "gtests.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* Wrong interior tets and broken links; adds up the interior volume. */
static int count_errors(const s_scplx *C, double *volume)
{
    const s_point *p = C->points.p;
    int bad = 0;
    for (const s_ncell *c = C->head; c; c = c->next) {
        if (!c->interior) continue;
        s_point v[4];
        for (int k = 0; k < 4; k++) v[k] = p[c->vertex_id[k]];
        *volume += fabs(signed_volume_tetra(v));
        for (int k = 0; k < 4; k++) {
            s_point f[3];
            for (int q = 0, n = 0; q < 4; q++) if (q != k) f[n++] = v[q];
            int o = test_orientation(f, v[k]);
            if (o == 0) { bad++; break; }
            const s_ncell *d = c->opposite[k];
            if (!d || !d->interior) continue;
            int back = 0;
            for (int q = 0; q < 4; q++) {
                if (d->opposite[q] != c) continue;
                back++;
                if (test_orientation(f, p[d->vertex_id[q]]) != -o) bad++;
            }
            if (back != 1) bad++;
        }
    }
    return bad;
}

static int diagram_ok(const s_trimesh *m)
{
    s_vor3d_domain D = vor3d_domain_from_trimesh(NULL, m);
    s_point P[20];
    unsigned long long r = 88172645463325252ull;
    for (int i = 0; i < 20; i++)
        for (int a = 0; a < 3; a++) {
            r ^= r << 13; r ^= r >> 7; r ^= r << 17;
            double t = (double)(r >> 11) * 0x1p-53;
            P[i].coords[a] = D.bbox_min.coords[a] + t * (D.bbox_max.coords[a] - D.bbox_min.coords[a]);
        }
    s_points S = { 20, P };
    s_vdiagram vd = vdiagram_from_seeds(NULL, &D, &S, NULL, NULL);
    int ok = vdiagram_is_valid(&vd) && fabs(vdiagram_vol_rel_err(&vd)) < 1e-9;
    free_vdiagram(&vd);
    free_vor3d_domain(&D);
    return ok;
}

int main(int argc, char **argv)
{
    int n_fail = argc < 2;
    for (int i = 1; i < argc; i++) {
        s_trimesh m = trimesh_from_obj(argv[i]);
        if (!trimesh_is_valid(&m)) { printf("%s: cannot load\n", argv[i]); n_fail++; continue; }
        for (int keep = 0; keep < 2; keep++) {
            s_scplx C = cdt_tetrahedralize(&m, 0.0, keep);
            double vol = 0, V = volume_trimesh(&m);
            int bad = C.head ? count_errors(&C, &vol) : -1;
            int ok = bad == 0 && fabs(vol - V) < 1e-9 * fabs(V);
            printf("%s, exterior stored %d: %d errors  %s\n", argv[i], keep, bad, ok ? "ok" : "FAIL");
            n_fail += !ok;
            free_complex(&C);
        }
        if (!diagram_ok(&m)) { printf("%s: diagram  FAIL\n", argv[i]); n_fail++; }
        free_trimesh(&m);
    }
    return n_fail != 0;
}
