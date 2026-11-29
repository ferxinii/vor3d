// [ ] TODO Improve malloc of vertices, or check if i have reached VCELL_MAX_VERTICES to increase size as needed
#include "points.h"
#include "convh.h"
#include "scplx.h"
#include "vor3d.h"
#include "volsph.h"
#include "convh.h"
#include "./hlibs/dynarray.h"
#include <float.h>
#include <stdlib.h>
#include <stdio.h>
#include <assert.h>
#include <string.h>
#include <stdbool.h>



void free_vcell(s_vcell *c)
{
    for (int i = 0; i < c->N_pieces; i++) free_convhull(&c->pieces[i]);
    free(c->pieces);
    for (int i = 0; i < c->N_surface; i++) {
        free_trimesh(&c->surface[i].mesh);
        free(c->surface[i].nbr);
    }
    free(c->surface);
    memset(c, 0, sizeof(s_vcell));
}


/* Memory of vdiagram, printing, and other utilities. */
bool vdiagram_is_valid(const s_vdiagram *vd)
{
    return vd->vcells != NULL;
}

void free_vdiagram(s_vdiagram *vd)
{
    if (vd->vcells) {
        for (int i = 0; i < vd->seeds.N; i++) free_vcell(&vd->vcells[i]);
        free(vd->vcells);
    }
    free_points(&vd->seeds);
    free(vd->adj_offset);
    free(vd->adj_neighbor);
    memset(vd, 0, sizeof(s_vdiagram));
}

int vdiagram_find_cell(const s_vdiagram *vd, s_point x, double tol_bdry)
{
    for (int ii=0; ii<vd->seeds.N; ii++) {
        for (int p = 0; p < vd->vcells[ii].N_pieces; p++) {
            e_geom_test test = test_point_in_convhull(&vd->vcells[ii].pieces[p], x, tol_bdry);
            if (test == TEST_DEGENERATE || test == TEST_ERROR) fprintf(stderr, "vdiagram_find_cell: TEST_DEGENERATE or TEST_ERROR. Continuing.\n");
            if (test == TEST_IN || test == TEST_BOUNDARY) return ii;
        }
    }
    return -1;
}
