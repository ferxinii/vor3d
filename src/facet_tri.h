/* Exact triangulation of one facet (planar, or nearly planar after rounding)
 * given by its boundary loops, holes allowed, no vertex added (theory in
 * facet_tri.c). Private. */
#ifndef VOR3D_FACET_TRI_H
#define VOR3D_FACET_TRI_H

#include "points.h"

typedef enum {
    FT_OK = 0,
    FT_BADINPUT,   /* nloop < 1, a loop with < 3 entries or an id outside [0, nv) */
    FT_NOVIEW,     /* no candidate view shows the loops as simple disjoint polygons */
    FT_NOMEM,
    FT_BUG         /* no bridge / no ear / flip bound exceeded: a loop against the region
                      orientation, or a bug (impossible for consistent loops) */
} e_ft_status;

/* Number of triangles of a facet with m loop entries in nloop loops. */
#define FACET_TRI_NTRI(m, nloop) ((m) + 2 * (nloop) - 4)

/* Triangulates the region left of the loops: loop k is lv[loff[k]..loff[k+1]),
 * ids into V[0..nv). A vertex used twice (touching loops) must be passed by the
 * loops so that its region wedges are disjoint. Writes FACET_TRI_NTRI(loff[nloop], nloop) triangles to tri
 * (3 ids each, oriented like the loops). The result depends only on the
 * coordinates (equal coordinates: on the ids), not on the rotation, order or
 * orientation of the loops. *nflip (may be NULL): Lawson flips made.
 * Returns an e_ft_status. */
int facet_triangulate(const s_point *V, int nv, int nloop, const int *loff, const int *lv,
                      int *tri, int *nflip);

/* Message for an e_ft_status (a phrase about the facet). */
const char *facet_tri_status_name(int st);

#endif
