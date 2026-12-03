#ifndef VOR3D_DT_PREDSEAM_H
#define VOR3D_DT_PREDSEAM_H

/* Library-internal predicate seam for the DT builder.
 *
 * Every topological decision in the builder goes through orient3d / insphere.
 * These two helpers are the single point where that computation is selected:
 *   - default (s->exact_ids == 0): coordinate predicates on s->points.p[].
 *   - exact  (s->exact_ids == 1, CDT builds): the id-keyed indirect predicates
 *     from geometry's gtests_implicit.h, resolved against s->pred_reg.
 *
 * Both take scplx point INDICES (a,b,c,d,e); the exact path feeds them
 * straight to itest_*, the default path dereferences s->points.p[].  Kept as
 * static inline in a private header so dt.c and scplx.c share one definition
 * (the point-location walk in scplx.c needs the same seam) without an extra
 * translation unit; unused-in-a-TU does not warn for static inline.
 *
 * This header is PRIVATE to the library -- do not install / expose it.
 *
 * SIGN CONVENTIONS (load-bearing):
 *   dtp_orient   returns the sign of orient3d(a,b,c,d) in Shewchuk's
 *                test_orientation convention (the builder's existing one).
 *   dtp_insphere returns -1 when e is OUTSIDE circumsphere(a,b,c,d), +1 when
 *                INSIDE, 0 when ON -- i.e. test_insphere's convention, which
 *                are_locally_delaunay reads as "in1 == -1 => locally Delaunay".
 *
 * Two convention facts drive the exact branch below:
 *   (1) genericPoint::orient3D == -Shewchuk orient3d (OPPOSITE sign).  So the
 *       exact dtp_orient NEGATES itest_orient3d to match test_orientation.
 *   (2) test_insphere is orientation-dependent relative to the itest insphere:
 *         test_insphere(a,b,c,d,e) == sign(itest_orient3d(a,b,c,d)) * itest_insphere(a,b,c,d,e)
 *       (test_insphere == +itest_insphere for itest-positive tets, -itest_insphere
 *       for itest-negative ones).  A plain negation would be correct ONLY if the
 *       builder guaranteed a fixed tet orientation; it does not, so the exact
 *       dtp_insphere folds in the orientation sign explicitly.  It uses the
 *       SoS (never-0) perturbed insphere, so on cocircular inputs it returns a
 *       consistent nonzero sign instead of 0.  Its tie-break is the same
 *       perturbation as insphere_sos in dt.c (default path).
 *
 * NOTE (Appendix A / determine_case): the exact determine_case mirror uses
 * itest_orient3d DIRECTLY and returns a CASE enum from RELATIVE sign comparisons
 * only, which are invariant under the global sign flip in (1) -- so it is
 * correct regardless of the orient parity and does NOT need the negation here.
 * Sites that consume an orientation sign at face value (the walk, flip44 gate,
 * are_locally_delaunay flat-check, the p-on-edge test) DO go through this seam
 * and get the test_orientation convention.
 */

#include "scplx.h"           /* s_scplx, s_point (via points.h) */
#include "gtests.h"          /* test_orientation, test_insphere */
#include "gtests_implicit.h" /* itest_orient3d, itest_orient3d_dd, itest_perturbed_insphere */
#include "predicates_basic.h" /* orient3d_dd */

/* Translate a scplx-local vertex id to a pred_reg registry id.  Identity
 * for the global CDT DT (l2g_ids == NULL); for the local cavity DTs it maps
 * local ids (sentinels 0..3 -> scratch registry slots, real 4+i -> global id).*/
static inline int dtp_g(const s_scplx *s, int id)
{
    return s->l2g_ids ? s->l2g_ids[id] : id;
}

/* orient3d sign of d vs plane(a,b,c).  Args are scplx point indices. */
static inline int dtp_orient(const s_scplx *s, int a, int b, int c, int d)
{
    if (s->exact_ids)   /* genericPoint::orient3D == -Shewchuk orient3d */
        return -itest_orient3d(s->pred_reg, dtp_g(s,a), dtp_g(s,b), dtp_g(s,c), dtp_g(s,d));
    const s_point *p = s->points.p;
    return test_orientation((s_point[3]){ p[a], p[b], p[c] }, p[d]);
}

/* sign det3(a-b, c-d, e-f), as orient3d_dd.  Args are scplx point indices. */
static inline int dtp_dd(const s_scplx *s, int a, int b, int c, int d, int e, int f)
{
    if (s->exact_ids)
        return itest_orient3d_dd(s->pred_reg, dtp_g(s,a), dtp_g(s,b), dtp_g(s,c),
                                 dtp_g(s,d), dtp_g(s,e), dtp_g(s,f));
    const s_point *p = s->points.p;
    return orient3d_dd(p[a].x,p[a].y,p[a].z, p[b].x,p[b].y,p[b].z, p[c].x,p[c].y,p[c].z,
                       p[d].x,p[d].y,p[d].z, p[e].x,p[e].y,p[e].z, p[f].x,p[f].y,p[f].z);
}

/* dtp_insphere with o_abcd = dtp_orient(a,b,c,d) given by the caller (the
 * exact path folds it in instead of recomputing it; the default path ignores it). */
static inline int dtp_insphere_o(const s_scplx *s, int a, int b, int c, int d, int e, int o_abcd)
{
    if (s->exact_ids) {
        /* test_insphere == sign(itest_orient3d(a,b,c,d)) * itest_insphere(a,b,c,d,e),
         * and itest_orient3d == -o_abcd.  Use the SoS (never-0) perturbed insphere. */
        int r = itest_perturbed_insphere(s->pred_reg, dtp_g(s,a), dtp_g(s,b), dtp_g(s,c),
                                         dtp_g(s,d), dtp_g(s,e));
        return (o_abcd > 0) ? -r : r;   /* o_abcd == 0 only on a flat tet (excluded upstream) */
    }
    const s_point *p = s->points.p;
    return test_insphere((s_point[4]){ p[a], p[b], p[c], p[d] }, p[e]);
}

/* insphere of e vs circumsphere(a,b,c,d).  Args are scplx point indices.
 * -1 outside, +1 inside, 0 on (default path only; exact path never returns 0). */
static inline int dtp_insphere(const s_scplx *s, int a, int b, int c, int d, int e)
{
    return dtp_insphere_o(s, a, b, c, d, e, s->exact_ids ? dtp_orient(s, a, b, c, d) : 0);
}

/* Exact point-in-triangle (-1 OUT, 0 BND, +1 IN); ids are scplx-local. */
static inline int dtp_point_in_triangle(const s_scplx *s, int p, int a, int b, int c)
{
    return itest_point_in_triangle(s->pred_reg, dtp_g(s,p), dtp_g(s,a), dtp_g(s,b), dtp_g(s,c));
}

/* Exact closed-segment cross of coplanar s1-s2 and p-q; ids are scplx-local. */
static inline int dtp_segments_cross(const s_scplx *s, int s1, int s2, int p, int q)
{
    return itest_segments_cross(s->pred_reg, dtp_g(s,s1), dtp_g(s,s2), dtp_g(s,p), dtp_g(s,q));
}

#endif /* VOR3D_DT_PREDSEAM_H */
