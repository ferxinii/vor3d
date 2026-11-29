/* Public vor3d API (vor3d.h): domain construction and queries, the diagram
 * entry point (clip routes in clip_convex.c / clip_cdt.c), diagram utilities. */
#include "vor3d.h"
#include "clip.h"
#include "dt.h"
#include "scplx.h"
#include "convh.h"
#include "trimesh.h"
#include "points.h"

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <stdbool.h>


bool vor3d_domain_is_valid(const s_vor3d_domain *d)
{
    if (!d || !trimesh_is_valid(&d->surface) || !convhull_is_valid(&d->convh))
        return false;
    return d->is_convex || (d->cdt && d->cdt->head != NULL);
}

void free_vor3d_domain(s_vor3d_domain *d)
{
    free_trimesh(&d->surface);
    if (d->cdt) { free_complex(d->cdt); free(d->cdt); }
    free_convhull(&d->convh);
    memset(d, 0, sizeof(s_vor3d_domain));
}


/* Domain with only the hull fields set (takes ownership of convh). */
static s_vor3d_domain domain_with_convh(s_convh convh)
{
    s_vor3d_domain d = { .convh = convh };
    s_point mn = convh.points.p[0], mx = convh.points.p[0];
    for (int i = 1; i < convh.points.N; i++) {
        s_point q = convh.points.p[i];
        if (q.x < mn.x) mn.x = q.x;
        if (q.y < mn.y) mn.y = q.y;
        if (q.z < mn.z) mn.z = q.z;
        if (q.x > mx.x) mx.x = q.x;
        if (q.y > mx.y) mx.y = q.y;
        if (q.z > mx.z) mx.z = q.z;
    }
    d.bbox_min = mn;
    d.bbox_max = mx;
    d.volume = volume_convhull(&convh);
    return d;
}

/* Convex domain from an owned hull: the surface is the hull's own triangles. */
static s_vor3d_domain domain_from_owned_convh(s_convh convh)
{
    if (!convhull_is_valid(&convh)) { free_convhull(&convh); return (s_vor3d_domain){0}; }
    s_vor3d_domain d = domain_with_convh(convh);
    d.surface = trimesh_from_arrays(convh.points.p, convh.points.N, convh.faces, convh.Nf);
    if (!trimesh_is_valid(&d.surface)) {
        fprintf(stderr, "vor3d_domain: hull is not a closed manifold\n");
        free_vor3d_domain(&d);
        return (s_vor3d_domain){0};
    }
    d.is_convex = true;
    return d;
}

s_vor3d_domain vor3d_domain_from_convh(const s_convh *convh)
{
    if (!convh || !convhull_is_valid(convh)) return (s_vor3d_domain){0};
    return domain_from_owned_convh(copy_convhull(convh));
}

s_vor3d_domain vor3d_domain_from_points(const s_points *points)
{
    if (!points || points->N < 4) return (s_vor3d_domain){0};
    s_convh convh;
    if (convhull_from_points(points, &convh) != 1) return (s_vor3d_domain){0};
    return domain_from_owned_convh(convh);
}


s_vor3d_domain vor3d_domain_from_trimesh(const s_vor3d_opts *opts, const s_trimesh *mesh)
{
    const double TOL = opts ? opts->tol_dup : 0.0;
    const bool keep_exterior = opts && opts->domain_store_exterior_tets;
    if (!mesh || !trimesh_is_valid(mesh)) return (s_vor3d_domain){0};

    /* The hull is needed by both clip routes: it IS the domain when convex, and
     * sizes the far auxiliary box / fast-rejects containment queries when not. */
    s_convh convh;
    if (convhull_from_points(&mesh->points, &convh) != 1) return (s_vor3d_domain){0};
    s_vor3d_domain d = domain_with_convh(convh);

    if (trimesh_is_convex(mesh)) {
        d.surface = copy_trimesh(mesh);
        if (!trimesh_is_valid(&d.surface)) { free_vor3d_domain(&d); return (s_vor3d_domain){0}; }
        d.is_convex = true;
        return d;
    }

    /* Non-convex: CDT of the interior. keep_exterior=0 returns only interior
     * tets; keep_exterior=1 returns the full convex-hull complex (interior +
     * exterior pockets flagged via nc->interior), which the clip treats
     * identically and which also supports exact walk-based point location. */
    d.cdt = malloc(sizeof *d.cdt);
    if (d.cdt) *d.cdt = keep_exterior ? tetrahedralize_domain_flagged(mesh, TOL)
                                      : tetrahedralize_interior_trimesh(mesh, TOL);
    if (!d.cdt || !d.cdt->head) {
        fprintf(stderr, "vor3d_domain_from_trimesh: tetrahedralization failed\n");
        free_vor3d_domain(&d);
        return (s_vor3d_domain){0};
    }

    double volume = 0.0;
    for (s_ncell *nc = d.cdt->head; nc; nc = nc->next) {
        if (!nc->interior) continue;              /* skip exterior pockets, if kept */
        s_point v[4];
        extract_vertices_ncell(d.cdt, nc, v);
        volume += fabs(signed_volume_tetra(v));
    }
    d.volume = volume;

    d.surface = copy_trimesh(mesh);
    if (!trimesh_is_valid(&d.surface)) { free_vor3d_domain(&d); return (s_vor3d_domain){0}; }
    return d;
}


bool vor3d_domain_contains(const s_vor3d_domain *d, s_point p, double tol_bdry)
{
    for (int a = 0; a < 3; a++)
        if (p.coords[a] < d->bbox_min.coords[a] || p.coords[a] > d->bbox_max.coords[a]) return false;
    e_geom_test t = test_point_in_convhull(&d->convh, p, tol_bdry);
    if (t == TEST_OUT) return false;
    if (d->is_convex) return t == TEST_IN || t == TEST_BOUNDARY;

    /* Non-convex: a walk that lands in a tet is conclusive (exact orientation
     * tests). With exterior pockets kept the complex is the whole hull, so a
     * walk that steps off it is conclusive too. The lean (interior-only)
     * complex is not convex, so there a walk can leave through a concavity
     * while p is inside: fall back to the winding number. */
    const s_ncell *nc = in_ncell_walk(d->cdt, p);
    if (nc) return nc->interior;
    if (d->cdt->has_exterior) return false;
    return point_in_trimesh_winding(&d->surface, p) == 1;
}


/* ---- Diagram ---- */

s_vdiagram vdiagram_from_seeds(const s_vor3d_opts *opts, const s_vor3d_domain *domain,
                               const s_points *seeds, const double *weights, int *out_kept_idx)
{
    const double TOL = opts ? opts->tol_dup : 0.0;
    bool merge_strays = opts && opts->diagram_merge_stray_components;
    const int n_in = (seeds && seeds->N > 0) ? seeds->N : 0;
    if (out_kept_idx) for (int i = 0; i < n_in; i++) out_kept_idx[i] = -1;
    if (n_in == 0 || !domain || !vor3d_domain_is_valid(domain))
        return (s_vdiagram){0};

    const bool convex = domain->is_convex;
    if (convex) merge_strays = false;       /* convex cells are always connected */

    if (out_kept_idx) for (int i = 0; i < n_in; i++) out_kept_idx[i] = i;

    s_scplx seed_dt = {0};
    int N = 0;
    s_cell_adjacency adj = {0};
    bool have_adj = false;
    s_vcell *vcells = NULL;

    if (!build_seed_dt(seeds, weights, domain->bbox_min, domain->bbox_max, TOL, opts, out_kept_idx,
                       &seed_dt, &N))
        goto fail;
    s_points real_seeds = { .N = N, .p = seed_dt.points.p };   /* real seeds packed first */

    if (!build_cell_adjacency(&seed_dt, N, &adj)) goto fail;
    have_adj = true;
    if (!cell_adjacency_is_symmetric(&adj))
        fprintf(stderr, "vdiagram_from_seeds: cell adjacency is not symmetric "
                        "(bug in build_cell_adjacency)\n");

    vcells = calloc((size_t)N, sizeof(s_vcell));
    if (!vcells) goto fail;
    if (convex) {
        if (!clip_convex_domain(&domain->convh, point_average(&domain->convh.points), &real_seeds, &seed_dt, &adj, vcells)) {
            for (int i = 0; i < N; i++) free_vcell(&vcells[i]);
            goto fail;
        }
    } else if (!clip_cdt_domain(domain, &real_seeds, &seed_dt, &adj,
                                merge_strays, vcells)) {
        goto fail;
    }

    s_vdiagram out = {0};
    out.seeds = copy_points(&real_seeds);
    if (!out.seeds.p) {
        for (int i = 0; i < N; i++) free_vcell(&vcells[i]);
        goto fail;
    }
    out.vcells = vcells;
    /* Transfer the combinatorial adjacency (index-aligned with the compacted
     * seeds) into the result; the per-cell duals are freed below. */
    out.adj_offset   = adj.offset;
    out.adj_neighbor = adj.neighbor;
    adj.offset = NULL; adj.neighbor = NULL;
    free_cell_adjacency(&adj);
    free_complex(&seed_dt);

    double sum = 0.0;
    for (int i = 0; i < N; i++) sum += vcells[i].volume;
    out.domain_volume = domain->volume;
    out.vol_rel_err   = (domain->volume - sum) / domain->volume;
    out.is_convex     = convex;
    return out;

fail:
    free(vcells);
    if (have_adj) free_cell_adjacency(&adj);
    if (seed_dt.head || seed_dt.points.p) free_complex(&seed_dt);
    if (out_kept_idx) for (int i = 0; i < n_in; i++) out_kept_idx[i] = -1;
    return (s_vdiagram){0};
}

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
