/* Public vor3d API (vor3d.h): domain construction and queries, the diagram
 * entry point (clip routes in clip_convex.c / clip_cdt.c), diagram utilities. */
#include "vor3d.h"
#include "clip.h"
#include "dt.h"
#include "scplx.h"
#include "convh.h"
#include "trimesh.h"
#include "points.h"
#include "predicates_lp.h"
#include "predicates_lp_power.h"
#include "predicates_basic.h"
#include "hlibs/UF.h"

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <stdbool.h>


bool vor3d_domain_is_valid(const s_vor3d_domain *d)
{
    if (!d || !trimesh_is_valid(&d->surface) || !convhull_is_valid(&d->convh))
        return false;
    return d->is_convex || (d->cdt && d->cdt->head != NULL && d->grid.label != NULL && d->regions);
}

void free_vor3d_domain(s_vor3d_domain *d)
{
    free_trimesh(&d->surface);
    if (d->cdt) { free_complex(d->cdt); free(d->cdt); }
    domain_regions_free(d->regions);
    trimesh_inside_grid_free(&d->grid);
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

    /* Non-convex: tetrahedralization of the interior, for the clip, and its boundary regions. */
    int *steiner_edge = NULL;
    d.cdt = malloc(sizeof *d.cdt);
    if (d.cdt) *d.cdt = cdt_tetrahedralize_with_steiner_edges(mesh, TOL, false, true, &steiner_edge);
    if (!d.cdt || !d.cdt->head) {
        fprintf(stderr, "vor3d_domain_from_trimesh: tetrahedralization failed\n");
        free_vor3d_domain(&d);
        return (s_vor3d_domain){0};
    }
    d.regions = domain_regions_build(mesh, d.cdt, steiner_edge);
    free(steiner_edge);
    if (!d.regions) {
        fprintf(stderr, "vor3d_domain_from_trimesh: boundary regions failed\n");
        free_vor3d_domain(&d);
        return (s_vor3d_domain){0};
    }

    double volume = 0.0;
    for (s_ncell *nc = d.cdt->head; nc; nc = nc->next) {
        if (!nc->interior) continue;
        s_point v[4];
        extract_vertices_ncell(d.cdt, nc, v);
        volume += fabs(signed_volume_tetra(v));
    }
    d.volume = volume;

    d.surface = copy_trimesh(mesh);
    if (!trimesh_is_valid(&d.surface)) { free_vor3d_domain(&d); return (s_vor3d_domain){0}; }

    /* Classification grid of the input surface, for vor3d_domain_contains. */
    if (!trimesh_inside_grid_build(&d.surface, 128, &d.grid)) {
        fprintf(stderr, "vor3d_domain_from_trimesh: inside grid build failed\n");
        free_vor3d_domain(&d);
        return (s_vor3d_domain){0};
    }
    return d;
}


/* ---- Boundary regions of a non-convex domain ---- */

/* Faces abc and abd (shared edge ab) continue each other in one plane: coplanar,
 * c and d on opposite sides of ab, seen in a coordinate plane where abc is not flat. */
static bool faces_continue_flat(s_point a, s_point b, s_point c, s_point d)
{
    if (orient3d(a.x,a.y,a.z, b.x,b.y,b.z, c.x,c.y,c.z, d.x,d.y,d.z) != 0) return false;
    for (int k = 0; k < 3; k++) {
        int u = (k + 1) % 3, v = (k + 2) % 3;
        int oc = orient2d(a.coords[u],a.coords[v], b.coords[u],b.coords[v], c.coords[u],c.coords[v]);
        if (oc == 0) continue;
        return orient2d(a.coords[u],a.coords[v], b.coords[u],b.coords[v], d.coords[u],d.coords[v]) == -oc;
    }
    return false;   /* abc is a degenerate triangle */
}

/* CDT vertex v lies on input face f (corners of f in DT ids: F + 4). A Steiner
 * point lies on f iff both ends of its input edge are corners of f. */
static bool vertex_on_input_face(const s_trimesh *m, const int *steiner_edge, int f, int v)
{
    const int *F = m->faces + 3 * f;
    int nin = m->points.N;
    if (v < nin + 4) return F[0] == v - 4 || F[1] == v - 4 || F[2] == v - 4;
    const int *e = steiner_edge + 2 * (v - nin - 4);
    int hit = 0;
    for (int k = 0; k < 3; k++) hit += (F[k] == e[0] - 4) + (F[k] == e[1] - 4);
    return hit == 2;
}

static int cmp_row3(const void *a, const void *b)
{
    const int *x = a, *y = b;
    for (int k = 0; k < 3; k++) if (x[k] != y[k]) return (x[k] > y[k]) - (x[k] < y[k]);
    return 0;
}

static void sort3(int *v)
{
    int t;
    if (v[0] > v[1]) { t = v[0]; v[0] = v[1]; v[1] = t; }
    if (v[1] > v[2]) { t = v[1]; v[1] = v[2]; v[2] = t; }
    if (v[0] > v[1]) { t = v[0]; v[0] = v[1]; v[1] = t; }
}

s_domain_regions *domain_regions_build(const s_trimesh *m, const s_scplx *cdt, const int *steiner_edge)
{
    const int nv = m->points.N, nf = m->Nf;
    s_domain_regions *R = calloc(1, sizeof *R);
    int *parent = malloc(sizeof(int) * (size_t)nf), *rank = malloc(sizeof(int) * (size_t)nf);
    int *vf_off = calloc((size_t)nv + 1, sizeof(int)), *vf = malloc(sizeof(int) * (size_t)(3 * nf));
    int *first = malloc(sizeof(int) * (size_t)nv);
    int *erow = NULL;
    bool ok = false;
    if (!R || !parent || !rank || !vf_off || !vf || !first) goto done;
    R->N_input = nv;
    R->face_region = malloc(sizeof(int) * (size_t)nf);
    R->corner = calloc((size_t)nv, 1);
    if (!R->face_region || !R->corner) goto done;

    /* Regions: union faces across edges where they continue flat (exact). */
    UF_initialize(nf, parent, rank);
    for (int f = 0; f < nf; f++)
        for (int j = 0; j < 3; j++) {
            int g = m->adjacency[3*f + j];
            if (g <= f) continue;
            int a = m->faces[3*f + (j+1)%3], b = m->faces[3*f + (j+2)%3], c = m->faces[3*f + j];
            int d = m->faces[3*g] + m->faces[3*g+1] + m->faces[3*g+2] - a - b;
            const s_point *P = m->points.p;
            if (faces_continue_flat(P[a], P[b], P[c], P[d])) UF_union(f, g, parent, rank);
        }
    R->N_regions = UF_count_sets_and_label(nf, parent, R->face_region);

    /* Corners, and the faces around each input vertex (CSR). */
    for (int v = 0; v < nv; v++) first[v] = -1;
    for (int f = 0; f < nf; f++)
        for (int k = 0; k < 3; k++) {
            int v = m->faces[3*f + k], r = R->face_region[f];
            if (first[v] < 0) first[v] = r;
            else if (first[v] != r) R->corner[v] = 1;
            vf_off[v + 1]++;
        }
    for (int v = 0; v < nv; v++) vf_off[v + 1] += vf_off[v];
    for (int v = 0; v < nv; v++) first[v] = vf_off[v];
    for (int f = 0; f < nf; f++)
        for (int k = 0; k < 3; k++) vf[first[m->faces[3*f + k]]++] = f;

    /* Boundary CDT faces: each lies in exactly one input face, found from the
     * faces around one of its vertices (an input vertex, else a Steiner point's
     * edge end). */
    int nb = 0;
    for (const s_ncell *nc = cdt->head; nc; nc = nc->next)
        if (nc->interior)
            for (int f = 0; f < 4; f++) nb += !nc->opposite[f] || !nc->opposite[f]->interior;
    R->bface = malloc(sizeof(int) * (size_t)(4 * nb + 1));
    erow = malloc(sizeof(int) * (size_t)(9 * nb + 1));
    if (!R->bface || !erow) goto done;
    for (const s_ncell *nc = cdt->head; nc; nc = nc->next) {
        if (!nc->interior) continue;
        for (int f = 0; f < 4; f++) {
            if (nc->opposite[f] && nc->opposite[f]->interior) continue;
            int t[3], n = 0;
            for (int k = 0; k < 4; k++) if (k != f) t[n++] = nc->vertex_id[k];
            sort3(t);
            int p = t[0] < nv + 4 ? t[0] - 4 : steiner_edge[2 * (t[0] - nv - 4)] - 4;
            int in = -1;
            for (int q = vf_off[p]; q < vf_off[p + 1] && in < 0; q++) {
                int g = vf[q];
                if (vertex_on_input_face(m, steiner_edge, g, t[0]) &&
                    vertex_on_input_face(m, steiner_edge, g, t[1]) &&
                    vertex_on_input_face(m, steiner_edge, g, t[2])) in = g;
            }
            if (in < 0) {
                fprintf(stderr, "domain_regions_build: boundary face (%d, %d, %d) lies in no input face\n",
                        t[0], t[1], t[2]);
                goto done;
            }
            int *row = R->bface + 4 * R->N_bface++;
            row[0] = t[0]; row[1] = t[1]; row[2] = t[2]; row[3] = R->face_region[in];
        }
    }
    qsort(R->bface, (size_t)R->N_bface, sizeof(int[4]), cmp_row3);

    /* Boundary CDT edges: a crease iff the boundary faces around it differ in region. */
    for (int i = 0; i < R->N_bface; i++) {
        const int *t = R->bface + 4 * i;
        int e[3][2] = { { t[0], t[1] }, { t[0], t[2] }, { t[1], t[2] } };
        for (int k = 0; k < 3; k++) {
            int *row = erow + 3 * (3 * i + k);
            row[0] = e[k][0]; row[1] = e[k][1]; row[2] = t[3];
        }
    }
    qsort(erow, (size_t)(3 * R->N_bface), sizeof(int[3]), cmp_row3);
    R->bedge = erow;
    erow = NULL;
    for (int i = 0, n = 3 * R->N_bface; i < n; ) {
        int j = i + 1;
        while (j < n && R->bedge[3*j] == R->bedge[3*i] && R->bedge[3*j+1] == R->bedge[3*i+1]) j++;
        int *row = R->bedge + 3 * R->N_bedge++;
        int crease = R->bedge[3*(j-1)+2] != R->bedge[3*i+2];   /* rows sorted by region */
        row[0] = R->bedge[3*i]; row[1] = R->bedge[3*i+1]; row[2] = crease;
        i = j;
    }
    int *shrunk = realloc(R->bedge, sizeof(int) * (size_t)(3 * R->N_bedge + 1));
    if (shrunk) R->bedge = shrunk;

    /* Steiner points on a crease: ends of crease edges (they lie on input edges). */
    R->N_steiner = cdt->points.N - nv - 4;
    if (R->N_steiner > 0 && !(R->steiner_crease = calloc((size_t)R->N_steiner, 1))) goto done;
    for (int i = 0; i < R->N_bedge; i++) {
        const int *row = R->bedge + 3 * i;
        for (int k = 0; k < 2 && row[2]; k++)
            if (row[k] >= nv + 4) R->steiner_crease[row[k] - nv - 4] = 1;
    }
    ok = true;

done:
    free(parent); free(rank); free(vf_off); free(vf); free(first); free(erow);
    if (!ok) { domain_regions_free(R); return NULL; }
    return R;
}

void domain_regions_free(s_domain_regions *R)
{
    if (!R) return;
    free(R->face_region); free(R->corner); free(R->bface); free(R->bedge); free(R->steiner_crease);
    free(R);
}

int domain_face_region(const s_domain_regions *R, int a, int b, int c)
{
    int key[3] = { a, b, c };
    sort3(key);
    const int *row = bsearch(key, R->bface, (size_t)R->N_bface, sizeof(int[4]), cmp_row3);
    return row ? row[3] : -1;
}

int domain_edge_kind(const s_domain_regions *R, int a, int b)
{
    int key[2] = { a < b ? a : b, a < b ? b : a };
    const int *row = bsearch(key, R->bedge, (size_t)R->N_bedge, sizeof(int[3]), cmp_edge_ab);
    return row ? row[2] : -1;
}


bool vor3d_domain_contains(const s_vor3d_domain *d, s_point p)
{
    for (int a = 0; a < 3; a++)
        if (p.coords[a] < d->bbox_min.coords[a] || p.coords[a] > d->bbox_max.coords[a]) return false;
    /* Exact on the input surface (convex: its hull); a point on it is inside. */
    e_geom_test t = d->is_convex ? test_point_in_convhull(&d->convh, p, 0)
                                 : point_in_trimesh_grid(&d->grid, &d->surface, p);
    return t == TEST_IN || t == TEST_BOUNDARY;
}


/* ---- Diagram ---- */

/* Kept cells wanted by the per-input-seed mask want (seed i is slot kept[i], -1
 * dropped); NULL on no memory. */
static bool *wanted_kept_cells(const bool *want, const int *kept, int n_in, int N)
{
    bool *w = calloc((size_t)(N > 0 ? N : 1), sizeof(bool));
    if (!w) return NULL;
    for (int i = 0; i < n_in; i++)
        if (want[i] && kept[i] >= 0) w[kept[i]] = true;
    return w;
}

/* Every cell not wanted becomes empty: no pieces, volume 0, no surface. */
static void empty_unwanted_cells(s_vcell *vcells, const bool *wanted, int N)
{
    for (int i = 0; i < N; i++)
        if (!wanted[i]) { free_vcell(&vcells[i]); vcells[i].seed_id = i; }
}

s_vdiagram vdiagram_from_seeds(const s_vor3d_opts *opts, const s_vor3d_domain *domain,
                               const s_points *seeds, const double *weights, int *out_kept_idx)
{
    const double TOL = opts ? opts->tol_dup : 0.0;
    bool merge_strays = opts && opts->diagram_merge_stray_components;
    const bool skip_surfaces = opts && opts->diagram_skip_cell_surfaces;
    const bool *want = opts ? opts->diagram_want_cells : NULL;
    const int n_in = (seeds && seeds->N > 0) ? seeds->N : 0;
    if (out_kept_idx) for (int i = 0; i < n_in; i++) out_kept_idx[i] = -1;
    if (n_in == 0 || !domain || !vor3d_domain_is_valid(domain))
        return (s_vdiagram){0};

    const bool convex = domain->is_convex;
    if (convex) merge_strays = false;       /* convex cells are always connected */

    /* The mask is by input seed: it needs the kept slots even when the caller does not. */
    int *own_kept = want && !out_kept_idx ? malloc(sizeof(int) * (size_t)n_in) : NULL;
    if (want && !out_kept_idx && !own_kept) return (s_vdiagram){0};
    int *kept = out_kept_idx ? out_kept_idx : own_kept;
    if (kept) for (int i = 0; i < n_in; i++) kept[i] = i;

    s_scplx seed_dt = {0};
    int N = 0;
    s_cell_adjacency adj = {0};
    bool have_adj = false;
    s_vcell *vcells = NULL;
    int *moved_off = NULL;
    s_moved_tet *moved = NULL;
    struct vdiagram_locate *loc = NULL;
    bool *wanted = NULL;                         /* by kept seed; NULL = every cell */

    if (!build_seed_dt(seeds, weights, domain->bbox_min, domain->bbox_max, TOL, kept,
                       &seed_dt, &N))
        goto fail;
    s_points real_seeds = { .N = N, .p = seed_dt.points.p };   /* real seeds packed first */
    if (want && !(wanted = wanted_kept_cells(want, kept, n_in, N))) goto fail;

    if (!build_cell_adjacency(&seed_dt, N, &adj)) goto fail;
    have_adj = true;
    if (!cell_adjacency_is_symmetric(&adj))
        fprintf(stderr, "vdiagram_from_seeds: cell adjacency is not symmetric "
                        "(bug in build_cell_adjacency)\n");

    vcells = calloc((size_t)N, sizeof(s_vcell));
    if (!vcells) goto fail;
    if (convex) {
        if (!clip_convex_domain(&domain->convh, point_average(&domain->convh.points), &real_seeds, &seed_dt, &adj,
                                skip_surfaces, wanted, vcells)) {
            for (int i = 0; i < N; i++) free_vcell(&vcells[i]);
            goto fail;
        }
    } else if (!clip_cdt_domain(domain, &real_seeds, &seed_dt, &adj,
                                merge_strays, skip_surfaces, wanted, vcells, &moved_off, &moved)) {
        goto fail;
    }

    /* Point location data: the kept seeds' weights and the merged tets. */
    if (seed_dt.weights || moved_off) {
        loc = calloc(1, sizeof *loc);
        if (loc && seed_dt.weights && (loc->weights = malloc(sizeof(double) * (size_t)N)))
            memcpy(loc->weights, seed_dt.weights, sizeof(double) * (size_t)N);
        if (!loc || (seed_dt.weights && !loc->weights)) {
            for (int i = 0; i < N; i++) free_vcell(&vcells[i]);
            goto fail;
        }
        loc->moved_off = moved_off; moved_off = NULL;
        loc->moved     = moved;     moved = NULL;
    }

    s_vdiagram out = {0};
    out.seeds = copy_points(&real_seeds);
    if (!out.seeds.p) {
        for (int i = 0; i < N; i++) free_vcell(&vcells[i]);
        goto fail;
    }
    out.loc = loc;
    out.vcells = vcells;
    /* Transfer the combinatorial adjacency (index-aligned with the compacted
     * seeds) into the result; the per-cell duals are freed below. */
    out.adj_offset   = adj.offset;
    out.adj_neighbor = adj.neighbor;
    adj.offset = NULL; adj.neighbor = NULL;
    free_cell_adjacency(&adj);
    free_complex(&seed_dt);

    out.domain_volume = domain->volume;
    out.is_convex     = convex;
    if (wanted) empty_unwanted_cells(vcells, wanted, N);
    out.wanted = wanted;
    free(own_kept);
    return out;

fail:
    free(wanted); free(own_kept);
    free(vcells);
    free(moved_off); free(moved);
    if (loc) { free(loc->weights); free(loc->moved_off); free(loc->moved); free(loc); }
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

double vdiagram_vol_rel_err(const s_vdiagram *vd)
{
    double sum = 0.0;
    for (int i = 0; i < vd->seeds.N; i++) {
        if (vd->wanted && !vd->wanted[i]) return NAN;
        sum += vd->vcells[i].volume;
    }
    return (vd->domain_volume - sum) / vd->domain_volume;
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
    free(vd->wanted);
    if (vd->loc) {
        free(vd->loc->weights);
        free(vd->loc->moved_off);
        free(vd->loc->moved);
        free(vd->loc);
    }
    memset(vd, 0, sizeof(s_vdiagram));
}

/* sign(pow_j(x) - pow_i(x)) for seeds i, j; exact. */
static int power_cmp(const s_vdiagram *vd, const double *w, s_point x, int i, int j)
{
    s_point si = vd->seeds.p[i], sj = vd->seeds.p[j];
    return w ? power_lp2_feasible_T0_T1_S(x.x,x.y,x.z, si.x,si.y,si.z, sj.x,sj.y,sj.z, w[i], w[j])
             : lp2_feasible_T0_T1_S(x.x,x.y,x.z, si.x,si.y,si.z, sj.x,sj.y,sj.z);
}

/* x inside the closed tet t (any orientation); exact. */
static bool in_tet(const s_moved_tet *t, s_point x)
{
    const s_point *v = t->v;
    int o = orient3d(v[0].x,v[0].y,v[0].z, v[1].x,v[1].y,v[1].z, v[2].x,v[2].y,v[2].z, v[3].x,v[3].y,v[3].z);
    if (o == 0) return false;
    for (int f = 0; f < 4; f++) {
        s_point q[4] = { v[0], v[1], v[2], v[3] };
        q[f] = x;
        int s = orient3d(q[0].x,q[0].y,q[0].z, q[1].x,q[1].y,q[1].z, q[2].x,q[2].y,q[2].z, q[3].x,q[3].y,q[3].z);
        if (s == -o) return false;
    }
    return true;
}

int vdiagram_find_cell(const s_vor3d_domain *domain, const s_vdiagram *vd, s_point x)
{
    if (vd->seeds.N <= 0 || !vor3d_domain_contains(domain, x)) return -1;
    const double *w = vd->loc ? vd->loc->weights : NULL;
    /* Nearest power seed: greedy descent over the Delaunay adjacency. A cell is
     * the intersection of its neighbours' half-spaces, so a local minimum is the
     * global one; each move is strictly closer, so the walk ends. */
    int i = 0;
    for (bool moved = true; moved; ) {
        moved = false;
        for (int k = vd->adj_offset[i]; k < vd->adj_offset[i+1]; k++) {
            int j = vd->adj_neighbor[k];
            if (power_cmp(vd, w, x, i, j) < 0) { i = j; moved = true; break; }
        }
    }
    /* Parts of cell i merged into another cell. A masked clip lists every part
     * merged into or out of a wanted cell, and gives no other part a wanted owner. */
    if (vd->loc && vd->loc->moved_off)
        for (int k = vd->loc->moved_off[i]; k < vd->loc->moved_off[i+1]; k++)
            if (in_tet(&vd->loc->moved[k], x)) { i = vd->loc->moved[k].owner; break; }
    return vd->wanted && !vd->wanted[i] ? VDIAGRAM_CELL_UNWANTED : i;
}
