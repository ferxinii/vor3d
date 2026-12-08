/* cdt_tetrahedralize_with_steiner_edges with collapse_steiner, against the same call without it:
 *   - fewer tets (every mesh given has Steiner points that can go);
 *   - no flat tet, neighbours mutual, the two tets on a face on opposite sides of it (exact);
 *   - interior volume = mesh volume and the same boundary area, within 1e-12 of the
 *     mesh size (to its power 3, 2);
 *   - the diagram of up to 200 seeds in the domain is the same on both: same neighbours,
 *     cell volumes within 1e-12 of the domain volume.
 * Usage: steiner_collapse mesh.obj ... Exit 0 = all pass. */
#include "vor3d.h"
#include "dt.h"
#include "clip.h"
#include "gtests.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static int n_fail = 0;
#define CHECK(c, ...) do { if (!(c)) { n_fail++; printf("  FAIL: " __VA_ARGS__); printf("\n"); } } while (0)

static unsigned long long rs = 0x9E3779B97F4A7C15ULL;
static double u01(void)
{
    rs = rs * 6364136223846793005ULL + 1442695040888963407ULL;
    return (double)(rs >> 11) / 9007199254740992.0;
}

static int cmp_int(const void *a, const void *b)
{
    int x = *(const int *)a, y = *(const int *)b;
    return (x > y) - (x < y);
}

/* Side of face k of c on which vertex v lies (exact). */
static int face_side(const s_scplx *C, const s_ncell *c, int k, int v)
{
    s_point q[3];
    for (int i = 0, n = 0; i < 4; i++) if (i != k) q[n++] = C->points.p[c->vertex_id[i]];
    return test_orientation(q, C->points.p[v]);
}

/* Checks the complex; sets its volume and boundary area. */
static void check_complex(const s_scplx *C, const char *name, double *vol, double *area)
{
    int n_flat = 0, n_nb = 0, n_side = 0;
    *vol = *area = 0.0;
    for (const s_ncell *c = C->head; c; c = c->next) {
        s_point p[4];
        for (int k = 0; k < 4; k++) p[k] = C->points.p[c->vertex_id[k]];
        if (test_orientation(p, p[3]) == 0) n_flat++;
        *vol += fabs(signed_volume_tetra(p));
        for (int k = 0; k < 4; k++) {
            const s_ncell *o = c->opposite[k];
            if (!o) {
                s_point q[3];
                for (int i = 0, n = 0; i < 4; i++) if (i != k) q[n++] = p[i];
                *area += 0.5 * norm(cross_prod(subtract_points(q[1], q[0]), subtract_points(q[2], q[0])));
                continue;
            }
            int back = -1, shared = 0;
            for (int j = 0; j < 4; j++) if (o->opposite[j] == c) back = j;
            for (int i = 0; i < 4; i++)
                for (int j = 0; i != k && j < 4; j++) shared += c->vertex_id[i] == o->vertex_id[j];
            if (back < 0 || shared != 3) { n_nb++; continue; }
            if (face_side(C, c, k, o->vertex_id[back]) * face_side(C, c, k, c->vertex_id[k]) >= 0) n_side++;
        }
    }
    CHECK(n_flat == 0, "%s: %d flat tets", name, n_flat);
    CHECK(n_nb == 0, "%s: %d bad neighbour links", name, n_nb);
    CHECK(n_side == 0, "%s: %d overlapping tet pairs", name, n_side);
}

static void compare_diagrams(const s_trimesh *m, const char *name)
{
    const s_vor3d_opts opts = { .tol_dup = 0.0 };
    s_vor3d_domain dc = vor3d_domain_from_trimesh(&opts, m);   /* with the collapse */
    s_vor3d_domain dk = vor3d_domain_from_trimesh(&opts, m);   /* CDT put back below */
    CHECK(vor3d_domain_is_valid(&dc) && vor3d_domain_is_valid(&dk) && !dc.is_convex, "%s: domain", name);
    if (!vor3d_domain_is_valid(&dc) || !vor3d_domain_is_valid(&dk) || dc.is_convex) goto out_domains;
    free_complex(dk.cdt);
    domain_regions_free(dk.regions);
    int *se = NULL;
    *dk.cdt = cdt_tetrahedralize_with_steiner_edges(m, opts.tol_dup, false, false, &se);
    dk.regions = domain_regions_build(m, dk.cdt, se);
    free(se);
    CHECK(dk.cdt->N_ncells > dc.cdt->N_ncells, "%s: domain tets %d -> %d", name,
          dk.cdt->N_ncells, dc.cdt->N_ncells);

    s_points seeds = { .N = 0, .p = malloc(200 * sizeof(s_point)) };
    for (int tries = 0; seeds.N < 200 && tries < 100000; tries++) {
        s_point x;
        for (int k = 0; k < 3; k++)
            x.coords[k] = dc.bbox_min.coords[k] + u01() * (dc.bbox_max.coords[k] - dc.bbox_min.coords[k]);
        if (vor3d_domain_contains(&dc, x)) seeds.p[seeds.N++] = x;
    }
    if (seeds.N == 0) goto out_seeds;   /* a slab too thin to hit */
    s_vdiagram vc = vdiagram_from_seeds(&opts, &dc, &seeds, NULL, NULL);
    s_vdiagram vk = vdiagram_from_seeds(&opts, &dk, &seeds, NULL, NULL);
    CHECK(vdiagram_is_valid(&vc) && vdiagram_is_valid(&vk), "%s: diagram failed", name);
    if (!vdiagram_is_valid(&vc) || !vdiagram_is_valid(&vk) || vc.seeds.N != vk.seeds.N) {
        CHECK(false, "%s: diagrams differ in size", name);
        goto out;
    }
    int n_vol = 0, n_adj = 0, M = vc.seeds.N;
    int *a = malloc(sizeof(int) * (size_t)M), *b = malloc(sizeof(int) * (size_t)M);
    for (int i = 0; i < M; i++) {
        if (fabs(vc.vcells[i].volume - vk.vcells[i].volume) > 1e-12 * dc.volume) n_vol++;
        int na = vc.adj_offset[i+1] - vc.adj_offset[i], nb = vk.adj_offset[i+1] - vk.adj_offset[i];
        if (na != nb) { n_adj++; continue; }
        memcpy(a, vc.adj_neighbor + vc.adj_offset[i], sizeof(int) * (size_t)na);
        memcpy(b, vk.adj_neighbor + vk.adj_offset[i], sizeof(int) * (size_t)nb);
        qsort(a, (size_t)na, sizeof(int), cmp_int);
        qsort(b, (size_t)nb, sizeof(int), cmp_int);
        if (memcmp(a, b, sizeof(int) * (size_t)na) != 0) n_adj++;
    }
    free(a); free(b);
    CHECK(n_vol == 0, "%s: %d cell volumes differ", name, n_vol);
    CHECK(n_adj == 0, "%s: %d cells with other neighbours", name, n_adj);
out:
    free_vdiagram(&vc);
    free_vdiagram(&vk);
out_seeds:
    free(seeds.p);
out_domains:
    free_vor3d_domain(&dc);
    free_vor3d_domain(&dk);
}

int main(int argc, char **argv)
{
    for (int i = 1; i < argc; i++) {
        s_trimesh m = trimesh_from_obj(argv[i]);
        CHECK(trimesh_is_valid(&m), "%s: cannot load", argv[i]);
        if (!trimesh_is_valid(&m)) continue;

        s_scplx K = cdt_tetrahedralize(&m, 0.0, false);
        s_scplx C = cdt_tetrahedralize_with_steiner_edges(&m, 0.0, false, true, NULL);
        CHECK(K.head && C.head, "%s: tetrahedralization failed", argv[i]);
        if (K.head && C.head) {
            double L = 0.0, vk, ak, vc, ac, vm = volume_trimesh(&m);
            for (int j = 0; j < m.points.N; j++)
                for (int k = 0; k < 3; k++)
                    L = fmax(L, fabs(m.points.p[j].coords[k] - m.points.p[0].coords[k]));
            check_complex(&K, argv[i], &vk, &ak);
            check_complex(&C, argv[i], &vc, &ac);
            printf("%s: tets %d -> %d\n", argv[i], K.N_ncells, C.N_ncells);
            CHECK(C.N_ncells < K.N_ncells, "%s: no tet removed", argv[i]);
            CHECK(fabs(vk - vm) <= 1e-12 * L*L*L && fabs(vc - vm) <= 1e-12 * L*L*L,
                  "%s: volume %.17g -> %.17g, mesh %.17g", argv[i], vk, vc, vm);
            CHECK(fabs(ac - ak) <= 1e-12 * L*L, "%s: boundary area %.17g -> %.17g", argv[i], ak, ac);
            compare_diagrams(&m, argv[i]);
        }
        free_complex(&K);
        free_complex(&C);
        free_trimesh(&m);
    }
    printf("steiner_collapse: %d meshes, %d failures\n", argc - 1, n_fail);
    return n_fail || argc < 2;
}
