/* Acceptance test for polygon-with-holes facet extraction (surf_vkey.h):
 * a washer (annular prism) domain with two seeds mirrored across its
 * mid-plane makes the shared bisector facet an ANNULUS.  Before the fix,
 * build_cell_surface ear-clipped the outer and hole loops independently,
 * double-covering the hole with two coincident opposite-facing sheets
 * (the fail_0028/fail_0058 "slit"), which broke the downstream CDT.
 *
 * Checks, per cell:
 *   1. surface extracted, valid, single component;
 *   2. no plane of the surface carries opposite-facing OVERLAPPING patches;
 *   3. volumes: sum of cell volumes == domain volume, and each surface
 *      trimesh volume == its cell volume;
 *   4. tetrahedralize_domain_flagged builds on the cell surface and its
 *      interior tet volume matches the surface volume.
 * Exit 0 = all pass. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <signal.h>
#include <unistd.h>
#include "vor3d.h"
#include "dynarray.h"
#include "dt.h"

static double TOL     = 1e-12;

static void on_alarm(int sig)
{
    (void)sig;
    static const char msg[] = "\nWATCHDOG FIRED (hang)\n";
    ssize_t r = write(2, msg, sizeof(msg) - 1); (void)r;
    _exit(3);
}

/* Washer: annulus (r_in < r_out) extruded over z in [-H/2, H/2], K segments. */
static s_trimesh make_washer(double r_in, double r_out, double H, int K)
{
    int Nv = 4 * K;                      /* 4 rings: out-bot, out-top, in-bot, in-top */
    int Nf = 8 * K;                      /* 2 tris per quad, 4 bands */
    s_point *pts = malloc(sizeof(s_point) * Nv);
    int *fc = malloc(sizeof(int) * 3 * Nf);
    for (int k = 0; k < K; k++) {
        double a = 2.0 * M_PI * k / K, c = cos(a), s = sin(a);
        pts[k]         = (s_point){{{ r_out*c, r_out*s, -H/2 }}};
        pts[K + k]     = (s_point){{{ r_out*c, r_out*s,  H/2 }}};
        pts[2*K + k]   = (s_point){{{ r_in*c,  r_in*s,  -H/2 }}};
        pts[3*K + k]   = (s_point){{{ r_in*c,  r_in*s,   H/2 }}};
    }
    int nf = 0;
    for (int k = 0; k < K; k++) {
        int k1 = (k + 1) % K;
        int ob = k, ob1 = k1, ot = K+k, ot1 = K+k1;
        int ib = 2*K+k, ib1 = 2*K+k1, it = 3*K+k, it1 = 3*K+k1;
        /* outer wall */
        fc[3*nf+0]=ob;  fc[3*nf+1]=ob1; fc[3*nf+2]=ot;  nf++;
        fc[3*nf+0]=ob1; fc[3*nf+1]=ot1; fc[3*nf+2]=ot;  nf++;
        /* inner wall */
        fc[3*nf+0]=ib;  fc[3*nf+1]=it;  fc[3*nf+2]=ib1; nf++;
        fc[3*nf+0]=ib1; fc[3*nf+1]=it;  fc[3*nf+2]=it1; nf++;
        /* top annulus */
        fc[3*nf+0]=ot;  fc[3*nf+1]=ot1; fc[3*nf+2]=it;  nf++;
        fc[3*nf+0]=ot1; fc[3*nf+1]=it1; fc[3*nf+2]=it;  nf++;
        /* bottom annulus */
        fc[3*nf+0]=ob;  fc[3*nf+1]=ib;  fc[3*nf+2]=ob1; nf++;
        fc[3*nf+0]=ob1; fc[3*nf+1]=ib;  fc[3*nf+2]=ib1; nf++;
    }
    s_trimesh m = trimesh_from_arrays(pts, Nv, fc, nf);
    free(pts); free(fc);
    return m;
}

/* The double-cover signature: some plane of the mesh carries faces of BOTH
 * orientations whose 2D projections overlap.  Greedy plane clustering on
 * (canonical unit normal, offset); overlap = any centroid of the minority
 * side inside a triangle of the majority side. */
static int count_two_sided_overlaps(const s_trimesh *m)
{
    int Nf = m->Nf, nbad = 0;
    double (*nrm)[3] = malloc(sizeof(double[3]) * Nf);
    double *off = malloc(sizeof(double) * Nf);
    int *sgn = malloc(sizeof(int) * Nf), *grp = malloc(sizeof(int) * Nf);
    for (int t = 0; t < Nf; t++) {
        s_point A = m->points.p[m->faces[3*t]], B = m->points.p[m->faces[3*t+1]],
                C = m->points.p[m->faces[3*t+2]];
        double ux = B.x-A.x, uy = B.y-A.y, uz = B.z-A.z;
        double vx = C.x-A.x, vy = C.y-A.y, vz = C.z-A.z;
        double nx = uy*vz-uz*vy, ny = uz*vx-ux*vz, nz = ux*vy-uy*vx;
        double L = sqrt(nx*nx+ny*ny+nz*nz);
        if (L == 0) { nrm[t][0]=nrm[t][1]=nrm[t][2]=0; off[t]=0; sgn[t]=0; grp[t]=-2; continue; }
        nx/=L; ny/=L; nz/=L;
        int s = 1;
        if (fabs(nx) > 1e-12)      { if (nx < 0) s = -1; }
        else if (fabs(ny) > 1e-12) { if (ny < 0) s = -1; }
        else if (nz < 0) s = -1;
        nrm[t][0]=s*nx; nrm[t][1]=s*ny; nrm[t][2]=s*nz;
        off[t] = (nrm[t][0]*(A.x+B.x+C.x) + nrm[t][1]*(A.y+B.y+C.y)
                + nrm[t][2]*(A.z+B.z+C.z)) / 3.0;
        sgn[t] = s; grp[t] = -1;
    }
    int ng = 0;
    for (int t = 0; t < Nf; t++) {                     /* greedy clustering */
        if (grp[t] != -1) continue;
        grp[t] = ng;
        for (int u = t+1; u < Nf; u++) {
            if (grp[u] != -1) continue;
            double dn = fabs(nrm[t][0]-nrm[u][0]) + fabs(nrm[t][1]-nrm[u][1])
                      + fabs(nrm[t][2]-nrm[u][2]);
            if (dn < 1e-9 && fabs(off[t]-off[u]) < 1e-6) grp[u] = ng;
        }
        ng++;
    }
    for (int g = 0; g < ng; g++) {
        int npos = 0, nneg = 0;
        for (int t = 0; t < Nf; t++) if (grp[t] == g) { if (sgn[t] > 0) npos++; else nneg++; }
        if (!npos || !nneg) continue;
        /* overlap test in the dominant-axis projection */
        int t0 = -1;
        for (int t = 0; t < Nf && t0 < 0; t++) if (grp[t] == g) t0 = t;
        double ax = fabs(nrm[t0][0]), ay = fabs(nrm[t0][1]), az = fabs(nrm[t0][2]);
        int drop = (ax >= ay && ax >= az) ? 0 : (ay >= az ? 1 : 2);
        int c0 = drop == 0 ? 1 : 0, c1 = drop == 2 ? 1 : 2;
        int min_side = (npos <= nneg) ? 1 : -1, overlap = 0;
        for (int t = 0; t < Nf && !overlap; t++) {
            if (grp[t] != g || sgn[t] != min_side) continue;
            s_point A = m->points.p[m->faces[3*t]], B = m->points.p[m->faces[3*t+1]],
                    C = m->points.p[m->faces[3*t+2]];
            double px = (A.coords[c0]+B.coords[c0]+C.coords[c0]) / 3.0;
            double py = (A.coords[c1]+B.coords[c1]+C.coords[c1]) / 3.0;
            for (int u = 0; u < Nf && !overlap; u++) {
                if (grp[u] != g || sgn[u] == min_side) continue;
                s_point P = m->points.p[m->faces[3*u]], Q = m->points.p[m->faces[3*u+1]],
                        R = m->points.p[m->faces[3*u+2]];
                double x0 = P.coords[c0], y0 = P.coords[c1];
                double x1 = Q.coords[c0], y1 = Q.coords[c1];
                double x2 = R.coords[c0], y2 = R.coords[c1];
                double d = (x1-x0)*(y2-y0) - (x2-x0)*(y1-y0);
                if (d == 0) continue;
                double w0 = ((x1-px)*(y2-py) - (x2-px)*(y1-py)) / d;
                double w1 = ((x2-px)*(y0-py) - (x0-px)*(y2-py)) / d;
                double w2 = 1.0 - w0 - w1;
                if (w0 > 0 && w1 > 0 && w2 > 0) overlap = 1;
            }
        }
        if (overlap) nbad++;
    }
    free(nrm); free(off); free(sgn); free(grp);
    return nbad;
}

static double interior_volume(const s_scplx *cdt)
{
    double v = 0.0;
    for (s_ncell *nc = cdt->head; nc; nc = nc->next) {
        int ghost = 0;
        for (int j = 0; j < 4; j++) if (nc->vertex_id[j] < 4) ghost = 1;
        if (ghost || !nc->interior) continue;
        s_point p[4];
        extract_vertices_ncell(cdt, nc, p);
        v += fabs(signed_volume_tetra(p));
    }
    return v;
}

int main(void)
{
    setvbuf(stdout, NULL, _IONBF, 0);
    srand(12345);
    int n_fail = 0;

    s_trimesh washer = make_washer(1.0, 2.0, 2.0, 24);
    if (!trimesh_is_valid(&washer)) { printf("washer mesh invalid\n"); return 1; }
    printf("washer: %d verts, %d faces, volume %.6f\n",
           washer.points.N, washer.Nf, volume_trimesh(&washer));

    s_vor3d_domain domain = vor3d_domain_from_trimesh(&washer, &(s_vor3d_opts){ .tol_dup = TOL }, 0);
    if (!vor3d_domain_is_valid(&domain)) { printf("domain build FAILED\n"); return 1; }
    printf("domain volume (CDT): %.6f\n", domain.volume);

    s_point sp[2] = { {{{ 1.52, 0.013, -0.487 }}}, {{{ 1.47, -0.019, 0.509 }}} };
    s_points seeds = { 2, sp };

    s_vdiagram vd = vor3d_diagram(&seeds, NULL, &domain, &(s_vor3d_opts){ .tol_dup = TOL }, NULL, true, false);
    if (vd.seeds.N != 2) { printf("voronoi FAILED (N=%d)\n", vd.seeds.N); return 1; }

    double vsum = 0;
    for (int i = 0; i < vd.seeds.N; i++) {
        s_vcell *c = &vd.vcells[i];
        vsum += c->volume;
        printf("cell %d: vol=%.6f, %d surface component(s)\n", i, c->volume, c->N_surface);
        if (c->N_surface != 1 || !trimesh_is_valid(&c->surface[0])) {
            printf("  FAIL: bad surface\n"); n_fail++; continue;
        }
        s_trimesh *s = &c->surface[0];

        int nbad = count_two_sided_overlaps(s);
        double vs = volume_trimesh(s);
        printf("  surface: %d verts %d faces, vol=%.6f, two-sided overlapping planes: %d\n",
               s->points.N, s->Nf, vs, nbad);
        if (nbad) { printf("  FAIL: double-covered plane present\n"); n_fail++; }
        if (fabs(vs - c->volume) > 1e-6 * c->volume) {
            printf("  FAIL: surface volume != cell volume\n"); n_fail++;
        }

        signal(SIGALRM, on_alarm);
        alarm(60);
        s_scplx cdt = tetrahedralize_domain_flagged(s, 1e-9);
        alarm(0);
        if (!cdt.head) { printf("  FAIL: CDT EMPTY\n"); n_fail++; continue; }
        double vc = interior_volume(&cdt);
        double rel = fabs(vc - vs) / vs;
        printf("  cdt: %d tets, vol=%.6f (rel err %.3g) %s\n",
               cdt.N_ncells, vc, rel, rel < 1e-9 ? "OK" : "FAIL");
        if (rel >= 1e-9) n_fail++;
        free_complex(&cdt);
    }
    double dom_rel = fabs(vsum - domain.volume) / domain.volume;
    printf("cell volume sum %.6f vs domain %.6f (rel err %.3g) %s\n",
           vsum, domain.volume, dom_rel, dom_rel < 1e-9 ? "OK" : "FAIL");
    if (dom_rel >= 1e-9) n_fail++;

    free_vdiagram(&vd);

    /* Phase 2: random multi-seed clouds exercise mixed facet topologies
     * (annular, partially cut, plain) and repeated holes per plane. */
    for (int it = 0; it < 3; it++) {
        int N = 8;
        s_point rs[8];
        for (int i = 0; i < N; i++) {
            double a = 2.0 * M_PI * rand() / RAND_MAX;
            double r = 1.05 + 0.85 * rand() / RAND_MAX;
            double z = -0.9 + 1.8 * rand() / RAND_MAX;
            rs[i] = (s_point){{{ r*cos(a), r*sin(a), z }}};
        }
        s_points rseeds = { N, rs };
        s_vdiagram v2 = vor3d_diagram(&rseeds, NULL, &domain, &(s_vor3d_opts){ .tol_dup = TOL }, NULL, true, false);
        if (v2.seeds.N != N) { printf("iter %d: voronoi FAILED\n", it); n_fail++; continue; }
        double sum = 0;
        int bad = 0;
        for (int i = 0; i < v2.seeds.N; i++) {
            s_vcell *c = &v2.vcells[i];
            sum += c->volume;
            double vs = 0;
            int overlaps = 0;
            for (int k = 0; k < c->N_surface; k++) {
                if (!trimesh_is_valid(&c->surface[k])) { bad++; continue; }
                vs += volume_trimesh(&c->surface[k]);
                overlaps += count_two_sided_overlaps(&c->surface[k]);
                signal(SIGALRM, on_alarm);
                alarm(60);
                s_scplx cdt = tetrahedralize_domain_flagged(&c->surface[k], 1e-9);
                alarm(0);
                if (!cdt.head) { printf("  iter %d cell %d comp %d: CDT EMPTY\n", it, i, k); bad++; }
                else {
                    double vc = interior_volume(&cdt);
                    double vk = volume_trimesh(&c->surface[k]);
                    if (fabs(vc - vk) > 1e-9 * vk) { printf("  iter %d cell %d: cdt vol mismatch\n", it, i); bad++; }
                    free_complex(&cdt);
                }
            }
            if (c->N_surface == 0) { printf("  iter %d cell %d: NO SURFACE\n", it, i); bad++; }
            if (overlaps) { printf("  iter %d cell %d: %d double-covered plane(s)\n", it, i, overlaps); bad++; }
            if (fabs(vs - c->volume) > 1e-6 * (c->volume > 1 ? c->volume : 1)) {
                printf("  iter %d cell %d: surf vol %.9f != cell vol %.9f\n", it, i, vs, c->volume); bad++;
            }
        }
        double rel = fabs(sum - domain.volume) / domain.volume;
        printf("iter %d: %d seeds, vol sum rel err %.3g, %d cell problems %s\n",
               it, N, rel, bad, (rel < 1e-9 && !bad) ? "[OK]" : "[FAIL]");
        if (rel >= 1e-9 || bad) n_fail++;
        free_vdiagram(&v2);
    }

    /* Phase 3: EXACTLY symmetric seeds. The domain CDT splits the inner-wall
     * vertical edges at their midpoints (z=0 Steiner vertices) and the mirrored
     * seeds' bisector passes exactly through all of them: the on-bisector tet
     * vertices must record their bisector membership (clip category b) or
     * piece_to_surface drops every facet face touching them and the surface
     * opens (fails with "boundary edge ... mesh not closed", N_surface=0). */
    {
        s_point sp2[2] = { {{{ 1.5, 0.0, -0.5 }}}, {{{ 1.5, 0.0, 0.5 }}} };
        s_points seeds2 = { 2, sp2 };
        s_vdiagram v3 = vor3d_diagram(&seeds2, NULL, &domain, &(s_vor3d_opts){ .tol_dup = TOL }, NULL, true, false);
        int bad = 0;
        if (v3.seeds.N != 2) bad++;
        for (int i = 0; i < v3.seeds.N; i++) {
            s_vcell *c = &v3.vcells[i];
            if (c->N_surface != 1 || !trimesh_is_valid(&c->surface[0])) { bad++; continue; }
            double vs = volume_trimesh(&c->surface[0]);
            if (fabs(vs - c->volume) > 1e-6 * c->volume) bad++;
            if (count_two_sided_overlaps(&c->surface[0])) bad++;
            signal(SIGALRM, on_alarm);
            alarm(60);
            s_scplx cdt = tetrahedralize_domain_flagged(&c->surface[0], 1e-9);
            alarm(0);
            if (!cdt.head) bad++;
            else {
                if (fabs(interior_volume(&cdt) - vs) > 1e-9 * vs) bad++;
                free_complex(&cdt);
            }
        }
        printf("symmetric seeds: %d problems %s\n", bad, bad ? "[FAIL]" : "[OK]");
        if (bad) n_fail++;
        free_vdiagram(&v3);
    }

    free_vor3d_domain(&domain);
    free_trimesh(&washer);
    printf("washer_annulus: %s\n", n_fail ? "FAILURES" : "ALL PASS");
    return n_fail ? 1 : 0;
}
