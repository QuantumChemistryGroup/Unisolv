#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
#include "unisolv.h"

/* =========================================================================
 * BUILD_UNIT_SPHERE:
 *   Generates `gr` quasi-uniformly distributed quadrature points on a unit
 *   sphere using the Fibonacci golden-spiral lattice:
 *     y_j     = 1 - 2 * j / (gr - 1)
 *     r_j     = sqrt(1 - y_j^2)
 *     theta_j = pi * (3 - sqrt(5)) * j
 *   Precomputing the unit sphere once eliminates redundant trigonometric
 *   and square-root calls across all solute atoms.
 * ========================================================================= */
static void BUILD_UNIT_SPHERE(long int gr, double *ux, double *uy, double *uz) {
    const double golden    = M_PI * (3.0 - sqrt(5.0));
    const double inv_denom = (gr > 1) ? (2.0 / (double)(gr - 1)) : 0.0;

    #pragma omp parallel for schedule(static)
    for (long int j = 0; j < gr; j++) {
        double y     = 1.0 - (double)j * inv_denom;
        double rad   = sqrt(fmax(0.0, 1.0 - y * y));
        double theta = golden * (double)j;

        ux[j] = cos(theta) * rad;
        uy[j] = y;
        uz[j] = sin(theta) * rad;
    }
}

/* =========================================================================
 * COSMO_MATVEC_SOA:
 *   Matrix-free Structure-of-Arrays (SoA) matrix-vector product y = A * x
 *   for the symmetric COSMO screening-charge operator:
 *     A_ii = 1.0694 * sqrt(4 * pi / S_i)   (self-interaction diagonal)
 *     A_ij = 1.0 / |r_i - r_j|             (Coulomb kernel for i != j)
 *
 *   Design rationale:
 *   1. Storing an N x N dense matrix for N = 30,000..60,000 tesserae consumes
 *      7-30 GB of RAM. Evaluating A*x on-the-fly uses < 1 MB RAM.
 *   2. Splitting the inner j-loop at j = i eliminates branching and allows
 *      GCC to auto-vectorize both loops with AVX2/AVX-512 SIMD instructions.
 * ========================================================================= */
static void COSMO_MATVEC_SOA(int N,
                             const double * restrict px,
                             const double * restrict py,
                             const double * restrict pz,
                             const double * restrict Adiag,
                             const double * restrict x,
                             double * restrict y) {
    #pragma omp parallel for schedule(static)
    for (int i = 0; i < N; i++) {
        double xi  = px[i];
        double yi  = py[i];
        double zi  = pz[i];
        double sum = 0.0;

        /* Lower triangle contribution: j < i */
        #pragma omp simd reduction(+:sum)
        for (int j = 0; j < i; j++) {
            double dx = xi - px[j];
            double dy = yi - py[j];
            double dz = zi - pz[j];
            sum += x[j] / sqrt(dx * dx + dy * dy + dz * dz + 1e-2);
        }

        /* Diagonal self-interaction term: j == i */
        sum += x[i] * Adiag[i];

        /* Upper triangle contribution: j > i */
        #pragma omp simd reduction(+:sum)
        for (int j = i + 1; j < N; j++) {
            double dx = xi - px[j];
            double dy = yi - py[j];
            double dz = zi - pz[j];
            sum += x[j] / sqrt(dx * dx + dy * dy + dz * dz + 1e-2);
        }

        y[i] = sum;
    }
}

/* =========================================================================
 * SOLVE_COSMO_PCG:
 *   Jacobi-preconditioned Conjugate Gradient (PCG) linear solver for the
 *   COSMO boundary-element equation:
 *     A * sigma = -V
 *   where:
 *     sigma = vector of apparent surface screening charges [e]
 *     V     = solute electrostatic potential evaluated at tesserae [e / A]
 *     M^-1  = diag(1 / A_ii) (Jacobi diagonal preconditioner)
 *
 *   Because A is symmetric positive-definite and diagonally well-conditioned,
 *   PCG converges Gel to < 1e-4 kcal/mol within ~12-15 iterations.
 * ========================================================================= */
static void SOLVE_COSMO_PCG(int N,
                            const double *px, const double *py, const double *pz,
                            const double *Adiag, const double *inv_Adiag,
                            const double *b, double *x) {
    double *r  = (double *)malloc((size_t)N * sizeof(double)); /* Residual r = b - A*x */
    double *z  = (double *)malloc((size_t)N * sizeof(double)); /* Preconditioned z = M^-1*r */
    double *p  = (double *)malloc((size_t)N * sizeof(double)); /* Search direction */
    double *Ap = (double *)malloc((size_t)N * sizeof(double)); /* Matrix-vector product A*p */

    /* Initial guess: x_0 = M^-1 * b */
    double rz_old  = 0.0;
    double b_norm2 = 0.0;
    for (int i = 0; i < N; i++) {
        x[i] = b[i] * inv_Adiag[i];
        b_norm2 += b[i] * b[i];
    }

    /* Early exit if solute carries zero net/partial charges (V == 0) */
    if (b_norm2 < 1e-24) {
        free(Ap); free(p); free(z); free(r);
        return;
    }

    /* Initial residual r_0 = b - A * x_0 */
    COSMO_MATVEC_SOA(N, px, py, pz, Adiag, x, Ap);
    for (int i = 0; i < N; i++) {
        r[i] = b[i] - Ap[i];
        z[i] = r[i] * inv_Adiag[i];
        p[i] = z[i];
        rz_old += r[i] * z[i];
    }

    /* Iterate until relative squared residual ||r||^2 / ||b||^2 < 1e-10 */
    const double tol2 = 1e-10 * b_norm2;
    for (int iter = 0; iter < 150; iter++) {
        double r_norm2 = 0.0;
        for (int i = 0; i < N; i++) {
            r_norm2 += r[i] * r[i];
        }
        if (r_norm2 <= tol2) {
            break;
        }

        COSMO_MATVEC_SOA(N, px, py, pz, Adiag, p, Ap);

        double pAp = 0.0;
        for (int i = 0; i < N; i++) {
            pAp += p[i] * Ap[i];
        }
        if (fabs(pAp) < 1e-30) {
            break;
        }

        double alpha  = rz_old / pAp;
        double rz_new = 0.0;
        for (int i = 0; i < N; i++) {
            x[i] += alpha * p[i];
            r[i] -= alpha * Ap[i];
            z[i]  = r[i] * inv_Adiag[i];
            rz_new += r[i] * z[i];
        }

        double beta = rz_new / rz_old;
        for (int i = 0; i < N; i++) {
            p[i] = z[i] + beta * p[i];
        }
        rz_old = rz_new;
    }

    free(Ap); free(p); free(z); free(r);
}
/* =========================================================================
 * CALC_EL:
 *   Computes the electrostatic solvation free energy Gel [kcal/mol] using
 *   the Conductor-like Screening Model (COSMO / C-PCM):
 *     1. Constructs the solvent-accessible electrostatic cavity from atomic
 *        spheres of radii R1 (discarding points inside neighboring spheres).
 *     2. Evaluates the solute Coulomb potential V_mu at each exposed point.
 *     3. Solves A * sigma = -V for ideal-conductor surface charges sigma.
 *     4. Scales by dielectric factor f(eps) = (eps - 1) / (eps + x_e).
 * ========================================================================= */
double CALC_EL(const Atom *mol, int natoms, long int gr, const Solv *solv) {
    double *ux = (double *)malloc((size_t)gr * sizeof(double));
    double *uy = (double *)malloc((size_t)gr * sizeof(double));
    double *uz = (double *)malloc((size_t)gr * sizeof(double));
    BUILD_UNIT_SPHERE(gr, ux, uy, uz);

    long int max_dots = (long int)natoms * gr;
    SphereDot *dots = (SphereDot *)malloc((size_t)max_dots * sizeof(SphereDot));
    if (!dots) {
        fprintf(stderr, "ERROR: Out of memory in CALC_EL\n");
        exit(1);
    }

    /* Step 1: Collect exposed surface tesserae and compute solute potential V */
    long int ndots = 0;
    for (int i = 0; i < natoms; i++) {
        double r1 = mol[i].R1;
        double Si = (4.0 * M_PI * r1 * r1) / (double)gr;
        double inv_Adiag = 1.0 / (1.0694 * sqrt(4.0 * M_PI / Si));
        double xi = mol[i].x;
        double yi = mol[i].y;
        double zi = mol[i].z;

        for (long int j = 0; j < gr; j++) {
            double px = xi + r1 * ux[j];
            double py = yi + r1 * uy[j];
            double pz = zi + r1 * uz[j];

            /* Discard surface tesserae occluded by neighboring atom spheres */
            bool inc = true;
            for (int m = 0; m < natoms; m++) {
                if (m == i) continue;
                double dx = px - mol[m].x;
                double dy = py - mol[m].y;
                double dz = pz - mol[m].z;
                double rm = mol[m].R1;
                if (dx * dx + dy * dy + dz * dz < rm * rm) {
                    inc = false;
                    break;
                }
            }

            /* Reject near-duplicate tesserae at sphere-sphere intersections */
            if (inc) {
                double min_sep2 = 0.12 * Si;
                for (long int prev = ndots - 1; prev >= 0; prev--) {
                    double dx = px - dots[prev].x;
                    if (dx * dx >= min_sep2) continue;
                    double dy = py - dots[prev].y;
                    double dz = pz - dots[prev].z;
                    if (dx * dx + dy * dy + dz * dz < min_sep2) {
                        inc = false;
                        break;
                    }
                }
            }

            if (inc) {
                double Vi = 0.0;
                for (int j1 = 0; j1 < natoms; j1++) {
                    double dx = px - mol[j1].x;
                    double dy = py - mol[j1].y;
                    double dz = pz - mol[j1].z;
                    Vi += mol[j1].Z / sqrt(dx * dx + dy * dy + dz * dz);
                }
                dots[ndots].x         = px;
                dots[ndots].y         = py;
                dots[ndots].z         = pz;
                dots[ndots].inv_Adiag = inv_Adiag;
                dots[ndots].V         = Vi;
                ndots++;
            }
        }
    }

    free(uz); free(uy); free(ux);

    /* Step 2: Unpack into contiguous SoA arrays for SIMD-accelerated PCG */
    int N = (int)ndots;
    double *B      = (double *)malloc((size_t)N * sizeof(double));
    double *sigma  = (double *)malloc((size_t)N * sizeof(double));
    double *px_arr = (double *)malloc((size_t)N * sizeof(double));
    double *py_arr = (double *)malloc((size_t)N * sizeof(double));
    double *pz_arr = (double *)malloc((size_t)N * sizeof(double));
    double *Adiag  = (double *)malloc((size_t)N * sizeof(double));
    double *inv_Ad = (double *)malloc((size_t)N * sizeof(double));

    for (int i = 0; i < N; i++) {
        B[i]      = -dots[i].V;
        px_arr[i] = dots[i].x;
        py_arr[i] = dots[i].y;
        pz_arr[i] = dots[i].z;
        inv_Ad[i] = dots[i].inv_Adiag;
        Adiag[i]  = 1.0 / dots[i].inv_Adiag;
    }

    SOLVE_COSMO_PCG(N, px_arr, py_arr, pz_arr, Adiag, inv_Ad, B, sigma);

    double qiVi = 0.0;
    for (int i = 0; i < N; i++) {
        qiVi += sigma[i] * dots[i].V;
    }

    /* Step 3: Empirical COSMO dielectric prefactor f(eps) = (eps - 1)/(eps + xe).
     * For charged ions (|Q_tot| > 0.1), xe = 0.0 (Born limit);
     * for neutral molecules, xe = 0.5 (Klamt-Schuurmann convention). */
    double Zm = 0.0;
    for (int i = 0; i < natoms; i++) {
        Zm += mol[i].Z;
    }
    double xe = (fabs(Zm) > 0.1) ? 0.0 : 0.5;

    const double k_coul = 1.0 / (4.0 * M_PI * EPS0_SI);
    const double conv   = E_CHARGE_SI * E_CHARGE_SI * 1e10 * NA_SI * k_coul / J_PER_KCAL;
    double E_el = 0.5 * ((solv->eps - 1.0) / (solv->eps + xe)) * qiVi * conv;

    free(inv_Ad); free(Adiag); free(pz_arr); free(py_arr); free(px_arr);
    free(sigma); free(B); free(dots);
    return E_el;
}
/* =========================================================================
 * CALC_DISPREP:
 *   Evaluates solute-solvent dispersion (Gdisp) and exchange-repulsion (Grep)
 *   free energies [kcal/mol] plus excluded cavity volume Vm [Angstrom^3] via
 *   3D cubic quadrature around the solute center of mass:
 *     E_disp(z) = -k_i * k_l * 0.214 / z^6
 *     E_rep(z)  = +k_i * k_l * 47000 * exp(-12.35 * z)
 *   where z = r_{il} / sqrt(4 * R3_i * R3_l).
 *   Uses AABB bounding-box culling (16.0 A cutoff) to skip empty grid corners.
 *   Output array: out_edrv = [Gdisp, Grep, Vm]
 * ========================================================================= */
void CALC_DISPREP(const Atom *mol, int natoms, const Solv *solv, long int num, double out_edrv[3]) {
    /* Step 1: Center of mass and maximum radial extent */
    double M_tot = 0.0, cx = 0.0, cy = 0.0, cz = 0.0;
    for (int i = 0; i < natoms; i++) {
        M_tot += mol[i].m;
        cx += mol[i].m * mol[i].x;
        cy += mol[i].m * mol[i].y;
        cz += mol[i].m * mol[i].z;
    }
    cx /= M_tot; cy /= M_tot; cz /= M_tot;

    double max_dist = 0.0;
    for (int i = 0; i < natoms; i++) {
        double dx = mol[i].x - cx;
        double dy = mol[i].y - cy;
        double dz = mol[i].z - cz;
        double d  = sqrt(dx * dx + dy * dy + dz * dz);
        if (d > max_dist) max_dist = d;
    }

    double X        = max_dist + 23.0;
    double nm       = (double)num;
    double V_grid   = (double)(2 * num + 1);
    double twoX     = 2.0 * X;
    double w        = (twoX * twoX * twoX) / (V_grid * V_grid * V_grid);
    double st       = X / nm;
    double p_factor = w * (solv->p / 1000.0);

    /* Step 2: Precompute pairwise constants for all (solute atom m, solvent element l) */
    size_t npairs = (size_t)natoms * (size_t)solv->n_el;
    double *inv_Rij0   = (double *)malloc(npairs * sizeof(double));
    double *R3_sum_sq  = (double *)malloc(npairs * sizeof(double));
    double *R2_sum_sq  = (double *)malloc(npairs * sizeof(double));
    double *k_pair     = (double *)malloc(npairs * sizeof(double));
    double *R2_atom_sq = (double *)malloc((size_t)natoms * sizeof(double));

    for (int m = 0; m < natoms; m++) {
        R2_atom_sq[m] = mol[m].R2 * mol[m].R2;
        for (int l = 0; l < solv->n_el; l++) {
            int idx = m * solv->n_el + l;
            double Rij0    = sqrt(4.0 * mol[m].R3 * solv->R3[l]);
            inv_Rij0[idx]  = 1.0 / Rij0;
            double s3      = mol[m].R3 + solv->R3[l];
            R3_sum_sq[idx] = s3 * s3;
            double r_excl  = (mol[m].R2 > mol[m].R3) ? mol[m].R2 : mol[m].R3;
            double s2      = r_excl + solv->R3[l];
            R2_sum_sq[idx] = s2 * s2;
            k_pair[idx]    = mol[m].k * solv->k[l] * solv->N[l] * p_factor;
        }
    }

    /* Step 3: Axis-Aligned Bounding Box (AABB) + 16.0 A cutoff skips empty corners */
    double min_x = mol[0].x, max_x = mol[0].x;
    double min_y = mol[0].y, max_y = mol[0].y;
    double min_z = mol[0].z, max_z = mol[0].z;
    for (int m = 1; m < natoms; m++) {
        if (mol[m].x < min_x) min_x = mol[m].x;
        if (mol[m].x > max_x) max_x = mol[m].x;
        if (mol[m].y < min_y) min_y = mol[m].y;
        if (mol[m].y > max_y) max_y = mol[m].y;
        if (mol[m].z < min_z) min_z = mol[m].z;
        if (mol[m].z > max_z) max_z = mol[m].z;
    }

    const double CUTOFF    = 16.0;
    const double CUTOFF_SQ = CUTOFF * CUTOFF;
    min_x -= CUTOFF; max_x += CUTOFF;
    min_y -= CUTOFF; max_y += CUTOFF;
    min_z -= CUTOFF; max_z += CUTOFF;

    long int ix0 = (long int)floor((min_x - cx) / st); if (ix0 < -num) ix0 = -num;
    long int ix1 = (long int)ceil ((max_x - cx) / st); if (ix1 >  num) ix1 =  num;
    long int iy0 = (long int)floor((min_y - cy) / st); if (iy0 < -num) iy0 = -num;
    long int iy1 = (long int)ceil ((max_y - cy) / st); if (iy1 >  num) iy1 =  num;
    long int iz0 = (long int)floor((min_z - cz) / st); if (iz0 < -num) iz0 = -num;
    long int iz1 = (long int)ceil ((max_z - cz) / st); if (iz1 >  num) iz1 =  num;

    /* Step 4: OpenMP-parallel 3D grid integration */
    double tot_ED = 0.0;
    double tot_ER = 0.0;
    long long tot_Nv = 0;
    long int V = 2 * num + 1;

    #pragma omp parallel for reduction(+:tot_ED, tot_ER, tot_Nv) schedule(dynamic, 1)
    for (long int ix = ix0; ix <= ix1; ix++) {
        double px = cx + st * (double)ix;
        double d2_stack[512];
        double *d2_atom = (natoms <= 512) ? d2_stack : (double *)malloc((size_t)natoms * sizeof(double));

        for (long int iy = iy0; iy <= iy1; iy++) {
            double py = cy + st * (double)iy;
            for (long int iz = iz0; iz <= iz1; iz++) {
                double pz = cz + st * (double)iz;

                bool in_cav = false;
                for (int m = 0; m < natoms; m++) {
                    double dx = px - mol[m].x;
                    double dy = py - mol[m].y;
                    double dz = pz - mol[m].z;
                    double d2 = dx * dx + dy * dy + dz * dz;
                    d2_atom[m] = d2;
                    if (!in_cav && d2 < R2_atom_sq[m]) {
                        in_cav = true;
                    }
                }
                if (in_cav) {
                    tot_Nv++;
                }

                for (int l = 0; l < solv->n_el; l++) {
                    bool inc = true;
                    for (int m = 0; m < natoms; m++) {
                        if (d2_atom[m] < R2_sum_sq[m * solv->n_el + l]) {
                            inc = false;
                            break;
                        }
                    }
                    if (!inc) continue;

                    for (int m = 0; m < natoms; m++) {
                        double d2 = d2_atom[m];
                        if (d2 > CUTOFF_SQ) continue;
                        int idx = m * solv->n_el + l;
                        if (d2 > R3_sum_sq[idx]) {
                            double d1 = sqrt(d2);
                            double z  = d1 * inv_Rij0[idx];
                            double z2 = z * z;
                            double z6 = z2 * z2 * z2;
                            double kp = k_pair[idx];
                            tot_ED += -kp * (0.214 / z6);
                            if (z < 2.2) {
                                tot_ER += kp * (47.0e3 * exp(-12.35 * z));
                            }
                        }
                    }
                }
            }
        }
        if (natoms > 512) free(d2_atom);
    }

    double dm = (double)(V * V * V);
    double Vd = (twoX * twoX * twoX) / dm;
    out_edrv[0] = tot_ED;
    out_edrv[1] = tot_ER;
    out_edrv[2] = (double)tot_Nv * Vd;

    free(R2_atom_sq);
    free(k_pair);
    free(R2_sum_sq);
    free(R3_sum_sq);
    free(inv_Rij0);
}
/* =========================================================================
 * CALC_ECAV:
 *   Computes cavitation free energies [kcal/mol] under three Scaled Particle
 *   Theory (SPT) formulations:
 *     out_gcav[0] = PC    (atomic-sphere Pierotti-Claverie sum)
 *     out_gcav[1] = SPT-S (effective sphere matching exposed surface area Sexp)
 *     out_gcav[2] = SPT-V (effective sphere matching excluded volume Vm)
 *   Uses precomputed unit Fibonacci sphere + overlapping neighbor lists.
 * ========================================================================= */
void CALC_ECAV(const Atom *mol, int natoms, long int gr, const Solv *solv, double Vm, double out_gcav[3]) {
    const double Rg  = KB_SI * NA_SI;
    const double rho = solv->den * 1e3 * NA_SI / solv->M;

    double *ux = (double *)malloc((size_t)gr * sizeof(double));
    double *uy = (double *)malloc((size_t)gr * sizeof(double));
    double *uz = (double *)malloc((size_t)gr * sizeof(double));
    BUILD_UNIT_SPHERE(gr, ux, uy, uz);

    double sigma1_pc = 2.0 * solv->rs * solv->param[0];
    double s1_m      = sigma1_pc * 1e-10;
    double y_pc      = (M_PI * rho * (s1_m * s1_m * s1_m)) / 6.0;
    double one_my    = 1.0 - y_pc;
    double G1_pc     = -log(one_my);
    double G31_pc    = (3.0 * y_pc / one_my + 4.5 * (y_pc / one_my) * (y_pc / one_my));

    double Sexp  = 0.0;
    double Gcav0 = 0.0;
    int *nbrs = (int *)malloc((size_t)natoms * sizeof(int));

    for (int i = 0; i < natoms; i++) {
        double r2 = mol[i].R2;
        double S  = 4.0 * M_PI * r2 * r2;

        /* Build overlapping neighbor list to avoid O(natoms) checks per grid point */
        int nnbr = 0;
        for (int m = 0; m < natoms; m++) {
            if (m == i) continue;
            double dx = mol[i].x - mol[m].x;
            double dy = mol[i].y - mol[m].y;
            double dz = mol[i].z - mol[m].z;
            double rsum = r2 + mol[m].R2;
            if (dx * dx + dy * dy + dz * dz < rsum * rsum) {
                nbrs[nnbr++] = m;
            }
        }

        double xi = mol[i].x, yi = mol[i].y, zi = mol[i].z;
        long int n_exposed = 0;

        #pragma omp parallel for reduction(+:n_exposed) schedule(static)
        for (long int j = 0; j < gr; j++) {
            double px = xi + r2 * ux[j];
            double py = yi + r2 * uy[j];
            double pz = zi + r2 * uz[j];

            bool inc = true;
            for (int k = 0; k < nnbr; k++) {
                int m = nbrs[k];
                double dx = px - mol[m].x;
                double dy = py - mol[m].y;
                double dz = pz - mol[m].z;
                double rm = mol[m].R2;
                if (dx * dx + dy * dy + dz * dz < rm * rm) {
                    inc = false;
                    break;
                }
            }
            if (inc) {
                n_exposed++;
            }
        }

        double A = (double)n_exposed / (double)gr;
        Sexp += A * S;

        double R   = (2.0 * r2) / sigma1_pc;
        double G2  = (3.0 * y_pc / one_my) * R;
        double G32 = G31_pc * R * R;
        double G3  = (y_pc * P_STD_PA / (rho * Rg * T_CAV_K)) * R * R * R;
        double G   = Rg * T_CAV_K * (G1_pc + G2 + G32 + G3) / J_PER_KCAL;
        Gcav0 += A * G;
    }

    free(nbrs);
    free(uz); free(uy); free(ux);

    out_gcav[0] = Gcav0;

    /* Global spherical SPT-S (surface area) and SPT-V (volume) models */
    double RAD[2];
    RAD[0] = sqrt(Sexp / (4.0 * M_PI));
    RAD[1] = cbrt(3.0 * Vm / (4.0 * M_PI));

    for (int i = 0; i < 2; i++) {
        double sigma1 = 2.0 * solv->rs * solv->param[i + 1];
        double sm     = sigma1 * 1e-10;
        double y      = (M_PI * rho * (sm * sm * sm)) / 6.0;
        double omy    = 1.0 - y;
        double G1     = -log(omy);
        double G31    = (3.0 * y / omy + 4.5 * (y / omy) * (y / omy));
        double R      = (2.0 * RAD[i]) / sigma1;
        double G2     = (3.0 * y / omy) * R;
        double G32    = G31 * R * R;
        double G3     = (y * P_STD_PA / (rho * Rg * T_CAV_K)) * R * R * R;
        out_gcav[i + 1] = Rg * T_CAV_K * (G1 + G2 + G32 + G3) / J_PER_KCAL;
    }
}

