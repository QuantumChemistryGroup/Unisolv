#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <omp.h>
#include "unisolv.h"

/* =========================================================================
 * GET_EXE_DIR:
 *   Resolves the directory containing the running executable via
 *   /proc/self/exe so parameter files (solv.txt, radii_*.txt, ki.txt)
 *   are located regardless of current working directory.
 * ========================================================================= */
static void GET_EXE_DIR(char *buf, size_t sz) {
    ssize_t len = readlink("/proc/self/exe", buf, sz - 1);
    if (len > 0) {
        buf[len] = '\0';
        char *slash = strrchr(buf, '/');
        if (slash) *(slash + 1) = '\0';
    } else {
        strcpy(buf, "./");
    }
}

/* =========================================================================
 * READ_XYZ_FRAME:
 *   Reads one molecular frame from either:
 *     - Standard single- or multi-frame .xyz (natoms + title + atom lines), or
 *     - Headerless .M51 coordinate+charge tables (El x y z [Charge]).
 *   Returns 1 on success, 0 on EOF or parse error.
 * ========================================================================= */
static int READ_XYZ_FRAME(FILE *f, Atom **out_mol, int *out_natoms, char *title_buf, size_t title_sz) {
    char line[512];
    long pos_before = ftell(f);
    int nat = 0;
    bool has_header = false;

    while (fgets(line, sizeof(line), f)) {
        char el_test[16];
        double tx, ty, tz;
        if (sscanf(line, "%15s %lf %lf %lf", el_test, &tx, &ty, &tz) == 4 &&
            ((el_test[0] >= 'A' && el_test[0] <= 'Z') || (el_test[0] >= 'a' && el_test[0] <= 'z'))) {
            fseek(f, pos_before, SEEK_SET);
            has_header = false;
            break;
        }
        if (sscanf(line, "%d", &nat) == 1 && nat > 0) {
            has_header = true;
            break;
        }
        pos_before = ftell(f);
    }

    if (has_header) {
        if (!fgets(title_buf, (int)title_sz, f)) return 0;
        size_t tlen = strlen(title_buf);
        while (tlen > 0 && (title_buf[tlen - 1] == '\n' || title_buf[tlen - 1] == '\r')) {
            title_buf[--tlen] = '\0';
        }
        Atom *mol = (Atom *)calloc((size_t)nat, sizeof(Atom));
        if (!mol) return 0;

        for (int i = 0; i < nat; i++) {
            if (!fgets(line, sizeof(line), f)) {
                free(mol);
                return 0;
            }
            int nread = sscanf(line, "%7s %lf %lf %lf %lf",
                               mol[i].El, &mol[i].x, &mol[i].y, &mol[i].z, &mol[i].Z);
            if (nread < 4) {
                fprintf(stderr, "ERROR: Bad XYZ line %d: %s\n", i + 1, line);
                free(mol);
                return 0;
            }
            if (nread == 4) mol[i].Z = 0.0;
        }
        *out_mol = mol;
        *out_natoms = nat;
        return 1;
    }

    /* Headerless fallback (.M51): read all coordinate lines until EOF */
    int cap = 128, count = 0;
    Atom *mol = (Atom *)calloc((size_t)cap, sizeof(Atom));
    if (!mol) return 0;
    snprintf(title_buf, title_sz, "headerless");

    while (fgets(line, sizeof(line), f)) {
        char el_buf[8];
        double x, y, z, q = 0.0;
        int nread = sscanf(line, "%7s %lf %lf %lf %lf", el_buf, &x, &y, &z, &q);
        if (nread >= 4 && ((el_buf[0] >= 'A' && el_buf[0] <= 'Z') || (el_buf[0] >= 'a' && el_buf[0] <= 'z'))) {
            if (count >= cap) {
                cap *= 2;
                mol = (Atom *)realloc(mol, (size_t)cap * sizeof(Atom));
            }
            strncpy(mol[count].El, el_buf, 7);
            mol[count].El[7] = '\0';
            mol[count].x = x;
            mol[count].y = y;
            mol[count].z = z;
            mol[count].Z = (nread >= 5) ? q : 0.0;
            count++;
        }
    }

    if (count == 0) {
        free(mol);
        return 0;
    }
    *out_mol = mol;
    *out_natoms = count;
    return 1;
}

int main(int argc, char *argv[]) {
    if (argc < 5) {
        fprintf(stderr, "Usage: %s <mol.xyz|.M51> <solvent> <grid_el> <grid_disp> [nthreads]\n", argv[0]);
        fprintf(stderr, "  Arg 1: Solute geometry with atomic charges in 5th column\n");
        fprintf(stderr, "  Arg 2: Solvent name from solv.txt (e.g. water, Toluene, Acetonitrile)\n");
        fprintf(stderr, "  Arg 3: Fibonacci sphere grid points per atom for electrostatics (e.g. 300)\n");
        fprintf(stderr, "  Arg 4: 3D quadrature grid half-size for disp/rep (e.g. 100)\n");
        fprintf(stderr, "  Arg 5: Optional OpenMP thread count (default: all cores)\n");
        return 1;
    }

    const char *xyz_path = argv[1];
    const char *solvname = argv[2];
    long int gr  = atol(argv[3]);
    long int num = atol(argv[4]);
    bool use_cm5   = false;
    bool use_cm5m  = false;
    bool print_cm5 = false;
    for (int a = 5; a < argc; a++) {
        if (strcmp(argv[a], "--cm5") == 0 || strcmp(argv[a], "-cm5") == 0) {
            use_cm5 = true;
        } else if (strcmp(argv[a], "--cm5m") == 0 || strcmp(argv[a], "-cm5m") == 0) {
            use_cm5  = true;
            use_cm5m = true;
        } else if (strcmp(argv[a], "--print-cm5") == 0) {
            print_cm5 = true;
        } else {
            int nth = atoi(argv[a]);
            if (nth > 0) omp_set_num_threads(nth);
        }
    }

    char exe_dir[1024], pbuf[1100];
    GET_EXE_DIR(exe_dir, sizeof(exe_dir));

    char k_el[128][8], k_cav[128][8], k_disp[128][8], k_ki[128][8];
    double v_el[128], v_cav[128], v_disp[128], v_ki[128];

    snprintf(pbuf, sizeof(pbuf), "%sradii_el.txt", exe_dir);
    int n_el = LOAD_PARAM_TABLE(pbuf, k_el, v_el, 128);
    snprintf(pbuf, sizeof(pbuf), "%sradii_cav.txt", exe_dir);
    int n_cav = LOAD_PARAM_TABLE(pbuf, k_cav, v_cav, 128);
    snprintf(pbuf, sizeof(pbuf), "%sradii_disp.txt", exe_dir);
    int n_disp = LOAD_PARAM_TABLE(pbuf, k_disp, v_disp, 128);
    snprintf(pbuf, sizeof(pbuf), "%ski.txt", exe_dir);
    int n_ki = LOAD_PARAM_TABLE(pbuf, k_ki, v_ki, 128);

    if (n_el <= 0 || n_cav <= 0 || n_disp <= 0 || n_ki <= 0) {
        fprintf(stderr, "ERROR: Could not load parameter files from %s\n", exe_dir);
        return 1;
    }

    Solv solv;
    snprintf(pbuf, sizeof(pbuf), "%ssolv.txt", exe_dir);
    if (!LOAD_SOLVENT(pbuf, solvname, &solv)) {
        fprintf(stderr, "ERROR: Solvent '%s' not found or incomplete in %s\n", solvname, pbuf);
        return 1;
    }

    double x_r3 = LOOKUP_PARAM("X", k_disp, v_disp, n_disp, 1.7);
    double x_k  = LOOKUP_PARAM("X", k_ki, v_ki, n_ki, 1.0);
    for (int i = 0; i < solv.n_el; i++) {
        solv.R3[i] = LOOKUP_PARAM(solv.el[i], k_disp, v_disp, n_disp, x_r3);
        solv.k[i]  = LOOKUP_PARAM(solv.el[i], k_ki, v_ki, n_ki, x_k);
    }

    /* Thermodynamic ideal-gas to solution standard-state transfer corrections at 298.15 K */
    const double RG     = KB_SI * NA_SI;
    double VM           = solv.M / solv.den;
    double Gtr          = RG * T_STD_K * log(RG * T_STD_K / ((P_STD_PA / 1000.0) * VM)) / J_PER_KCAL;
    double Gtr_1M       = RG * T_STD_K * log(RG * T_STD_K / ((P_STD_PA / 1000.0) * 1.0)) / J_PER_KCAL;
    double V1           = VM / NA_SI;
    double RV           = cbrt((V1 * 3.0 / (4.0 * M_PI * 1000.0))) * 1e10;

    printf("Solvent: %s\n", solv.name);
    printf("Rsolv = %.4f (unscaled)\n", solv.rs);
    printf("param: [%.6f, %.6f, %.6f]\n", solv.param[0], solv.param[1], solv.param[2]);
    printf("Solvent mass = %.4f\n", solv.M);
    printf("Solvent den = %.4f\n", solv.den);
    printf("Rsolv(vol) = %.4f\n", RV);
    printf("Gtr (1atm->x=1) = %.4f | Gtr (1atm->1M) = %.4f\n", Gtr, Gtr_1M);

    FILE *fxyz = fopen(xyz_path, "r");
    if (!fxyz) {
        fprintf(stderr, "ERROR: Cannot open %s\n", xyz_path);
        return 1;
    }

    double def_r1 = LOOKUP_PARAM("X", k_el, v_el, n_el, 1.70);
    double def_r2 = LOOKUP_PARAM("X", k_cav, v_cav, n_cav, 1.70);

    Atom *mol = NULL;
    int natoms = 0, frame = 0;
    char title[512];

    while (READ_XYZ_FRAME(fxyz, &mol, &natoms, title, sizeof(title))) {
        frame++;
        double q_abs_sum = 0.0;
        for (int i = 0; i < natoms; i++) {
            q_abs_sum += fabs(mol[i].Z);
            mol[i].R1 = LOOKUP_PARAM(mol[i].El, k_el, v_el, n_el, -1.0);
            if (mol[i].R1 < 0.0) {
                if (frame == 1) fprintf(stderr, "WARNING: no R1 for '%s', using X = %.2f\n", mol[i].El, def_r1);
                mol[i].R1 = def_r1;
            }
            mol[i].R2 = LOOKUP_PARAM(mol[i].El, k_cav, v_cav, n_cav, -1.0);
            if (mol[i].R2 < 0.0) {
                if (frame == 1) fprintf(stderr, "WARNING: no R2 for '%s', using X = %.2f\n", mol[i].El, def_r2);
                mol[i].R2 = def_r2;
            }
            mol[i].R3 = LOOKUP_PARAM(mol[i].El, k_disp, v_disp, n_disp, -1.0);
            if (mol[i].R3 < 0.0) {
                if (frame == 1) fprintf(stderr, "WARNING: no R3 for '%s', using X = %.2f\n", mol[i].El, x_r3);
                mol[i].R3 = x_r3;
            }
            mol[i].k  = LOOKUP_PARAM(mol[i].El, k_ki, v_ki, n_ki, -1.0);
            if (mol[i].k < 0.0) {
                if (frame == 1) fprintf(stderr, "WARNING: no k for '%s', using X = %.2f\n", mol[i].El, x_k);
                mol[i].k = x_k;
            }
            mol[i].m  = GET_ATOMIC_MASS(mol[i].El);
            if (mol[i].m < 0.0) {
                fprintf(stderr, "ERROR: Unknown element '%s'\n", mol[i].El);
                free(mol);
                fclose(fxyz);
                return 1;
            }
        }

        if (q_abs_sum < 1e-8) {
            if (use_cm5) {
                fprintf(stderr, "ERROR: --cm5 requested, but input Hirshfeld charges in 5th column are all 0.0\n");
                free(mol);
                fclose(fxyz);
                return 1;
            }
            fprintf(stderr, "WARNING: All atomic charges are 0.0 (5th column missing) -> Gel = 0.0\n");
        }
        if (use_cm5) {
            CONVERT_HIRSHFELD_TO_CM5(mol, natoms, use_cm5m);
            if (frame == 1) {
                printf("Charges: Hirshfeld -> %s conversion enabled (cm5pac 2015)\n",
                       use_cm5m ? "CM5M" : "CM5");
            }
            if (print_cm5) {
                printf("Converted %s charges (a.u.):\n", use_cm5m ? "CM5M" : "CM5");
                for (int i = 0; i < natoms; i++) {
                    printf("  %4d  %-3s  %12.6f\n", i + 1, mol[i].El, mol[i].Z);
                }
            }
        }

        double t0 = omp_get_wtime();
        double E_el = CALC_EL(mol, natoms, gr, &solv);
        double t1 = omp_get_wtime();

        double EdrV[3] = {0.0, 0.0, 0.0};
        CALC_DISPREP(mol, natoms, &solv, num, EdrV);
        double t2 = omp_get_wtime();

        double Ecav[3] = {0.0, 0.0, 0.0};
        CALC_ECAV(mol, natoms, gr * 100, &solv, EdrV[2], Ecav);
        double t3 = omp_get_wtime();

        double Gsolv0 = E_el + EdrV[0] + EdrV[1] + Ecav[0];
        double Gsolv1 = E_el + EdrV[0] + EdrV[1] + Ecav[1];
        double Gsolv2 = E_el + EdrV[0] + EdrV[1] + Ecav[2];

        if (frame > 1) printf("\n--- Conformer %d (%s) ---\n", frame, title);
        printf("Gel = %.2f\n", E_el);
        printf("Gdisp = %.2f\n", EdrV[0]);
        printf("Grep = %.2f\n", EdrV[1]);
        printf("Gcav = %.2f %.2f %.2f\n", Ecav[0], Ecav[1], Ecav[2]);
        printf("Gsolv = %.2f %.2f %.2f  (total: %.3f s | el: %.3f s, disp: %.3f s, cav: %.3f s)\n",
               Gsolv0, Gsolv1, Gsolv2, t3 - t0, t1 - t0, t2 - t1, t3 - t2);

        free(mol);
        mol = NULL;
    }

    fclose(fxyz);
    return 0;
}

