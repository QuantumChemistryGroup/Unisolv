#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "unisolv.h"

/* =========================================================================
 * Exact C11 port of CM5PAC (May 2015, Z = 1..118)
 * Reference:
 *   - A. V. Marenich, S. V. Jerome, C. J. Cramer, D. G. Truhlar,
 *     J. Chem. Theory Comput. 2012, 8 (2), 527-541.
 *   - Covalent radii: Mantina, Valero, Cramer, Truhlar, CRC Handbook
 *     of Chemistry and Physics, 91st/92nd Ed. (2010-2011).
 * ========================================================================= */
#define CM5_MZ     118
#define CM5_ALPHA  2.4740

/* Map element symbol (case-insensitive) to atomic number Z (1..118) */
static int GET_ATOMIC_NUMBER_118(const char *el) {
    static const char *symbols[CM5_MZ + 1] = {
        "",
        "h",  "he", "li", "be", "b",  "c",  "n",  "o",  "f",  "ne",
        "na", "mg", "al", "si", "p",  "s",  "cl", "ar", "k",  "ca",
        "sc", "ti", "v",  "cr", "mn", "fe", "co", "ni", "cu", "zn",
        "ga", "ge", "as", "se", "br", "kr", "rb", "sr", "y",  "zr",
        "nb", "mo", "tc", "ru", "rh", "pd", "ag", "cd", "in", "sn",
        "sb", "te", "i",  "xe", "cs", "ba", "la", "ce", "pr", "nd",
        "pm", "sm", "eu", "gd", "tb", "dy", "ho", "er", "tm", "yb",
        "lu", "hf", "ta", "w",  "re", "os", "ir", "pt", "au", "hg",
        "tl", "pb", "bi", "po", "at", "rn", "fr", "ra", "ac", "th",
        "pa", "u",  "np", "pu", "am", "cm", "bk", "cf", "es", "fm",
        "md", "no", "lr", "rf", "db", "sg", "bh", "hs", "mt", "ds",
        "rg", "cn", "nh", "fl", "mc", "lv", "ts", "og"
    };

    char low[8];
    size_t i = 0;
    for (; i + 1 < sizeof(low) && el[i] != '\0'; i++) {
        low[i] = (char)tolower((unsigned char)el[i]);
    }
    low[i] = '\0';

    /* Legacy IUPAC three-letter superheavy aliases from cm5pac */
    if (strcmp(low, "uut") == 0) return 113;
    if (strcmp(low, "uup") == 0) return 115;
    if (strcmp(low, "uuh") == 0) return 116;
    if (strcmp(low, "uus") == 0) return 117;
    if (strcmp(low, "uuo") == 0) return 118;

    for (int z = 1; z <= CM5_MZ; z++) {
        if (strcmp(low, symbols[z]) == 0) {
            return z;
        }
    }
    return 0;
}

/* Exact RAD(1..118) covalent radii [Angstrom] from CM5MOD (cm5pac.f, 2015) */
static double GET_CM5_RAD(int Z) {
    static const double RAD[CM5_MZ + 1] = {
        0.00,
        /*   1-10 */ 0.32, 0.37, 1.30, 0.99, 0.84, 0.75, 0.71, 0.64, 0.60, 0.62,
        /*  11-20 */ 1.60, 1.40, 1.24, 1.14, 1.09, 1.04, 1.00, 1.01, 2.00, 1.74,
        /*  21-30 */ 1.59, 1.48, 1.44, 1.30, 1.29, 1.24, 1.18, 1.17, 1.22, 1.20,
        /*  31-40 */ 1.23, 1.20, 1.20, 1.18, 1.17, 1.16, 2.15, 1.90, 1.76, 1.64,
        /*  41-50 */ 1.56, 1.46, 1.38, 1.36, 1.34, 1.30, 1.36, 1.40, 1.42, 1.40,
        /*  51-60 */ 1.40, 1.37, 1.36, 1.36, 2.38, 2.06, 1.94, 1.84, 1.90, 1.88,
        /*  61-70 */ 1.86, 1.85, 1.83, 1.82, 1.81, 1.80, 1.79, 1.77, 1.77, 1.78,
        /*  71-80 */ 1.74, 1.64, 1.58, 1.50, 1.41, 1.36, 1.32, 1.30, 1.30, 1.32,
        /*  81-90 */ 1.44, 1.45, 1.50, 1.42, 1.48, 1.46, 2.42, 2.11, 2.01, 1.90,
        /* 91-100 */ 1.84, 1.83, 1.80, 1.80, 1.73, 1.68, 1.68, 1.68, 1.65, 1.67,
        /*101-110 */ 1.73, 1.76, 1.61, 1.57, 1.49, 1.43, 1.41, 1.34, 1.29, 1.28,
        /*111-118 */ 1.21, 1.22, 1.36, 1.43, 1.62, 1.75, 1.65, 1.57
    };
    if (Z >= 1 && Z <= CM5_MZ) return RAD[Z];
    return 1.50;
}
/* Exact A0(1..118) atomwise parameters from CM5MOD (cm5pac.f, 2015) */
static double GET_CM5_A0(int Z) {
    static const double A0[CM5_MZ + 1] = {
        0.0000,
        /*   1-10 */  0.0056, -0.1543,  0.0000,  0.0333, -0.1030, -0.0446, -0.1072, -0.0802, -0.0629, -0.1088,
        /*  11-20 */  0.0184,  0.0000, -0.0726, -0.0790, -0.0756, -0.0565, -0.0444, -0.0767,  0.0130,  0.0000,
        /*  21-30 */  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,
        /*  31-40 */ -0.0512, -0.0557, -0.0533, -0.0399, -0.0313, -0.0541,  0.0092,  0.0000,  0.0000,  0.0000,
        /*  41-50 */  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000, -0.0361, -0.0393,
        /*  51-60 */ -0.0376, -0.0281, -0.0220, -0.0381,  0.0065,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,
        /*  61-70 */  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,
        /*  71-80 */  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,
        /*  81-90 */ -0.0255, -0.0277, -0.0265, -0.0198, -0.0155, -0.0269,  0.0046,  0.0000,  0.0000,  0.0000,
        /* 91-100 */  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,
        /*101-110 */  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,  0.0000,
        /*111-118 */  0.0000,  0.0000, -0.0179, -0.0195, -0.0187, -0.0140, -0.0110, -0.0189
    };
    if (Z >= 1 && Z <= CM5_MZ) return A0[Z];
    return 0.0;
}

/* Exact pairwise matrix D(K1, K2) from CM5MOD (cm5pac.f, 2015) */
static double GET_CM5_D(int Zi, int Zj) {
    if (Zi == Zj) return 0.0;

    if (Zi == 1 && Zj == 6) return  0.0502;
    if (Zi == 6 && Zj == 1) return -0.0502;

    if (Zi == 1 && Zj == 7) return  0.1747;
    if (Zi == 7 && Zj == 1) return -0.1747;

    if (Zi == 1 && Zj == 8) return  0.1671;
    if (Zi == 8 && Zj == 1) return -0.1671;

    if (Zi == 6 && Zj == 7) return  0.0556;
    if (Zi == 7 && Zj == 6) return -0.0556;

    if (Zi == 6 && Zj == 8) return  0.0234;
    if (Zi == 8 && Zj == 6) return -0.0234;

    if (Zi == 7 && Zj == 8) return -0.0346;
    if (Zi == 8 && Zj == 7) return  0.0346;

    return GET_CM5_A0(Zi) - GET_CM5_A0(Zj);
}

/* =========================================================================
 * CONVERT_HIRSHFELD_TO_CM5:
 *   Exact C11 equivalent of SUBROUTINE CM5MOD (cm5pac.f, May 2015).
 *   Converts input Hirshfeld charges in mol[i].Z to CM5 charges in-place.
 *   Note: In CM5M (use_cm5m == true), the Ag-Ag coordination correction
 *   (ZLAMDA(47) = -0.0800) is applied per-atom as in cm5pac.f.
 * ========================================================================= */
void CONVERT_HIRSHFELD_TO_CM5(Atom *mol, int natoms, bool use_cm5m) {
    int    *IZ  = (int *)malloc((size_t)natoms * sizeof(int));
    double *RAD = (double *)malloc((size_t)natoms * sizeof(double));
    double *dq  = (double *)calloc((size_t)natoms, sizeof(double));
    if (!IZ || !RAD || !dq) {
        fprintf(stderr, "ERROR: Out of memory in CONVERT_HIRSHFELD_TO_CM5\n");
        exit(1);
    }

    for (int i = 0; i < natoms; i++) {
        IZ[i] = GET_ATOMIC_NUMBER_118(mol[i].El);
        if (IZ[i] == 0) {
            fprintf(stderr, "ERROR: Unknown element '%s' in CM5 conversion\n", mol[i].El);
            exit(1);
        }
        RAD[i] = GET_CM5_RAD(IZ[i]);
    }

    /* Standard CM5 off-diagonal heteroatom pairwise shifts */
    for (int i = 0; i < natoms; i++) {
        for (int j = i + 1; j < natoms; j++) {
            if (IZ[i] == IZ[j]) continue;
            double dx   = mol[i].x - mol[j].x;
            double dy   = mol[i].y - mol[j].y;
            double dz   = mol[i].z - mol[j].z;
            double dist = sqrt(dx * dx + dy * dy + dz * dz);

            double B_ij  = exp(-CM5_ALPHA * (dist - RAD[i] - RAD[j]));
            double shift = B_ij * GET_CM5_D(IZ[i], IZ[j]);
            dq[i] += shift;
            dq[j] -= shift;
        }
    }

    /* Optional CM5M same-element coordination correction (Z=47 Ag: ZLAMDA = -0.08) */
    if (use_cm5m) {
        double *CN = (double *)calloc((size_t)natoms, sizeof(double));
        for (int i = 0; i < natoms; i++) {
            for (int j = 0; j < natoms; j++) {
                if (i != j && IZ[i] == IZ[j]) {
                    double dx   = mol[i].x - mol[j].x;
                    double dy   = mol[i].y - mol[j].y;
                    double dz   = mol[i].z - mol[j].z;
                    double dist = sqrt(dx * dx + dy * dy + dz * dz);
                    CN[i] += exp(-CM5_ALPHA * (dist - RAD[i] - RAD[j]));
                }
            }
        }
        for (int i = 0; i < natoms; i++) {
            if (IZ[i] != 47) continue;
            for (int j = 0; j < natoms; j++) {
                if (IZ[j] == 47 && (CN[i] + CN[j]) != 0.0) {
                    double dx   = mol[i].x - mol[j].x;
                    double dy   = mol[i].y - mol[j].y;
                    double dz   = mol[i].z - mol[j].z;
                    double dist = sqrt(dx * dx + dy * dy + dz * dz);
                    double B_ij = exp(-CM5_ALPHA * (dist - RAD[i] - RAD[j]));
                    dq[i] += B_ij * (-0.0800) * (tanh(0.36 * CN[i]) - tanh(0.36 * CN[j]));
                }
            }
        }
        free(CN);
    }

    for (int i = 0; i < natoms; i++) {
        mol[i].Z += dq[i];
    }

    free(dq);
    free(RAD);
    free(IZ);
}

