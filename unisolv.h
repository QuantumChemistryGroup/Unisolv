#ifndef UNISOLV_H
#define UNISOLV_H

#include <stdbool.h>
#include <stddef.h>

/* =========================================================================
 * Physical & Thermodynamic Constants (CODATA / SI)
 * ========================================================================= */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define KB_SI          1.380649e-23      /* Boltzmann constant [J / K] */
#define NA_SI          6.02e23           /* Avogadro number (legacy match) [1 / mol] */
#define NA_EXACT       6.02214076e23     /* Exact CODATA Avogadro number [1 / mol] */
#define E_CHARGE_SI    1.60217663e-19    /* Elementary charge [C] */
#define EPS0_SI        8.85e-12          /* Vacuum permittivity (legacy match) [F / m] */
#define P_STD_PA       101325.0          /* Standard atmospheric pressure [Pa] */
#define T_STD_K        298.15            /* Standard temperature [K] */
#define T_CAV_K        298.00            /* Cavitation reference temperature [K] */
#define J_PER_KCAL     4184.0            /* Thermochemical calories conversion [J / kcal] */

/* =========================================================================
 * Solute Atom Representation
 * ========================================================================= */
typedef struct {
    char   El[8];     /* Chemical element symbol (case-insensitive on read) */
    double x, y, z;   /* Cartesian coordinates [Angstrom] */
    double Z;         /* Partial atomic charge [elementary charge e] */
    double R1;        /* Electrostatic cavity radius (from radii_el.txt) [Angstrom] */
    double R2;        /* Cavitation cavity radius (from radii_cav.txt) [Angstrom] */
    double R3;        /* Dispersion/repulsion vdW radius (from radii_disp.txt) [Angstrom] */
    double k;         /* Empirical dispersion scaling factor (from ki.txt) [dimensionless] */
    double m;         /* Atomic mass [g / mol] */
} Atom;

/* =========================================================================
 * Continuum Solvent Representation
 * ========================================================================= */
typedef struct {
    char   name[64];  /* Matched solvent name/alias */
    double den;       /* Bulk liquid mass density [kg / m^3] */
    double p;         /* Effective number-density prefactor for disp/rep */
    double rs;        /* Effective solvent hard-sphere radius R_solv [Angstrom] */
    double M;         /* Solvent molar mass [g / mol] */
    int    n_el;      /* Number of distinct chemical elements in solvent formula */
    char   el[16][8]; /* Element symbols of solvent constituent atoms */
    double N[16];     /* Stoichiometric counts per solvent molecule */
    double k[16];     /* Dispersion ki factors for each solvent element */
    double R3[16];    /* Dispersion radii R3 for each solvent element [Angstrom] */
    double eps;       /* Static relative dielectric permittivity [dimensionless] */
    double diff;      /* Self-diffusion coefficient D [m^2 / s] */
    double vis;       /* Dynamic viscosity eta [mPa * s] */
    double param[3];  /* Empirical R_solv scaling factors: [0]=PC, [1]=SPT-S, [2]=SPT-V */
    bool   has_rsolv; /* True if explicit R_solv was provided in solv.txt */
    bool   has_param; /* True if explicit 3-component param was provided */
} Solv;

/* =========================================================================
 * Exposed COSMO Surface Tessera / Grid Point
 * ========================================================================= */
typedef struct {
    double x, y, z;   /* Tessera position on solute electrostatic cavity [Angstrom] */
    double inv_Adiag; /* Precomputed inverse self-interaction 1.0 / A_ii [Angstrom] */
    double V;         /* Solute electrostatic potential at tessera [e / Angstrom] */
} SphereDot;

/* =========================================================================
 * Parameter & Solvent I/O Routines (params.c)
 * ========================================================================= */
double GET_ATOMIC_MASS(const char *el);
int    LOAD_PARAM_TABLE(const char *filepath, char keys[][8], double vals[], int max_items);
double LOOKUP_PARAM(const char *el, char keys[][8], const double vals[], int count, double fallback);
int    LOAD_SOLVENT(const char *filepath, const char *solvname, Solv *solv);

/* =========================================================================
 * Solvation Free-Energy Components (solv_calc.c)
 * ========================================================================= */
double CALC_EL(const Atom *mol, int natoms, long int gr, const Solv *solv);
void   CALC_DISPREP(const Atom *mol, int natoms, const Solv *solv, long int num, double out_edrv[3]);
void   CALC_ECAV(const Atom *mol, int natoms, long int gr, const Solv *solv, double Vm, double out_gcav[3]);

/* Charge Model 5 conversion (cm5.c, exact port of cm5pac 2015) */
void   CONVERT_HIRSHFELD_TO_CM5(Atom *mol, int natoms, bool use_cm5m);

#endif /* UNISOLV_H */

