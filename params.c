#define _POSIX_C_SOURCE 200809L
#include <unistd.h>

static FILE *OPEN_PARAM_FILE(const char *fname) {
    FILE *f = fopen(fname, "r");
    if (f) return f;

    char exe_dir[1024];
    ssize_t len = readlink("/proc/self/exe", exe_dir, sizeof(exe_dir) - 1);
    if (len > 0) {
        exe_dir[len] = '\0';
        char *slash = strrchr(exe_dir, '/');
        if (slash) {
            *(slash + 1) = '\0';
            char full_path[1200];
            snprintf(full_path, sizeof(full_path), "%s%s", exe_dir, fname);
            f = fopen(full_path, "r");
            if (f) return f;
        }
    }
    return NULL;
}

#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "unisolv.h"

/* Convert string to lowercase safely into fixed-size destination buffer */
static void STR_TOLOWER(char *dst, const char *src, size_t max_len) {
    size_t i = 0;
    for (; i + 1 < max_len && src[i] != '\0'; i++) {
        dst[i] = (char)tolower((unsigned char)src[i]);
    }
    dst[i] = '\0';
}

/* Strip C++-style inline comments ("// ...") and trailing whitespace */
static void STRIP_COMMENT_AND_TRIM(char *line) {
    char *cmt = strstr(line, "//");
    if (cmt != NULL) {
        *cmt = '\0';
    }
    size_t len = strlen(line);
    while (len > 0 && isspace((unsigned char)line[len - 1])) {
        line[--len] = '\0';
    }
}

/* =========================================================================
 * GET_ATOMIC_MASS:
 *   Returns standard atomic weight [g/mol] for elements H (Z=1) through
 *   U (Z=92), including full lanthanide series and transition metals.
 *   Returns -1.0 if symbol is unrecognized.
 * ========================================================================= */
double GET_ATOMIC_MASS(const char *el) {
    static const struct {
        const char *sym;
        double mass;
    } table[] = {
        {"h",  1.007825}, {"he", 4.002603}, {"li", 7.016005}, {"be", 9.012183},
        {"b", 11.009305}, {"c", 12.000000}, {"n", 14.003074}, {"o", 15.994915},
        {"f", 18.998403}, {"ne",19.992439}, {"na",22.989770}, {"mg",23.985045},
        {"al",26.981541}, {"si",27.976928}, {"p", 30.973763}, {"s", 31.972072},
        {"cl",34.968853}, {"ar",39.962383}, {"k", 38.963708}, {"ca",39.962591},
        {"sc",44.955914}, {"ti",47.947947}, {"v", 50.943963}, {"cr",51.940510},
        {"mn",54.938046}, {"fe",55.934939}, {"co",58.933198}, {"ni",57.935347},
        {"cu",62.929599}, {"zn",63.929145}, {"ga",68.925581}, {"ge",73.921179},
        {"as",74.921596}, {"se",79.916521}, {"br",78.918336}, {"kr",83.911506},
        {"rb",84.911700}, {"sr",87.905600}, {"y", 88.905400}, {"zr",89.904300},
        {"nb",92.906000}, {"mo",97.905500}, {"tc",98.906300}, {"ru",101.903700},
        {"rh",102.904800},{"pd",105.903200},{"ag",106.905090},{"cd",113.903600},
        {"in",114.904100},{"sn",117.901800},{"sb",120.903800},{"te",129.906700},
        {"i", 126.900400},{"xe",131.904200},{"cs",132.905429},{"ba",137.905000},
        {"la",138.906100},{"ce",140.116000},{"pr",140.907660},{"nd",144.242000},
        {"pm",145.000000},{"sm",150.360000},{"eu",151.964000},{"gd",157.250000},
        {"tb",158.925350},{"dy",162.500000},{"ho",164.930330},{"er",167.259000},
        {"tm",168.934220},{"yb",173.045000},{"lu",174.966800},{"hf",179.946800},
        {"ta",180.948000},{"w", 183.951000},{"re",186.956000},{"os",189.958600},
        {"ir",192.963300},{"pt",194.964800},{"au",196.966600},{"hg",201.970600},
        {"tl",204.974500},{"pb",207.976600},{"bi",208.980400},{"po",208.982500},
        {"at",210.987500},{"rn",222.017500},{"fr",223.019800},{"ra",226.025400},
        {"ac",227.027800},{"th",232.037700},{"pa",231.035880},{"u", 238.028910}
    };

    char low[8];
    STR_TOLOWER(low, el, sizeof(low));
    size_t n_entries = sizeof(table) / sizeof(table[0]);
    for (size_t i = 0; i < n_entries; i++) {
        if (strcmp(low, table[i].sym) == 0) {
            return table[i].mass;
        }
    }
    return -1.0;
}

/* =========================================================================
 * LOAD_PARAM_TABLE:
 *   Reads two-column element parameter tables (radii_el.txt, radii_cav.txt,
 *   radii_disp.txt, ki.txt). Returns number of entries read, or -1 on error.
 * ========================================================================= */
int LOAD_PARAM_TABLE(const char *filepath, char keys[][8], double vals[], int max_items) {
    FILE *f = fopen(filepath, "r");
    if (!f) {
        return -1;
    }

    char line[512];
    char kbuf[64];
    double v = 0.0;
    int count = 0;

    while (fgets(line, sizeof(line), f)) {
        STRIP_COMMENT_AND_TRIM(line);
        if (sscanf(line, "%63s %lf", kbuf, &v) == 2) {
            if (count < max_items) {
                STR_TOLOWER(keys[count], kbuf, 8);
                vals[count] = v;
                count++;
            }
        }
    }
    fclose(f);
    return count;
}

/* =========================================================================
 * LOOKUP_PARAM:
 *   Case-insensitive parameter lookup by element symbol with fallback.
 * ========================================================================= */
double LOOKUP_PARAM(const char *el, char keys[][8], const double vals[], int count, double fallback) {
    char low[8];
    STR_TOLOWER(low, el, sizeof(low));
    for (int i = 0; i < count; i++) {
        if (strcmp(low, keys[i]) == 0) {
            return vals[i];
        }
    }
    return fallback;
}

/* =========================================================================
 * LOAD_SOLVENT:
 *   Parses solv.txt for a block matching `solvname` (any alias on the `name`
 *   line). Computes molar mass M, number-density factor p, and Stokes-Einstein
 *   solvent radius R_solv if not explicitly specified.
 *   Returns 1 on success, 0 if solvent is missing or incomplete.
 * ========================================================================= */
int LOAD_SOLVENT(const char *filepath, const char *solvname, Solv *solv) {
    FILE *f = fopen(filepath, "r");
    if (!f) {
        return 0;
    }

    memset(solv, 0, sizeof(*solv));
    solv->param[0] = 1.0;
    solv->param[1] = 1.0;
    solv->param[2] = 1.0;

    char target[64];
    STR_TOLOWER(target, solvname, sizeof(target));

    char line[1024];
    bool found = false;

    while (fgets(line, sizeof(line), f)) {
        STRIP_COMMENT_AND_TRIM(line);
        if (line[0] == '\0') {
            continue;
        }

        char *tok = strtok(line, " \t\r\n");
        if (!tok) {
            continue;
        }

        char key[64];
        STR_TOLOWER(key, tok, sizeof(key));

        if (strcmp(key, "name") == 0) {
            if (found) {
                break; /* Reached the next solvent block */
            }
            while ((tok = strtok(NULL, " \t\r\n")) != NULL) {
                char alias[64];
                STR_TOLOWER(alias, tok, sizeof(alias));
                if (strcmp(alias, target) == 0) {
                    found = true;
                    strncpy(solv->name, target, sizeof(solv->name) - 1);
                    break;
                }
            }
        } else if (found) {
            if (strcmp(key, "den") == 0) {
                tok = strtok(NULL, " \t\r\n");
                if (tok && strcmp(tok, "..") != 0) solv->den = atof(tok);
            } else if (strcmp(key, "elements") == 0) {
                solv->n_el = 0;
                while ((tok = strtok(NULL, " \t\r\n")) != NULL && solv->n_el < 16) {
                    if (strcmp(tok, "..") == 0) break;
                    STR_TOLOWER(solv->el[solv->n_el++], tok, 8);
                }
            } else if (strcmp(key, "index") == 0) {
                int idx = 0;
                while ((tok = strtok(NULL, " \t\r\n")) != NULL && idx < 16) {
                    if (strcmp(tok, "..") == 0) break;
                    solv->N[idx++] = atof(tok);
                }
            } else if (strcmp(key, "rsolv") == 0) {
                tok = strtok(NULL, " \t\r\n");
                if (tok && strcmp(tok, "..") != 0) {
                    solv->rs = atof(tok);
                    solv->has_rsolv = true;
                }
            } else if (strcmp(key, "eps") == 0) {
                tok = strtok(NULL, " \t\r\n");
                if (tok && strcmp(tok, "..") != 0) solv->eps = atof(tok);
            } else if (strcmp(key, "diff") == 0) {
                tok = strtok(NULL, " \t\r\n");
                if (tok && strcmp(tok, "..") != 0) solv->diff = atof(tok);
            } else if (strcmp(key, "vis") == 0) {
                tok = strtok(NULL, " \t\r\n");
                if (tok && strcmp(tok, "..") != 0) solv->vis = atof(tok);
            } else if (strcmp(key, "param") == 0) {
                int j = 0;
                while ((tok = strtok(NULL, " \t\r\n")) != NULL && j < 3) {
                    solv->param[j++] = atof(tok);
                }
                if (j == 3) {
                    solv->has_param = true;
                }
            }
        }
    }
    fclose(f);

    if (!found || solv->n_el == 0 || solv->den <= 0.0 || solv->eps <= 0.0) {
        return 0;
    }

    /* Fallback Stokes-Einstein solvent radius if R_solv is omitted in solv.txt */
    if (!solv->has_rsolv) {
        if (solv->vis <= 0.0 || solv->diff <= 0.0) {
            return 0;
        }
        solv->rs = 1.27 * KB_SI * T_STD_K /
                   (6.0 * M_PI * solv->vis * 1e-3 * 1e-10 * solv->diff);
    }

    /* Compute solvent molar mass M [g/mol] and number-density factor p */
    double M_tot = 0.0;
    for (int i = 0; i < solv->n_el; i++) {
        double m = GET_ATOMIC_MASS(solv->el[i]);
        if (m < 0.0) {
            fprintf(stderr, "ERROR: Unknown solvent element '%s'\n", solv->el[i]);
            return 0;
        }
        M_tot += m * solv->N[i];
    }
    solv->M = M_tot;
    solv->p = solv->den * NA_EXACT * 1e-23 / (10.0 * solv->M);
    return 1;
}

