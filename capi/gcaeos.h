/*
 * gcaeos.h: C interface of the GCA-EoS package (src/capi.f90): model, phase properties and
 * flashes in SI units.
 *
 * Units: T [K], P [Pa], V [m3/mol], H [J/mol], S and Cp [J/(mol K)], molar mass [g/mol];
 * compositions in mole fractions (normalized inside). Arrays of the compounds have NC elements
 * (gcaeos_num_compounds), C indices from 0. Matrices are stored by columns:
 * a[i + NC*j] is element (i, j).
 *
 * Volume translation (Peneloux): Z, V, ln phi (and its derivatives in T and P) and H include the
 * translation c_i of the input file (cm3/mol, after M): V = V_EoS + sum x_i c_i, ln phi_i gains
 * c_i P/(R T), H gains P sum x_i c_i (and the H given to gcaeos_flash_ph is taken the same way);
 * S, Cp and the phase equilibrium do not change.
 *
 * Instances: gcaeos_create returns an opaque handle that holds the model and the memories of its
 * flashes (no global state). Use one instance per thread; free it with gcaeos_destroy.
 *
 * Return codes: 0 ok; > 0 code of the algorithm (see each function); < 0 errors of this
 * interface (GCAEOS_ERR_*). Optional outputs (marked "may be NULL") can be NULL.
 */
#ifndef GCAEOS_H
#define GCAEOS_H

#ifdef __cplusplus
extern "C" {
#endif

#define GCAEOS_ERR_HANDLE -1   /* null handle */
#define GCAEOS_ERR_FILE   -2   /* input file not found or not readable */
#define GCAEOS_ERR_DATA   -3   /* invalid data in the input file */
#define GCAEOS_ERR_ARG    -4   /* invalid argument (index, composition, T, P, phase) */
#define GCAEOS_ERR_SPACE  -5   /* output arrays too small (more phases than max_phases) */
#define GCAEOS_ERR_ROOT   -6   /* the model found no volume root */
#define GCAEOS_ERR_NOT_FOUND -7 /* a compound is not in the compound database */

/* Codes of the multiphase flashes (gcaeos_flash_tp, _ph, _ps) */
#define GCAEOS_MF_NO_CONV    1  /* not converged */
#define GCAEOS_MF_CYCLE      2  /* stability <-> split cycle limit */
#define GCAEOS_MF_THERMO     3  /* failure of the model */
#define GCAEOS_MF_MAX_PHASES 4  /* more phases than allowed */
#define GCAEOS_MF_BAD_INPUT  5  /* invalid feed */
#define GCAEOS_MF_NARROW     6  /* (P, H) or (P, S): jump of H or S at one T not solved */

/* Codes of the vapour-fraction flashes (gcaeos_flash_tvf, _pvf) */
#define GCAEOS_FLASH_NO_CONV 1  /* not converged */
#define GCAEOS_FLASH_THERMO  2  /* failure of the model */
#define GCAEOS_FLASH_INIT    3  /* initialization found neither phase */
#define GCAEOS_FLASH_T_SC    4  /* specified T above the largest Tc */

/* Phase kinds of the flash results */
#define GCAEOS_VAPOUR -1
#define GCAEOS_LIQUID  1
#define GCAEOS_FLUID   0       /* supercritical isotherm: a single root */
#define GCAEOS_SOLID   2       /* pure solid */

/* Loads a model from an input file in the format of GC3 (GCTHREE.DAT: line "model NC solid", the
 * GCA data of TPF/GC3, with the refit of d_c, and the block of pure solids if solid = 1; lines of
 * points are ignored). data_dir: directory of the group databases FOR010.DAT ... FOR015.DAT,
 * with its final separator ("" for the current directory). */
int gcaeos_create(const char *input_file, const char *data_dir, void **handle);

/* Loads a model with compounds of the compound database db_file (one line per compound, format in
 * src/gca_database.f90): compounds = CAS numbers or names separated by ";" or new lines, in the
 * order of the model. bad (may be NULL): index (1..NC) of the compound that caused an error.
 * Returns 0, GCAEOS_ERR_FILE, GCAEOS_ERR_NOT_FOUND or GCAEOS_ERR_DATA. */
int gcaeos_create_db(const char *db_file, const char *data_dir, const char *compounds, void **handle, int *bad);

/* Writes the system of those compounds as an input file of GC3 (out_file) that gcaeos_create reads
 * back into the same model: each compound with its name and CAS and, as saturation point, its own or
 * (0.7 Tc, Psat of the model), so that d_c is fitted back to itself; the user edits that point, d_c,
 * the parameters of the system, etc. Returns as gcaeos_create_db (GCAEOS_ERR_FILE also if out_file
 * cannot be written). */
int gcaeos_export_db(const char *db_file, const char *data_dir, const char *compounds, const char *out_file,
                     int *bad);

/* Compounds of a database, one line each: CAS \t name \t formula \t status ("ok", "no Cp",
 * "invalid"). Written to buf if it fits in len characters; returns the length needed (with the
 * null), or GCAEOS_ERR_FILE. */
int gcaeos_db_list(const char *db_file, char *buf, int len);

/* 1 if compound i (1..NC) has ideal-gas Cp coefficients (without them H and S lack the ideal-gas
 * part), 0 if not, < 0 error */
int gcaeos_has_cp(void *handle, int i);

void gcaeos_destroy(void *handle);
int gcaeos_version(char *buf, int len);

/* Number of compounds (< 0: error) */
int gcaeos_num_compounds(void *handle);

/* Compound i (1..NC): name and CAS number (null-terminated, at most len characters with the null;
 * the CAS is empty if the input file does not give it after the name), molar mass, critical
 * temperature and pressure, acentric factor. Outputs may be NULL. */
int gcaeos_compound(void *handle, int i, char *name, char *cas, int len, double *mw, double *tc,
                    double *pc, double *omega);

/* Properties of a fluid phase of composition x at T, P. phase: -1 vapour-like root, +1
 * liquid-like root, 0 root of lowest Gibbs energy. root (may be NULL): the root returned (-1,
 * +1), or +-2 if the requested one does not exist and the other one was returned.
 * Outputs (may be NULL): Z; V; lnphi[NC]; dlnphi_dT[NC] [1/K]; dlnphi_dP[NC] [1/Pa];
 * dlnphi_dn[NC*NC]: n dln(phi_i)/dn_j at [i + NC*j]; H, S (reference: pure ideal gases at T, and
 * 1 atm for S); Cp at constant composition (analytic). */
int gcaeos_phase_properties(void *handle, double T, double P, const double *x, int phase,
                            int *root, double *Z, double *V, double *lnphi, double *dlnphi_dT,
                            double *dlnphi_dP, double *dlnphi_dn, double *H, double *S, double *Cp);

/* Multiphase flashes (stability test included; pure solids if the input defines them).
 * max_phases: size of kind, beta, Z (and of x / NC); nphases: number of phases; kind[k]: one of
 * GCAEOS_VAPOUR, _LIQUID, _FLUID, _SOLID (for gcaeos_phase_properties of a fluid phase use
 * phase = kind); beta[k]: mol of phase k per mol of feed; x[i + NC*k]: mole fractions (a pure
 * solid: 1 for its component); Z[k] (may be NULL): compressibility factor (0 for a solid).
 * A component absent from the feed has x = 0 in every phase. */
int gcaeos_flash_tp(void *handle, double T, double P, const double *z, int max_phases,
                    int *nphases, int *kind, double *beta, double *x, double *Z);
/* (P, H) and (P, S): H [J/mol of feed], S [J/(mol of feed K)]; T: in estimate (<= 0: 300 K),
 * out result */
int gcaeos_flash_ph(void *handle, double P, const double *z, double H, double *T, int max_phases,
                    int *nphases, int *kind, double *beta, double *x, double *Z);
int gcaeos_flash_ps(void *handle, double P, const double *z, double S, double *T, int max_phases,
                    int *nphases, int *kind, double *beta, double *x, double *Z);

/* Vapour-fraction flashes: liquid and vapour only, no stability test (the flash of
 * TPfractionFlash; bubble and dew points with vf = 0 and 1). vf: mol of vapour per mol of feed.
 * P (tvf) or T (pvf): in estimate (<= 0: none, then that of the K-factors of Wilson), out result.
 * x, y [NC]: liquid and vapour; Zl, Zv may be NULL. A trivial solution (x = y, e.g. a bubble point
 * asked above the cricondenbar) is returned as GCAEOS_FLASH_NO_CONV. */
int gcaeos_flash_tvf(void *handle, double T, const double *z, double vf, double *P, double *x,
                     double *y, double *Zl, double *Zv);
int gcaeos_flash_pvf(void *handle, double P, const double *z, double vf, double *T, double *x,
                     double *y, double *Zl, double *Zv);

#ifdef __cplusplus
}
#endif

#endif
