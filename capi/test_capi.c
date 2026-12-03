/*
 * test_capi: test of the C interface of the GCA-EoS package (gcaeos.h), only through the interface.
 * Usage: test_capi input_file data_dir T[K] P[Pa] z_1 ... z_NC [novf]
 *   novf: skip the vapour-fraction flashes (liquid-vapour only: meaningless where the stable state has
 *   several liquids, e.g. timko at 172 K and 100 bar: three liquids, and the L-V "bubble point" there is
 *   metastable)
 * Checks (exit status 1 if any fails):
 *   - phase properties of both roots: dln(phi)/dT and dln(phi)/dP against central differences,
 *     Gibbs-Duhem (sum_i x_i n dln(phi_i)/dn_j = 0), symmetry of n dln(phi)/dn, sum_i x_i dln(phi_i)/dP
 *     = (Z - 1)/P, Cp (analytic) against differences of H, and Cp/T against differences of S;
 *   - TP flash: mass balance, equal fugacities (ln x + ln phi recalculated with phase = kind);
 *   - (P, H) and (P, S) flashes with H and S of the TP result (fluid phases only) from 1.1 T and
 *     0.9 T: the same T;
 *   - vapour-fraction flashes: bubble and dew points at P (pvf, no estimate: Wilson), then tvf at those T,`n *     from 1.05 P (there may be more than one bubble pressure at a T), must give P.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "gcaeos.h"

#define MAXC 30
#define MAXPH 34

static int nfail = 0;

static void check(int ok, const char *what, double value, double tol)
{
    printf("  %-58s %11.3e  (tol %.0e)  %s\n", what, value, tol, ok ? "ok" : "FAIL");
    if (!ok) nfail++;
}

int main(int argc, char **argv)
{
    void *h = NULL;
    int nc, i, j, k, info, root, ph, nph, kind[MAXPH];
    double T, P, z[MAXC], x[MAXC], Z, V, lnphi[MAXC], dT[MAXC], dP[MAXC], dn[MAXC * MAXC], H, S, Cp;
    double lp1[MAXC], lp2[MAXC], H1, H2, S1, S2, err, err2, sum;
    double beta[MAXPH], xs[MAXC * MAXPH], Zp[MAXPH], Tr, Pr, Ht, St, mu0[MAXC], bal[MAXC];
    double xl[MAXC], yv[MAXC], Tb, Td, Pb, Pd;
    char name[64], cas[64], ver[32];

    if (argc < 5) {
        printf("Usage: test_capi input_file data_dir T[K] P[Pa] z_1 ... z_NC\n");
        return 2;
    }
    gcaeos_version(ver, sizeof ver);
    info = gcaeos_create(argv[1], argv[2], &h);
    printf("gcaeos %s: create %s: info %d\n", ver, argv[1], info);
    if (info != 0) return 1;
    nc = gcaeos_num_compounds(h);
    T = atof(argv[3]);
    P = atof(argv[4]);
    if (argc < 5 + nc) {
        printf("  %d compounds: give %d mole fractions\n", nc, nc);
        return 2;
    }
    for (i = 0; i < nc; i++) z[i] = atof(argv[5 + i]);
    for (i = 1; i <= nc; i++) {
        double mw, tc, pc, om;
        gcaeos_compound(h, i, name, cas, sizeof name, &mw, &tc, &pc, &om);
        printf("  %2d %-10s %-12s M %8.3f g/mol  Tc %8.2f K  Pc %12.1f Pa  omega %7.4f  z %.6f\n", i, name, cas, mw, tc,
               pc, om, z[i - 1]);
    }

    /* Phase properties of both roots at the feed composition */
    for (ph = -1; ph <= 1; ph += 2) {
        double hT = 1e-5 * T, hP = 1e-5 * P;
        info = gcaeos_phase_properties(h, T, P, z, ph, &root, &Z, &V, lnphi, dT, dP, dn, &H, &S, &Cp);
        printf("phase %+d: info %d root %+d Z %.8f V %.6e m3/mol H %.4f J/mol S %.6f J/(mol K) Cp %.5f\n", ph,
               info, root, Z, V, H, S, Cp);
        if (info != 0) { nfail++; continue; }
        /* derivatives in T and P against central differences, with the same root */
        gcaeos_phase_properties(h, T + hT, P, z, root > 0 ? 1 : -1, NULL, NULL, NULL, lp1, NULL, NULL, NULL, &H1,
                                &S1, NULL);
        gcaeos_phase_properties(h, T - hT, P, z, root > 0 ? 1 : -1, NULL, NULL, NULL, lp2, NULL, NULL, NULL, &H2,
                                &S2, NULL);
        err = 0;
        for (i = 0; i < nc; i++) err = fmax(err, fabs((lp1[i] - lp2[i]) / (2 * hT) - dT[i]) / fmax(1e-3, fabs(dT[i])));
        check(err < 1e-5, "dln(phi)/dT vs differences (relative)", err, 1e-5);
        err = fabs((H1 - H2) / (2 * hT) - Cp) / Cp;
        check(err < 1e-6, "Cp (analytic) vs dH/dT by differences (relative)", err, 1e-6);
        err = fabs((S1 - S2) / (2 * hT) - Cp / T) / (Cp / T);
        check(err < 1e-5, "Cp/T vs dS/dT by differences (relative)", err, 1e-5);
        gcaeos_phase_properties(h, T, P + hP, z, root > 0 ? 1 : -1, NULL, NULL, NULL, lp1, NULL, NULL, NULL, NULL,
                                NULL, NULL);
        gcaeos_phase_properties(h, T, P - hP, z, root > 0 ? 1 : -1, NULL, NULL, NULL, lp2, NULL, NULL, NULL, NULL,
                                NULL, NULL);
        err = 0;
        for (i = 0; i < nc; i++) err = fmax(err, fabs((lp1[i] - lp2[i]) / (2 * hP) - dP[i]) * P);
        check(err < 1e-7, "P dln(phi)/dP vs differences (absolute)", err, 1e-7);
        sum = 0;
        for (i = 0; i < nc; i++) sum += z[i] * dP[i];
        err = fabs(sum - (Z - 1) / P) * P;
        check(err < 1e-10, "P sum x dln(phi)/dP - (Z - 1)", err, 1e-10);
        err = 0; err2 = 0;
        for (j = 0; j < nc; j++) {
            sum = 0;
            for (i = 0; i < nc; i++) {
                sum += z[i] * dn[i + nc * j];
                err2 = fmax(err2, fabs(dn[i + nc * j] - dn[j + nc * i]));
            }
            err = fmax(err, fabs(sum));
        }
        check(err < 1e-10, "Gibbs-Duhem sum_i x_i n dln(phi_i)/dn_j", err, 1e-10);
        check(err2 < 1e-10, "symmetry of n dln(phi)/dn", err2, 1e-10);
    }

    /* TP flash */
    info = gcaeos_flash_tp(h, T, P, z, MAXPH, &nph, kind, beta, xs, Zp);
    printf("TP flash: info %d, %d phase(s)\n", info, nph);
    if (info != 0) nfail++;
    for (i = 0; i < nc; i++) bal[i] = 0;
    for (k = 0; k < nph; k++) {
        printf("  phase %d kind %+d beta %.10f Z %.8f x", k, kind[k], beta[k], Zp[k]);
        for (i = 0; i < nc; i++) { printf(" %.8f", xs[i + nc * k]); bal[i] += beta[k] * xs[i + nc * k]; }
        printf("\n");
    }
    sum = 0;
    for (i = 0; i < nc; i++) sum += z[i];
    err = 0;
    for (i = 0; i < nc; i++) err = fmax(err, fabs(bal[i] - z[i] / sum));
    check(err < 1e-10, "mass balance", err, 1e-10);
    /* equal fugacities (fluid phases), H and S of the result */
    err = 0; Ht = 0; St = 0;
    int solids = 0, first = 1;
    for (k = 0; k < nph; k++) {
        if (kind[k] == GCAEOS_SOLID) { solids = 1; continue; }
        for (i = 0; i < nc; i++) x[i] = xs[i + nc * k];
        gcaeos_phase_properties(h, T, P, x, kind[k], NULL, NULL, NULL, lnphi, NULL, NULL, NULL, &H, &S, NULL);
        Ht += beta[k] * H; St += beta[k] * S;
        for (i = 0; i < nc; i++) {
            if (x[i] <= 0) continue;
            double mu = log(x[i]) + lnphi[i];
            if (first) mu0[i] = mu;
            else err = fmax(err, fabs(mu - mu0[i]) * fmin(1.0, z[i] / sum * 1e2));
        }
        first = 0;
    }
    check(err < 1e-6, "equal fugacities, |dln f| min(1, 100 z)", err, 1e-6);

    /* (P, H) and (P, S) with H and S of the TP result */
    if (!solids && info == 0) {
        Tr = 1.1 * T;
        info = gcaeos_flash_ph(h, P, z, Ht, &Tr, MAXPH, &nph, kind, beta, xs, NULL);
        printf("PH flash (H = %.6f J/mol, from %.2f K): info %d, T %.8f K, %d phase(s)\n", Ht, 1.1 * T, info, Tr, nph);
        check(info == 0 && fabs(Tr / T - 1) < 1e-7, "PH: |T/T_TP - 1|", fabs(Tr / T - 1), 1e-7);
        Tr = 0.9 * T;
        info = gcaeos_flash_ps(h, P, z, St, &Tr, MAXPH, &nph, kind, beta, xs, NULL);
        printf("PS flash (S = %.8f J/(mol K), from %.2f K): info %d, T %.8f K, %d phase(s)\n", St, 0.9 * T, info, Tr,
               nph);
        check(info == 0 && fabs(Tr / T - 1) < 1e-7, "PS: |T/T_TP - 1|", fabs(Tr / T - 1), 1e-7);
    }

    /* Bubble and dew points at P, then back with T */
    if (argc > 5 + nc && strcmp(argv[5 + nc], "novf") == 0) goto done;
    Tb = 0; Td = 0;
    info = gcaeos_flash_pvf(h, P, z, 0.0, &Tb, xl, yv, NULL, NULL);
    printf("bubble point at P: info %d, T %.8f K\n", info, Tb);
    if (info != 0) { printf("  bubble point: FAIL\n"); nfail++; }
    printf("  x"); for (i = 0; i < nc; i++) printf(" %.6f", xl[i]); printf("  y"); for (i = 0; i < nc; i++) printf(" %.6f", yv[i]); printf("\n");
    if (info == 0) {
        Pb = 1.05 * P;   /* estimate: at a given T there may be more than one bubble pressure */
        info = gcaeos_flash_tvf(h, Tb, z, 0.0, &Pb, xl, yv, NULL, NULL);
        check(info == 0 && fabs(Pb / P - 1) < 1e-7, "bubble: P from T_bubble, |P/P0 - 1|", fabs(Pb / P - 1), 1e-7);
    }
    info = gcaeos_flash_pvf(h, P, z, 1.0, &Td, xl, yv, NULL, NULL);
    printf("dew point at P: info %d, T %.8f K\n", info, Td);
    if (info != 0) { printf("  dew point: FAIL\n"); nfail++; }
    if (info == 0) {
        Pd = 1.05 * P;
        info = gcaeos_flash_tvf(h, Td, z, 1.0, &Pd, xl, yv, NULL, NULL);
        check(info == 0 && fabs(Pd / P - 1) < 1e-7, "dew: P from T_dew, |P/P0 - 1|", fabs(Pd / P - 1), 1e-7);
    }

done:
    gcaeos_destroy(h);
    printf("%s (%d failure(s))\n", nfail ? "test_capi: FAILED" : "test_capi: OK", nfail);
    return nfail ? 1 : 0;
}
