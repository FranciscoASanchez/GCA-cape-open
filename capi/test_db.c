/*
 * test_db: model from the compound database (gcaeos_create_db) against the same model from the input
 * file (gcaeos_create). Usage: test_db input_file database_file data_dir keys z_1 ... z_NC
 * keys: the compounds as CAS numbers or names separated by ";" (in the order of the input file).
 * Checks: the listing of the database; compounds, molar masses and critical constants equal; TP
 * flashes on a grid of T and P and phase properties identical bit by bit; errors for an absent
 * compound and a missing database. Exit status 1 if a check fails.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "gcaeos.h"

#define MAXC 30
#define MAXPH 34

static int nfail = 0;
static void check(const char *what, int ok)
{
    printf("  %-70s %s\n", what, ok ? "ok" : "FAIL");
    if (!ok) nfail++;
}

int main(int argc, char **argv)
{
    void *h1, *h2;
    int nc, i, it, ip, bad, n, ndiff = 0;
    double z[MAXC];
    char *list;
    if (argc < 6) { printf("Usage: test_db input_file database_file data_dir keys z_1 ... z_NC\n"); return 2; }
    if (gcaeos_create(argv[1], argv[3], &h1)) { printf("create failed\n"); return 1; }
    nc = gcaeos_num_compounds(h1);
    for (i = 0; i < nc; i++) z[i] = atof(argv[5 + i]);

    n = gcaeos_db_list(argv[2], NULL, 0);
    check("listing: length", n > 1);
    list = malloc(n);
    check("listing: written", gcaeos_db_list(argv[2], list, n) == n && (int)strlen(list) == n - 1);
    printf("%s", list);
    free(list);

    i = gcaeos_create_db(argv[2], argv[3], argv[4], &h2, &bad);
    printf("  create_db: %d (bad %d)\n", i, bad);
    check("create_db", i == 0 && gcaeos_num_compounds(h2) == nc);
    if (i) return 1;
    for (i = 1; i <= nc; i++) {
        char n1[64], n2[64], c1[64], c2[64];
        double a[4], b[4];
        gcaeos_compound(h1, i, n1, c1, 64, a, a + 1, a + 2, a + 3);
        gcaeos_compound(h2, i, n2, c2, 64, b, b + 1, b + 2, b + 3);
        printf("  %-12s %-12s | %-12s %-12s  Cp %d\n", n1, c1, n2, c2, gcaeos_has_cp(h2, i));
        if (memcmp(a, b, sizeof a)) ndiff++;
    }
    check("molar masses and critical constants identical", ndiff == 0);

    ndiff = 0;
    for (it = 0; it < 8; it++) for (ip = 0; ip < 8; ip++) {
        double T = 280 + 20 * it, P = 1e5 * (1 + 20 * ip);
        int n1, n2, k1[MAXPH], k2[MAXPH], r1, r2;
        double b1[MAXPH], b2[MAXPH], x1[MAXC * MAXPH], x2[MAXC * MAXPH], Z1[MAXPH], Z2[MAXPH], p1[3 + MAXC], p2[3 + MAXC];
        int i1 = gcaeos_flash_tp(h1, T, P, z, MAXPH, &n1, k1, b1, x1, Z1);
        int i2 = gcaeos_flash_tp(h2, T, P, z, MAXPH, &n2, k2, b2, x2, Z2);
        if (i1 != i2 || n1 != n2 || memcmp(b1, b2, n1 * sizeof(double)) || memcmp(x1, x2, (size_t)n1 * nc * sizeof(double))
            || memcmp(Z1, Z2, n1 * sizeof(double))) ndiff++;
        gcaeos_phase_properties(h1, T, P, z, 1, &r1, p1, NULL, p1 + 3, NULL, NULL, NULL, p1 + 1, p1 + 2, NULL);
        gcaeos_phase_properties(h2, T, P, z, 1, &r2, p2, NULL, p2 + 3, NULL, NULL, NULL, p2 + 1, p2 + 2, NULL);
        if (r1 != r2 || memcmp(p1, p2, (3 + nc) * sizeof(double))) ndiff++;
    }
    printf("  points different: %d of 128\n", ndiff);
    check("TP flashes and phase properties identical (64 points)", ndiff == 0);

    /* export to an input file and back: the same model (d_c fitted back to itself, to the tolerance of the fit) */
    {
        void *h3 = NULL;
        double dmax = 0;
        i = gcaeos_export_db(argv[2], argv[3], argv[4], "test_db_export.txt", &bad);
        check("export_db", i == 0);
        i = gcaeos_create("test_db_export.txt", argv[3], &h3);
        check("create from the exported file", i == 0 && gcaeos_num_compounds(h3) == nc);
        if (!i) {
            for (it = 0; it < 8; it++) for (ip = 0; ip < 8; ip++) {
                double T = 280 + 20 * it, P = 1e5 * (1 + 20 * ip), p2[3 + MAXC], p3[3 + MAXC];
                int r2, r3, k;
                gcaeos_phase_properties(h2, T, P, z, 1, &r2, p2, NULL, p2 + 3, NULL, NULL, NULL, p2 + 1, p2 + 2, NULL);
                gcaeos_phase_properties(h3, T, P, z, 1, &r3, p3, NULL, p3 + 3, NULL, NULL, NULL, p3 + 1, p3 + 2, NULL);
                for (k = 0; k < 3 + nc; k++) {
                    double d = fabs(p3[k] - p2[k]) / (fabs(p2[k]) > 1 ? fabs(p2[k]) : 1);
                    if (d > dmax) dmax = d;
                }
            }
            printf("  exported file vs database: max relative difference %.2e\n", dmax);
            check("model from the exported file: Z, H, S, ln phi within 1e-9", dmax < 1e-9);
            gcaeos_destroy(h3);
        }
    }
    gcaeos_destroy(h2);

    i = gcaeos_create_db(argv[2], argv[3], "124-38-9;no such compound", &h2, &bad);
    check("absent compound: GCAEOS_ERR_NOT_FOUND, index 2", i == GCAEOS_ERR_NOT_FOUND && bad == 2 && h2 == NULL);
    i = gcaeos_create_db("no_such_file.csv", argv[3], "124-38-9", &h2, &bad);
    check("missing database: GCAEOS_ERR_FILE", i == GCAEOS_ERR_FILE && gcaeos_db_list("no_such_file.csv", NULL, 0) == GCAEOS_ERR_FILE);
    gcaeos_destroy(h1);
    printf("%s (%d failure(s))\n", nfail ? "test_db: FAILED" : "test_db: OK", nfail);
    return nfail ? 1 : 0;
}
