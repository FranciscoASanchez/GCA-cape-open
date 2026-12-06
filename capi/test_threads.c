/*
 * test_threads: the library used from several threads at once, as a simulator does (COCO creates and
 * uses property packages from several threads; with locals in static memory, the DLL crashed there).
 * Usage: test_threads input_file data_dir nthreads z_1 ... z_NC
 * Each thread creates its own instance (several times) and runs TP flashes on a grid of T and P,
 * followed by the dew point of the vapour and the bubble point of the liquid of each two-phase
 * result (as COCO does with the products) and a PH flash with H of the TP result, with stacks of 1 MB (the Windows default). The results
 * must be identical, bit by bit, to those of the same sequence run in the main thread before.
 * Exit status 1 if any thread fails or differs.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "gcaeos.h"
#ifdef _WIN32
#include <windows.h>
#else
#include <pthread.h>
#endif

#define MAXC 30
#define MAXPH 34
#define NT 12
#define NP 10
#define NOUT (NT * NP * 10)

static const char *input, *datadir;
static int nc;
static double z[MAXC];

typedef struct { double out[NOUT]; int status; } result_t;

static void run(result_t *r)
{
    void *h = NULL;
    int it, ip, rep, k = 0, nph, kind[MAXPH];
    double beta[MAXPH], xs[MAXC * MAXPH], Zp[MAXPH], xl[MAXC], yv[MAXC];
    r->status = 0;
    for (rep = 0; rep < 2; rep++) {           /* create and destroy again: creation must be safe too */
        if (h) gcaeos_destroy(h);
        if (gcaeos_create(input, datadir, &h)) { r->status = 1; return; }
    }
    memset(r->out, 0, sizeof r->out);
    for (it = 0; it < NT; it++) for (ip = 0; ip < NP; ip++) {
        double T = 280 + 12 * it, P = 1e5 * pow(10, ip / 5.0), Te, Pe;
        int info = gcaeos_flash_tp(h, T, P, z, MAXPH, &nph, kind, beta, xs, Zp);
        double *o = r->out + 10 * (it * NP + ip), Hk, Ht = 0, Tph;
        o[0] = info; o[1] = nph; o[2] = beta[0]; o[3] = xs[0];
        if (info == 0 && nph == 2) {
            Te = T; o[4] = gcaeos_flash_pvf(h, P, xs, kind[0] == -1 ? 1.0 : 0.0, &Te, xl, yv, NULL, NULL); o[5] = Te;
            Pe = P; o[6] = gcaeos_flash_tvf(h, T, xs + nc, kind[1] == -1 ? 1.0 : 0.0, &Pe, xl, yv, NULL, NULL); o[7] = Pe;
        }
        if (info == 0) {                       /* PH flash (deepest call chain) with H of the TP result */
            int j, root;
            for (j = 0; j < nph; j++) {
                gcaeos_phase_properties(h, T, P, xs + (size_t)nc * j, kind[j], &root, NULL, NULL, NULL, NULL,
                                        NULL, NULL, &Hk, NULL, NULL);
                Ht += beta[j] * Hk;
            }
            Tph = 1.1 * T;
            o[8] = gcaeos_flash_ph(h, P, z, Ht, &Tph, MAXPH, &nph, kind, beta, xs, Zp); o[9] = Tph;
        }
        k++;
    }
    gcaeos_destroy(h);
}

#ifdef _WIN32
static DWORD WINAPI thread_main(LPVOID p) { run((result_t *)p); return 0; }
#else
static void *thread_main(void *p) { run((result_t *)p); return NULL; }
#endif

int main(int argc, char **argv)
{
    int i, j, nth, nfail = 0;
    size_t stack = getenv("TEST_STACK_KB") ? (size_t)atoi(getenv("TEST_STACK_KB")) << 10 : (size_t)1 << 20;
    void *h;
    result_t *ref, *res;
    if (argc < 5) { printf("Usage: test_threads input_file data_dir nthreads z_1 ... z_NC\n"); return 2; }
    input = argv[1]; datadir = argv[2]; nth = atoi(argv[3]);
    if (gcaeos_create(input, datadir, &h)) { printf("create failed\n"); return 1; }
    nc = gcaeos_num_compounds(h);
    gcaeos_destroy(h);
    for (i = 0; i < nc; i++) z[i] = atof(argv[4 + i]);
    ref = malloc(sizeof *ref);
    res = malloc(nth * sizeof *res);
    if (!getenv("TEST_NO_REF")) run(ref);      /* sequential reference, main thread */
#ifdef _WIN32
    {
        HANDLE th[64];
        for (i = 0; i < nth; i++) th[i] = CreateThread(NULL, stack, thread_main, res + i, 0, NULL);
        WaitForMultipleObjects(nth, th, TRUE, INFINITE);
        for (i = 0; i < nth; i++) CloseHandle(th[i]);
    }
#else
    {
        pthread_t th[64];
        pthread_attr_t a;
        pthread_attr_init(&a);
        pthread_attr_setstacksize(&a, stack);
        for (i = 0; i < nth; i++) pthread_create(th + i, &a, thread_main, res + i);
        for (i = 0; i < nth; i++) pthread_join(th[i], NULL);
    }
#endif
    for (i = 0; i < nth; i++) {
        int ndiff = 0;
        if (res[i].status) nfail++;
        for (j = 0; j < NOUT; j++)
            if (memcmp(res[i].out + j, ref->out + j, sizeof(double)) && !(isnan(res[i].out[j]) && isnan(ref->out[j]))) ndiff++;
        if (ndiff) nfail++;
        printf("  thread %2d: status %d, values different from the sequential run: %d of %d\n", i, res[i].status, ndiff, NOUT);
    }
    printf("%s (%d threads, %d failure(s))\n", nfail ? "test_threads: FAILED" : "test_threads: OK", nth, nfail);
    return nfail ? 1 : 0;
}
