// test_user: values of the user for a compound of the database (CompoundDialog::applyUser, as the package
// applies them): (1) a d_c equal to that of the database gives the same model, bit by bit; (2) another d_c
// changes it; (3) with a saturation point (Tsat, Psat), d_c is fitted to it: the model reproduces Psat.
// Usage: test_user database key Tsat_K Psat_kPa (run from the folder of gcaeos.dll, with data\ next to it)
#include "gcaeos_dialog.h"
#include <cstdio>
#include <cmath>

static int nfail = 0;
static void check(const char *what, bool ok) {
	printf("  %-66s %s\n", what, ok ? "ok" : "FAIL");
	if (!ok) nfail++;
}

// Model of one compound from the lines of the database with the values of the user
static void *model(const std::wstring &db, const std::wstring &key, const std::map<std::wstring, CompoundDialog::UserValues> &u) {
	GCAEoSLib &lib = GCAEoSLib::get();
	std::string text = CompoundDialog::applyUser(CompoundDialog::selectedLines(db, {key}), u);
	wchar_t dir[MAX_PATH], tmp[MAX_PATH];
	GetTempPathW(MAX_PATH, dir);
	GetTempFileNameW(dir, L"gca", 0, tmp);
	std::ofstream(tmp, std::ios::binary) << text;
	void *h = nullptr;
	int bad = 0;
	int r = lib.create_db(CompoundDialog::narrow(tmp).c_str(), CompoundDialog::narrow(lib.folder + L"data\\").c_str(),
	                      CompoundDialog::narrow(key).c_str(), &h, &bad);
	DeleteFileW(tmp);
	if (r) printf("  create_db: %d\n", r);
	return r ? nullptr : h;
}

static void props(void *h, double T, double P, double out[2]) {
	double z = 1, Z, lnphi;
	int root;
	GCAEoSLib::get().phase_properties(h, T, P, &z, 1, &root, &Z, nullptr, &lnphi, nullptr, nullptr, nullptr, nullptr, nullptr,
	                                  nullptr);
	out[0] = Z;
	out[1] = lnphi;
}

int main(int argc, char **argv) {
	if (argc < 5) { printf("Usage: test_user database key Tsat_K Psat_kPa\n"); return 2; }
	std::wstring db = CompoundDialog::widen(argv[1]), key = CompoundDialog::widen(argv[2]);
	double Tsat = atof(argv[3]), Psat = atof(argv[4]);
	std::string line = CompoundDialog::selectedLines(db, {key});
	std::wstring dc = CompoundDialog::fieldOf(line, "DC");
	printf("test_user: %s, d_c of the database %ls\n", argv[2], dc.c_str());
	std::map<std::wstring, CompoundDialog::UserValues> none, same, other, sat;
	same[key].dc = dc;
	other[key].dc = L"5.5";
	sat[key].Tsat = CompoundDialog::widen(argv[3]);
	sat[key].Psat = CompoundDialog::widen(argv[4]);
	void *h0 = model(db, key, none), *h1 = model(db, key, same), *h2 = model(db, key, other), *h3 = model(db, key, sat);
	check("models built", h0 && h1 && h2 && h3);
	if (!(h0 && h1 && h2 && h3)) return 1;
	double a[2], b[2], c[2];
	props(h0, 0.8 * Tsat, 1e5, a);
	props(h1, 0.8 * Tsat, 1e5, b);
	props(h2, 0.8 * Tsat, 1e5, c);
	check("user d_c = d_c of the database: Z and ln phi identical", a[0] == b[0] && a[1] == b[1]);
	check("another user d_c: Z and ln phi change", a[0] != c[0] && a[1] != c[1]);
	double z = 1, P = 0, x, y, Zl, Zv;
	double P0 = 0;
	GCAEoSLib::get().flash_tvf(h0, Tsat, &z, 0, &P0, &x, &y, &Zl, &Zv);
	int r = GCAEoSLib::get().flash_tvf(h3, Tsat, &z, 0, &P, &x, &y, &Zl, &Zv);
	printf("  user saturation point: Psat(%.2f K) of the model = %.10g kPa (given %.10g; with the d_c of the database "
	       "%.10g)\n", Tsat, P / 1000, Psat, P0 / 1000);
	check("d_c fitted to the saturation point of the user: Psat reproduced (1e-8)", r == 0 && fabs(P / 1000 / Psat - 1) < 1e-8);
	for (void *h : {h0, h1, h2, h3}) GCAEoSLib::get().destroy(h);
	printf("%s (%d failure(s))\n", nfail ? "test_user: FAILED" : "test_user: OK", nfail);
	return nfail ? 1 : 0;
}
