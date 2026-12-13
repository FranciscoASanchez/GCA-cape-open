// gcaeos_dll.h: run-time loading of gcaeos.dll (the C interface of the GCA-EoS package, capi/gcaeos.h)
// from the folder of this CAPE-OPEN module. Windows looks for the dependencies of a DLL in the folder
// of the executable (the simulator), not in that of the DLL; hence LoadLibrary with the full path and
// GetProcAddress for each function, done once per process.
#pragma once
#include <windows.h>
#include <string>
#include <stdexcept>

extern "C" {
typedef int (*gcaeos_create_t)(const char *, const char *, void **);
typedef void (*gcaeos_destroy_t)(void *);
typedef int (*gcaeos_version_t)(char *, int);
typedef int (*gcaeos_num_compounds_t)(void *);
typedef int (*gcaeos_compound_t)(void *, int, char *, char *, int, double *, double *, double *, double *);
typedef int (*gcaeos_phase_properties_t)(void *, double, double, const double *, int, int *, double *, double *, double *,
                                         double *, double *, double *, double *, double *, double *);
typedef int (*gcaeos_flash_spec_t)(void *, double, const double *, double, double *, int, int *, int *, double *, double *,
                                   double *);
typedef int (*gcaeos_flash_tp_t)(void *, double, double, const double *, int, int *, int *, double *, double *, double *);
typedef int (*gcaeos_flash_vf_t)(void *, double, const double *, double, double *, double *, double *, double *, double *);
typedef int (*gcaeos_create_db_t)(const char *, const char *, const char *, void **, int *);
typedef int (*gcaeos_db_list_t)(const char *, char *, int);
typedef int (*gcaeos_export_db_t)(const char *, const char *, const char *, const char *, int *);
typedef int (*gcaeos_has_cp_t)(void *, int);
}

struct GCAEoSLib {
	gcaeos_create_t create = nullptr;
	gcaeos_destroy_t destroy = nullptr;
	gcaeos_version_t version = nullptr;
	gcaeos_num_compounds_t num_compounds = nullptr;
	gcaeos_compound_t compound = nullptr;
	gcaeos_phase_properties_t phase_properties = nullptr;
	gcaeos_flash_tp_t flash_tp = nullptr;
	gcaeos_flash_spec_t flash_ph = nullptr, flash_ps = nullptr;
	gcaeos_flash_vf_t flash_tvf = nullptr, flash_pvf = nullptr;
	gcaeos_create_db_t create_db = nullptr;
	gcaeos_db_list_t db_list = nullptr;
	gcaeos_export_db_t export_db = nullptr;
	gcaeos_has_cp_t has_cp = nullptr;
	std::wstring folder;                 // folder of this module, with the final separator

	// The library, loaded at the first call (throws std::runtime_error if it fails)
	static GCAEoSLib &get() {
		static GCAEoSLib lib;
		if (!lib.create) lib.load();
		return lib;
	}

private:
	static void anchor() {}

	void load() {
		HMODULE self = nullptr;
		GetModuleHandleExW(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS | GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
		                   (LPCWSTR)&GCAEoSLib::anchor, &self);
		wchar_t path[MAX_PATH];
		DWORD n = GetModuleFileNameW(self, path, MAX_PATH);
		std::wstring p(path, n);
		folder = p.substr(0, p.find_last_of(L"\\/") + 1);
		HMODULE h = LoadLibraryW((folder + L"gcaeos.dll").c_str());
		if (!h) throw std::runtime_error("gcaeos.dll not found in the folder of the GCA-EoS CAPE-OPEN module");
		create = (gcaeos_create_t)GetProcAddress(h, "gcaeos_create");
		destroy = (gcaeos_destroy_t)GetProcAddress(h, "gcaeos_destroy");
		version = (gcaeos_version_t)GetProcAddress(h, "gcaeos_version");
		num_compounds = (gcaeos_num_compounds_t)GetProcAddress(h, "gcaeos_num_compounds");
		compound = (gcaeos_compound_t)GetProcAddress(h, "gcaeos_compound");
		phase_properties = (gcaeos_phase_properties_t)GetProcAddress(h, "gcaeos_phase_properties");
		flash_tp = (gcaeos_flash_tp_t)GetProcAddress(h, "gcaeos_flash_tp");
		flash_ph = (gcaeos_flash_spec_t)GetProcAddress(h, "gcaeos_flash_ph");
		flash_ps = (gcaeos_flash_spec_t)GetProcAddress(h, "gcaeos_flash_ps");
		flash_tvf = (gcaeos_flash_vf_t)GetProcAddress(h, "gcaeos_flash_tvf");
		flash_pvf = (gcaeos_flash_vf_t)GetProcAddress(h, "gcaeos_flash_pvf");
		create_db = (gcaeos_create_db_t)GetProcAddress(h, "gcaeos_create_db");
		db_list = (gcaeos_db_list_t)GetProcAddress(h, "gcaeos_db_list");
		export_db = (gcaeos_export_db_t)GetProcAddress(h, "gcaeos_export_db");
		has_cp = (gcaeos_has_cp_t)GetProcAddress(h, "gcaeos_has_cp");
		if (!create || !destroy || !num_compounds || !compound || !phase_properties || !flash_tp || !flash_ph || !flash_ps ||
		    !flash_tvf || !flash_pvf || !create_db || !db_list || !export_db || !has_cp) {
			create = nullptr;
			throw std::runtime_error("gcaeos.dll does not export the expected functions (old version?)");
		}
	}
};
