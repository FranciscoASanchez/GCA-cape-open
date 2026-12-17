// GCAEoSPropertyPackage.h: CAPE-OPEN Thermo 1.1 stand-alone property package of the GCA-EoS (COBIA).
// Skeleton generated with COBIA_CodeGen (/n /P, then /A with the Thermo interfaces of CAPEOPEN_1_2);
// the calculations are those of gcaeos.dll (src/capi.f90, capi/gcaeos.h), loaded by gcaeos_dll.h.
//
// C++ beyond Fortran 90 (CLAUDE.md asks to describe it in this layer):
//   - the class derives from COBIA templates (CapeOpenObject<T> and one "adapter" per CAPE-OPEN
//     interface): each adapter turns the binary interface of COBIA into calls to the methods of this
//     class with the same names (CRTP: the template receives this class as its argument);
//   - COBIA::CapeString / CapeArrayReal / CapeArrayString are thin wrappers of interfaces owned by the
//     caller: inputs are read (c_str(), [i]), outputs are sized with resize() and then written;
//   - CapeStringImpl / CapeArrayRealImpl are local containers passed to the material object;
//   - errors are reported by throwing COBIA::cape_open_error (COBIA turns it into a CAPE-OPEN error).
//
// Configuration (Edit), two sources of the model:
//   - the compound database (gcaeos_dialog.h): the user chooses the compounds (CAS or name) of a database
//     file (by default data\compounds.csv next to this module); the lines of the chosen compounds are
//     saved with the simulation, which then gives the same results even if the database changes (Edit
//     reads the database again);
//   - an input file of the GC3/TPF format (GCTHREE.DAT: "model NC solid", the GCA data with an optional
//     CAS number after each compound name, and the solid block); its path and content are saved with
//     the simulation (ICapePersist): a simulation opened elsewhere uses the saved content.
// The group databases FOR010.DAT ... FOR015.DAT are taken from the folder of the database or input file
// if FOR010.DAT is there, else from the folder "data" next to this module.
// Without a configuration, the environment variable GCAEOS_INPUT may give the input file (tests).
//
// Phases: Vapor, Liquid, Liquid2 (fluids). Units: SI (K, Pa, J/mol, m3/mol), mole basis.
#pragma once
#include <COBIA.h>
#include <vector>
#include <map>
#include <string>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <commdlg.h>
#include "gcaeos_dll.h"
#include "gcaeos_dialog.h"

class GCAEoSPropertyPackage :
	public COBIA::CapeOpenObject<GCAEoSPropertyPackage>,
	public CAPEOPEN_1_2::CapeIdentificationAdapter<GCAEoSPropertyPackage>,
	public CAPEOPEN_1_2::CapeUtilitiesAdapter<GCAEoSPropertyPackage>,
	public CAPEOPEN_1_2::CapeThermoCompoundsAdapter<GCAEoSPropertyPackage>,
	public CAPEOPEN_1_2::CapeThermoPhasesAdapter<GCAEoSPropertyPackage>,
	public CAPEOPEN_1_2::CapeThermoPropertyRoutineAdapter<GCAEoSPropertyPackage>,
	public CAPEOPEN_1_2::CapeThermoEquilibriumRoutineAdapter<GCAEoSPropertyPackage>,
	public CAPEOPEN_1_2::CapeThermoMaterialContextAdapter<GCAEoSPropertyPackage>,
	public CAPEOPEN_1_2::CapeThermoUniversalConstantAdapter<GCAEoSPropertyPackage>,
	public CAPEOPEN_1_2::CapePersistAdapter<GCAEoSPropertyPackage> {

	// Identification
	std::wstring name = L"GCA-EoS", description = L"GCA-EoS property package";
	// Configuration and model instance (gcaeos.dll)
	std::wstring inputPath, dataDir;     // input file and folder of the group databases
	std::string inputText;               // content of the input file (saved with the simulation)
	bool fromDatabase = false;           // source of the model: compound database (true) or input file
	std::wstring dbPath;                 // compound database
	std::vector<std::wstring> dbKeys;    // compounds of the model (CAS, or name if without CAS)
	std::string dbText;                  // their lines of the database (saved with the simulation)
	std::map<std::wstring, CompoundDialog::UserValues> dbUser;   // values of the user (saturation point or d_c)
	void *model = nullptr;               // gcaeos instance
	int nc = 0;
	std::vector<std::wstring> compIds, casNos;
	std::vector<double> mw, tc, pc, omega;
	bool dirty = false;
	// Material object of the current calculation
	CAPEOPEN_1_2::CapeThermoMaterial material;

	static const int NPHASES = 3;
	static const wchar_t *labelOf(int i) { static const wchar_t *l[NPHASES] = {L"Vapor", L"Liquid", L"Liquid2"}; return l[i]; }
	static const wchar_t *phaseAggregation(int i) { return i == 0 ? L"Vapor" : L"Liquid"; }
	static int phaseIndex(const COBIA::CapeString &label) {
		for (int i = 0; i < NPHASES; i++) if (label.icompare(labelOf(i)) == 0) return i;
		throw COBIA::cape_open_error(L"GCA-EoS: unknown phase label");
	}
	static std::wstring widen(const std::string &s) {
		int n = MultiByteToWideChar(CP_ACP, 0, s.c_str(), -1, nullptr, 0);
		std::wstring w(n > 0 ? n - 1 : 0, L'\0');
		if (n > 1) MultiByteToWideChar(CP_ACP, 0, s.c_str(), -1, &w[0], n);
		return w;
	}
	static std::string narrow(const std::wstring &w) {
		int n = WideCharToMultiByte(CP_ACP, 0, w.c_str(), -1, nullptr, 0, nullptr, nullptr);
		std::string s(n > 0 ? n - 1 : 0, '\0');
		if (n > 1) WideCharToMultiByte(CP_ACP, 0, w.c_str(), -1, &s[0], n, nullptr, nullptr);
		return s;
	}
	static std::string trim(const char *c) {
		std::string s(c);
		size_t a = s.find_first_not_of(" \t"), b = s.find_last_not_of(" \t");
		return a == std::string::npos ? std::string() : s.substr(a, b - a + 1);
	}
	static void fail(const std::wstring &message) { throw COBIA::cape_open_error(message.c_str()); }

	// The model, or an error if the package is not configured. Without a configuration (Edit or a saved
	// simulation), the environment variable GCAEOS_INPUT may give the input file (tests, batch use).
	void checkModel() {
		if (!model) {
			wchar_t buf[2048], keys[2048];
			DWORD n = GetEnvironmentVariableW(L"GCAEOS_INPUT", buf, 2048);
			if (n > 0 && n < 2048) {
				inputPath = buf;
				inputText.clear();
				fromDatabase = false;
				loadModel();
			}
			// or GCAEOS_DB (database file) and GCAEOS_COMPOUNDS (CAS numbers or names separated by ";")
			n = GetEnvironmentVariableW(L"GCAEOS_DB", buf, 2048);
			DWORD m = GetEnvironmentVariableW(L"GCAEOS_COMPOUNDS", keys, 2048);
			if (!model && n > 0 && n < 2048 && m > 0 && m < 2048) {
				dbPath = buf;
				dbKeys.clear();
				std::wstring k = keys;
				for (size_t a = 0; a <= k.size();) {
					size_t b = k.find(L';', a);
					if (b == std::wstring::npos) b = k.size();
					if (b > a) dbKeys.push_back(k.substr(a, b - a));
					a = b + 1;
				}
				fromDatabase = true;
				loadFromDatabase(false);
			}
		}
		if (!model) fail(L"GCA-EoS: the property package is not configured (use Edit to choose the compounds)");
	}

	// Loads the model from its source: the saved lines of the compound database, or the input file
	void loadModel() {
		if (fromDatabase) loadFromDatabase(true);
		else loadFromFile();
	}

	// Folder of the group databases: that of the file if FOR010.DAT is there, else data\ next to this module
	static std::wstring groupFolder(const std::wstring &file) {
		std::wstring folder = file.substr(0, file.find_last_of(L"\\/") + 1);
		return (GetFileAttributesW((folder + L"FOR010.DAT").c_str()) != INVALID_FILE_ATTRIBUTES) ? folder
		       : GCAEoSLib::get().folder + L"data\\";
	}

	// Loads the model with the compounds dbKeys of the compound database: from dbPath (and keeps their lines
	// in dbText), or from the saved dbText (a saved simulation, or dbPath missing); with the values of the
	// user (dbUser) applied to those lines
	void loadFromDatabase(bool fromSaved) {
		GCAEoSLib &lib = GCAEoSLib::get();
		if (model) { lib.destroy(model); model = nullptr; nc = 0; }
		std::wstring path = dbPath, temp;
		bool saved = fromSaved || GetFileAttributesW(dbPath.c_str()) == INVALID_FILE_ATTRIBUTES;
		if (saved && dbText.empty()) fail(L"GCA-EoS: compound database not found: " + dbPath);
		if (!saved) dbText = CompoundDialog::selectedLines(dbPath, dbKeys);
		if (saved || !dbUser.empty()) {
			wchar_t dir[MAX_PATH], tmp[MAX_PATH];
			GetTempPathW(MAX_PATH, dir);
			GetTempFileNameW(dir, L"gca", 0, tmp);
			temp = path = tmp;
			std::ofstream(path, std::ios::binary) << CompoundDialog::applyUser(dbText, dbUser);
		}
		std::string keys;
		for (auto &k : dbKeys) keys += (keys.empty() ? "" : ";") + narrow(k);
		void *h = nullptr;
		int bad = 0;
		int info = lib.create_db(narrow(path).c_str(), narrow(groupFolder(dbPath)).c_str(), keys.c_str(), &h, &bad);
		if (!temp.empty()) DeleteFileW(temp.c_str());
		if (info != 0) {
			std::wstring who = (bad >= 1 && bad <= (int)dbKeys.size()) ? dbKeys[bad - 1] : L"?";
			if (info == -2) fail(L"GCA-EoS: the compound database could not be read: " + dbPath);
			if (info == -7) fail(L"GCA-EoS: compound " + who + L" is not in the database " + dbPath);
			fail(L"GCA-EoS: the model could not be built (code " + std::to_wstring(info) + L"; compound " + who +
			     L": invalid data, its d_c could not be fitted to its saturation point, or the group databases are missing)");
		}
		model = h;
		readCompounds();
	}

	// Loads the model from inputPath (or, if it does not exist, from the saved inputText)
	void loadFromFile() {
		GCAEoSLib &lib = GCAEoSLib::get();
		if (model) { lib.destroy(model); model = nullptr; nc = 0; }
		std::wstring path = inputPath;
		if (GetFileAttributesW(path.c_str()) == INVALID_FILE_ATTRIBUTES) {
			if (inputText.empty()) fail(L"GCA-EoS: input file not found: " + inputPath);
			wchar_t tmp[MAX_PATH];
			GetTempPathW(MAX_PATH, tmp);
			path = std::wstring(tmp) + L"GCAEoS_input.txt";
			std::ofstream(path, std::ios::binary) << inputText;
		} else {
			std::ifstream f(path, std::ios::binary);
			std::stringstream ss;
			ss << f.rdbuf();
			inputText = ss.str();
		}
		dataDir = groupFolder(path);
		void *h = nullptr;
		int info = lib.create(narrow(path).c_str(), narrow(dataDir).c_str(), &h);
		if (info != 0) fail(L"GCA-EoS: the input file could not be read (code " + std::to_wstring(info) + L"): " + path);
		model = h;
		readCompounds();
	}

	// Compounds of the loaded model and their constants
	void readCompounds() {
		GCAEoSLib &lib = GCAEoSLib::get();
		nc = lib.num_compounds(model);
		compIds.assign(nc, L""); casNos.assign(nc, L"");
		mw.assign(nc, 0); tc.assign(nc, 0); pc.assign(nc, 0); omega.assign(nc, 0);
		for (int i = 0; i < nc; i++) {
			char nm[64], cas[64];
			lib.compound(model, i + 1, nm, cas, 64, &mw[i], &tc[i], &pc[i], &omega[i]);
			compIds[i] = widen(trim(nm));
			casNos[i] = widen(trim(cas));
		}
	}

	// Composition of a phase (or Overall) from the material object
	void getTPx(const COBIA::CapeString &label, double &T, double &P, std::vector<double> &x) {
		COBIA::CapeArrayRealImpl comp;
		material.GetTPFraction(label, T, P, comp);
		if ((int)comp.size() != nc) fail(L"GCA-EoS: the material has a number of compounds different from the package");
		x.assign(comp.begin(), comp.end());
	}

	// Column solvers (e.g. ChemSep) may pass slightly negative mole fractions during their iterations:
	// those down to -NEG_TOL are taken as 0; anything else invalid is reported with its value
	void cleanFractions(std::vector<double> &x, double T, double P) {
		const double NEG_TOL = 1e-6;
		double sum = 0;
		for (int i = 0; i < nc; i++) {
			if (!std::isfinite(x[i]) || x[i] < -NEG_TOL)
				fail(L"GCA-EoS: invalid mole fraction of " + compIds[i] + L": " + std::to_wstring(x[i]) +
				     L" (T = " + std::to_wstring(T) + L" K, P = " + std::to_wstring(P) + L" Pa)");
			if (x[i] < 0) x[i] = 0;
			sum += x[i];
		}
		if (sum > 0) return;
		// All zero: an absent phase (e.g. the vapour of a stage of a column run as a supercritical extractor,
		// or a phase not yet initialized by the solver). Its properties have no meaning, but the solver needs
		// finite values: those at the overall composition of the material if it has one, else at equal
		// mole fractions
		std::vector<double> z;
		try {
			COBIA::CapeArrayRealImpl comp;
			material.GetOverallProp(COBIA::CapeStringImpl(L"fraction"), COBIA::CapeStringImpl(L"mole"), comp);
			z.assign(comp.begin(), comp.end());
		} catch (...) {
			z.clear();
		}
		double sz = 0;
		bool ok = (int)z.size() == nc;
		for (int i = 0; ok && i < nc; i++) {
			if (!std::isfinite(z[i])) ok = false;
			else sz += (z[i] > 0 ? z[i] : 0.0);
		}
		for (int i = 0; i < nc; i++) x[i] = ok && sz > 0 ? (z[i] > 0 ? z[i] : 0.0)/sz : 1.0/nc;
	}

	// Phase properties from gcaeos.dll; root -1 vapour-like, +1 liquid-like
	struct PhaseProps {
		int root = 0;
		double Z = 0, V = 0, H = 0, S = 0, Cp = 0;
		std::vector<double> lnphi, dT, dP, dn;
	};
	PhaseProps phaseProps(double T, double P, const std::vector<double> &x0, int phase, bool derivatives) {
		PhaseProps p;
		std::vector<double> x(x0);
		cleanFractions(x, T, P);
		if (!(T > 0) || !std::isfinite(T) || !(P > 0) || !std::isfinite(P))
			fail(L"GCA-EoS: invalid temperature or pressure: T = " + std::to_wstring(T) + L" K, P = " + std::to_wstring(P) + L" Pa");
		p.lnphi.resize(nc); p.dT.resize(nc); p.dP.resize(nc);
		if (derivatives) p.dn.resize((size_t)nc * nc);
		int info = GCAEoSLib::get().phase_properties(model, T, P, x.data(), phase, &p.root, &p.Z, &p.V, p.lnphi.data(), p.dT.data(),
		                                             p.dP.data(), derivatives ? p.dn.data() : nullptr, &p.H, &p.S, &p.Cp);
		if (info != 0) fail(L"GCA-EoS: phase property calculation failed (code " + std::to_wstring(info) + L")");
		return p;
	}

public:

	const COBIA::CapeStringImpl getDescriptionForErrorSource() {
		return COBIA::CapeStringImpl((L"GCA-EoS property package " + name).c_str());
	}

	//Registration info

	static const COBIA::CapeUUID getObjectUUID() {
		//Class UUID = 03B825E0-C16F-4340-8DD2-78D9DCB4AC66
		return COBIA::CapeUUID{{0x03,0xb8,0x25,0xe0,0xc1,0x6f,0x43,0x40,0x8d,0xd2,0x78,0xd9,0xdc,0xb4,0xac,0x66}};
	}

	static void Register(COBIA::CapePMCRegistrar registrar) {
		registrar.putName(COBIATEXT("GCA-EoS"));
		registrar.putDescription(COBIATEXT("GCA-EoS: group contribution equation of state with association (multiphase flash)"));
		registrar.putCapeVersion(COBIATEXT("1.1"));
		registrar.putComponentVersion(COBIATEXT("0.1.0"));
		registrar.putAbout(COBIATEXT("GCA-EoS property package (free distribution). Group contribution with association equation of state; multiphase flash with stability test."));
		registrar.putProgId(COBIATEXT("GCAEoS.PropertyPackage.1"));
		registrar.putVersionIndependentProgId(COBIATEXT("GCAEoS.PropertyPackage"));
		registrar.addCatID(CAPEOPEN::categoryId_StandAlonePropertyPackage);
	}

	GCAEoSPropertyPackage() {
	}

	~GCAEoSPropertyPackage() {
		if (model) GCAEoSLib::get().destroy(model);
	}

	//CAPEOPEN_1_2::ICapeIdentification

	void getComponentName(/*out*/ COBIA::CapeString name) { name.set(this->name.c_str()); }
	void putComponentName(/*in*/ COBIA::CapeString name) { this->name = name.c_str(); dirty = true; }
	void getComponentDescription(/*out*/ COBIA::CapeString desc) { desc.set(description.c_str()); }
	void putComponentDescription(/*in*/ COBIA::CapeString desc) { description = desc.c_str(); dirty = true; }

	//CAPEOPEN_1_2::ICapeUtilities

	CAPEOPEN_1_2::CapeCollection<CAPEOPEN_1_2::CapeParameter> getParameters() {
		throw COBIA::cape_open_error(COBIAERR_NotImplemented);
	}

	void putSimulationContext(/*in*/ CAPEOPEN_1_2::CapeSimulationContext context) {
	}

	void Initialize() {
	}

	void Terminate() {
		material.clear();
		if (model) { GCAEoSLib::get().destroy(model); model = nullptr; nc = 0; }
	}

	// Configuration: compounds of the database (dialog), or an input file
	CAPEOPEN_1_2::CapeEditResult Edit(/*in*/ COBIA::CapeWindowId parent) {
		CompoundDialog dlg;
		dlg.dbPath = dbPath.empty() ? GCAEoSLib::get().folder + L"data\\compounds.csv" : dbPath;
		if (fromDatabase) { dlg.keys = dbKeys; dlg.user = dbUser; }
		else for (int i = 0; i < nc; i++) dlg.keys.push_back(casNos[i].empty() ? compIds[i] : casNos[i]);   // from an input file
		int r = dlg.run((HWND)parent);
		if (r == CompoundDialog::CANCEL) return CAPEOPEN_1_2::CAPE_NOT_MODIFIED;
		if (r == CompoundDialog::INPUT_FILE) return editInputFile(parent);
		bool oldFrom = fromDatabase;
		std::wstring oldPath = dbPath;
		std::vector<std::wstring> oldKeys = dbKeys;
		std::string oldText = dbText;
		auto oldUser = dbUser;
		fromDatabase = true;
		dbPath = dlg.dbPath;
		dbKeys = dlg.keys;
		dbUser = dlg.user;
		try {
			loadFromDatabase(false);
		} catch (...) {
			fromDatabase = oldFrom; dbPath = oldPath; dbKeys = oldKeys; dbText = oldText; dbUser = oldUser;
			try { if (fromDatabase ? !dbText.empty() : !(inputPath.empty() && inputText.empty())) loadModel(); } catch (...) {}
			throw;
		}
		dirty = true;
		std::wstring msg = L"GCA-EoS: " + std::to_wstring(nc) + L" compounds from the database\n" + dbPath + L"\n\n";
		for (int i = 0; i < nc; i++) {
			auto u = i < (int)dbKeys.size() ? dbUser.find(dbKeys[i]) : dbUser.end();
			msg += compIds[i] + (casNos[i].empty() ? L"" : L"  (" + casNos[i] + L")");
			if (u != dbUser.end())
				msg += !u->second.Tsat.empty() ? L"   d_c fitted to Psat(" + u->second.Tsat + L" K) = " + u->second.Psat + L" kPa"
				                               : L"   d_c = " + u->second.dc + (u->second.Tc.empty() ? L"" : L", Tc = " + u->second.Tc + L" K");
			msg += L"\n";
		}
		MessageBoxW((HWND)parent, msg.c_str(), L"GCA-EoS", MB_OK | MB_ICONINFORMATION);
		return CAPEOPEN_1_2::CAPE_MODIFIED;
	}

	// Choice of an input file of the GC3/TPF format
	CAPEOPEN_1_2::CapeEditResult editInputFile(COBIA::CapeWindowId parent) {
		wchar_t file[MAX_PATH] = L"";
		if (!inputPath.empty()) wcsncpy_s(file, inputPath.c_str(), MAX_PATH - 1);
		OPENFILENAMEW ofn = {};
		ofn.lStructSize = sizeof(ofn);
		ofn.hwndOwner = (HWND)parent;
		ofn.lpstrFilter = L"GCA-EoS input (GC3/TPF format)\0*.txt;*.dat;*.DAT\0All files\0*.*\0";
		ofn.lpstrFile = file;
		ofn.nMaxFile = MAX_PATH;
		ofn.lpstrTitle = L"GCA-EoS: input file with the compounds (GC3/TPF format)";
		ofn.Flags = OFN_FILEMUSTEXIST | OFN_PATHMUSTEXIST;
		if (!GetOpenFileNameW(&ofn)) return CAPEOPEN_1_2::CAPE_NOT_MODIFIED;
		std::wstring old = inputPath;
		std::string oldText = inputText;
		inputPath = file;
		inputText.clear();
		try {
			loadFromFile();
		} catch (...) {
			inputPath = old; inputText = oldText;
			try { if (fromDatabase ? !dbText.empty() : !(inputPath.empty() && inputText.empty())) loadModel(); } catch (...) {}
			throw;
		}
		fromDatabase = false;
		dirty = true;
		std::wstring msg = L"GCA-EoS: " + std::to_wstring(nc) + L" compounds loaded from\n" + inputPath + L"\n\n";
		for (int i = 0; i < nc; i++) msg += compIds[i] + (casNos[i].empty() ? L"" : L"  (" + casNos[i] + L")") + L"\n";
		MessageBoxW((HWND)parent, msg.c_str(), L"GCA-EoS", MB_OK | MB_ICONINFORMATION);
		return CAPEOPEN_1_2::CAPE_MODIFIED;
	}

	//CAPEOPEN_1_2::ICapeThermoCompounds

	void GetCompoundConstant(/*in*/ COBIA::CapeArrayString props,/*in*/ COBIA::CapeArrayString compIds,/*out*/ COBIA::CapeBoolean &containsMissingValues,/*out*/ COBIA::CapeArrayValue propVals) {
		checkModel();
		std::vector<int> idx;
		if (compIds.size() == 0) {
			for (int i = 0; i < nc; i++) idx.push_back(i);
		} else {
			for (size_t k = 0; k < compIds.size(); k++) idx.push_back(compoundIndex(compIds[k]));
		}
		containsMissingValues = false;
		propVals.resize(props.size() * idx.size());
		size_t n = 0;
		for (size_t k = 0; k < idx.size(); k++) {
			int i = idx[k];
			for (size_t j = 0; j < props.size(); j++, n++) {
				COBIA::CapeString p = props[j];
				COBIA::CapeValue v = propVals[n];
				if (p.icompare(L"molecularWeight") == 0) v.setRealValue(mw[i]);
				else if (p.icompare(L"criticalTemperature") == 0) v.setRealValue(tc[i]);
				else if (p.icompare(L"criticalPressure") == 0) v.setRealValue(pc[i]);
				else if (p.icompare(L"acentricFactor") == 0) v.setRealValue(omega[i]);
				else if (p.icompare(L"casRegistryNumber") == 0 && !casNos[i].empty()) v.setStringValue(casNos[i].c_str());
				else { v.clear(); containsMissingValues = true; }
			}
		}
	}

	int compoundIndex(const COBIA::CapeString &id) {
		for (int i = 0; i < nc; i++) if (id.icompare(compIds[i].c_str()) == 0) return i;
		fail(std::wstring(L"GCA-EoS: unknown compound ") + id.c_str());
		return -1;
	}

	void GetCompoundList(/*out*/ COBIA::CapeArrayString compIds,/*out*/ COBIA::CapeArrayString formulae,/*out*/ COBIA::CapeArrayString names,/*out*/ COBIA::CapeArrayReal boilTemps,/*out*/ COBIA::CapeArrayReal molwts,/*out*/ COBIA::CapeArrayString casnos) {
		checkModel();
		compIds.resize(nc); formulae.resize(nc); names.resize(nc); boilTemps.resize(nc); molwts.resize(nc); casnos.resize(nc);
		for (int i = 0; i < nc; i++) {
			compIds[i].set(this->compIds[i].c_str());
			formulae[i].set(L"");
			names[i].set(this->compIds[i].c_str());
			boilTemps[i] = CapeRealUNDEFINED;
			molwts[i] = mw[i];
			casnos[i].set(casNos[i].c_str());
		}
	}

	void getConstPropList(/*out*/ COBIA::CapeArrayString props) {
		const wchar_t *l[] = {L"molecularWeight", L"criticalTemperature", L"criticalPressure", L"acentricFactor", L"casRegistryNumber"};
		props.resize(5);
		for (int i = 0; i < 5; i++) props[i].set(l[i]);
	}

	COBIA::CapeInteger getNumCompounds() {
		checkModel();
		return nc;
	}

	void GetPDependentProperty(/*in*/ COBIA::CapeArrayString props,/*in*/ COBIA::CapeReal pressure,/*in*/ COBIA::CapeArrayString compIds,/*out*/ COBIA::CapeBoolean &containsMissingValues,/*out*/ COBIA::CapeArrayReal propVals) {
		throw COBIA::cape_open_error(COBIAERR_NotImplemented);
	}

	void getPDependentPropList(/*out*/ COBIA::CapeArrayString props) { props.resize(0); }

	void GetTDependentProperty(/*in*/ COBIA::CapeArrayString props,/*in*/ COBIA::CapeReal temperature,/*in*/ COBIA::CapeArrayString compIds,/*out*/ COBIA::CapeBoolean &containsMissingValues,/*out*/ COBIA::CapeArrayReal propVals) {
		throw COBIA::cape_open_error(COBIAERR_NotImplemented);
	}

	void getTDependentPropList(/*out*/ COBIA::CapeArrayString props) { props.resize(0); }

	//CAPEOPEN_1_2::ICapeThermoPhases

	COBIA::CapeInteger getNumPhases() { return NPHASES; }

	void GetPhaseInfo(/*in*/ COBIA::CapeString phaseLabel,/*in*/ COBIA::CapeString phaseAttribute,/*out*/ COBIA::CapeValue value) {
		int i = phaseIndex(phaseLabel);
		if (phaseAttribute.icompare(L"StateOfAggregation") == 0) value.setStringValue(phaseAggregation(i));
		else if (phaseAttribute.icompare(L"KeyCompoundId") == 0) value.clear();
		else if (phaseAttribute.icompare(L"ExcludedCompoundId") == 0) value.clear();
		else if (phaseAttribute.icompare(L"DensityDescription") == 0) value.setStringValue(i == 0 ? L"Light" : (i == 1 ? L"Light" : L"Heavy"));
		else if (phaseAttribute.icompare(L"UserDescription") == 0) value.setStringValue(labelOf(i));
		else if (phaseAttribute.icompare(L"TypeOfSolid") == 0) value.clear();
		else throw COBIA::cape_open_error(COBIAERR_NotImplemented);
	}

	void GetPhaseList(/*out*/ COBIA::CapeArrayString phaseLabels,/*out*/ COBIA::CapeArrayString stateOfAggregation,/*out*/ COBIA::CapeArrayString keyCompoundId) {
		phaseLabels.resize(NPHASES); stateOfAggregation.resize(NPHASES); keyCompoundId.resize(NPHASES);
		for (int i = 0; i < NPHASES; i++) {
			phaseLabels[i].set(labelOf(i));
			stateOfAggregation[i].set(phaseAggregation(i));
			keyCompoundId[i].set(L"");
		}
	}

	//CAPEOPEN_1_2::ICapeThermoPropertyRoutine

	// fFlags: 1 ln phi, 2 d/dT, 4 d/dP, 8 n d/dn (CapeFugacityFlag)
	void CalcAndGetLnPhi(/*in*/ COBIA::CapeString phaseLabel,/*in*/ COBIA::CapeReal temperature,/*in*/ COBIA::CapeReal pressure,/*in*/ COBIA::CapeArrayReal moleFraction,/*in*/ COBIA::CapeInteger fFlags,/*out*/ COBIA::CapeArrayReal lnPhi,/*out*/ COBIA::CapeArrayReal lnPhiDT,/*out*/ COBIA::CapeArrayReal lnPhiDP,/*out*/ COBIA::CapeArrayReal lnPhiDn) {
		checkModel();
		int i = phaseIndex(phaseLabel);
		std::vector<double> x(moleFraction.begin(), moleFraction.end());
		if ((int)x.size() != nc) fail(L"GCA-EoS: wrong number of mole fractions");
		PhaseProps p = phaseProps(temperature, pressure, x, i == 0 ? -1 : 1, (fFlags & 8) != 0);
		if (fFlags & 1) lnPhi.set(p.lnphi);
		if (fFlags & 2) lnPhiDT.set(p.dT);
		if (fFlags & 4) lnPhiDP.set(p.dP);
		if (fFlags & 8) lnPhiDn.set(p.dn);
	}

	void CalcSinglePhaseProp(/*in*/ COBIA::CapeArrayString props,/*in*/ COBIA::CapeString phaseLabel) {
		checkModel();
		if (!material) fail(L"GCA-EoS: no material object");
		int ip = phaseIndex(phaseLabel);
		double T, P;
		std::vector<double> x;
		getTPx(phaseLabel, T, P, x);
		bool derivatives = false;
		for (size_t k = 0; k < props.size(); k++) {
			COBIA::CapeString pr = props[k];
			if (std::wstring(pr.c_str()).find(L".Dmoles") != std::wstring::npos) derivatives = true;
		}
		PhaseProps p = phaseProps(T, P, x, ip == 0 ? -1 : 1, derivatives);
		double mwm = 0;
		for (int i = 0; i < nc; i++) mwm += x[i]*mw[i];
		for (size_t k = 0; k < props.size(); k++) {
			COBIA::CapeString pr = props[k];
			std::vector<double> v;
			const wchar_t *basis = L"mole";
			if (pr.icompare(L"fugacityCoefficient") == 0) { for (double l : p.lnphi) v.push_back(std::exp(l)); basis = L""; }
			else if (pr.icompare(L"logFugacityCoefficient") == 0) { v = p.lnphi; basis = L""; }
			else if (pr.icompare(L"logFugacityCoefficient.Dtemperature") == 0) { v = p.dT; basis = L""; }
			else if (pr.icompare(L"logFugacityCoefficient.Dpressure") == 0) { v = p.dP; basis = L""; }
			else if (pr.icompare(L"logFugacityCoefficient.Dmoles") == 0) { v = p.dn; basis = L""; }
			else if (pr.icompare(L"fugacity") == 0) { for (int i = 0; i < nc; i++) v.push_back(x[i]*std::exp(p.lnphi[i])*P); basis = L""; }
			else if (pr.icompare(L"logFugacity") == 0) { for (int i = 0; i < nc; i++) v.push_back(std::log(x[i]*P) + p.lnphi[i]); basis = L""; }
			else if (pr.icompare(L"enthalpy") == 0) v.push_back(p.H);
			else if (pr.icompare(L"entropy") == 0) v.push_back(p.S);
			else if (pr.icompare(L"gibbsEnergy") == 0) v.push_back(p.H - T*p.S);
			else if (pr.icompare(L"heatCapacityCp") == 0) v.push_back(p.Cp);
			else if (pr.icompare(L"enthalpy.Dtemperature") == 0) v.push_back(p.Cp);
			else if (pr.icompare(L"entropy.Dtemperature") == 0) v.push_back(p.Cp/T);
			else if (pr.icompare(L"volume") == 0) v.push_back(p.V);
			else if (pr.icompare(L"density") == 0) v.push_back(1/p.V);
			else if (pr.icompare(L"compressibilityFactor") == 0) { v.push_back(p.Z); basis = L""; }
			else if (pr.icompare(L"molecularWeight") == 0) { v.push_back(mwm); basis = L""; }
			else fail(std::wstring(L"GCA-EoS: property not supported: ") + pr.c_str());
			COBIA::CapeArrayRealImpl values;
			values.resize(v.size());
			for (size_t i = 0; i < v.size(); i++) values[i] = v[i];
			material.SetSinglePhaseProp(pr, phaseLabel, COBIA::CapeStringImpl(basis), values);
		}
	}

	// Two-phase properties: kvalue and logKvalue of the pair of phases (phaseLabels[0], phaseLabels[1]):
	// K_i = phi_i(phase 2)/phi_i(phase 1), each phase at T, P and its composition in the material object
	// (equal to x_i(phase 1)/x_i(phase 2) at equilibrium, e.g. y/x for {Vapor, Liquid}). No surface tension.
	static std::vector<std::wstring> twoPhaseProps() { return {L"kvalue", L"logKvalue"}; }

	void CalcTwoPhaseProp(/*in*/ COBIA::CapeArrayString props,/*in*/ COBIA::CapeArrayString phaseLabels) {
		checkModel();
		if (!material) fail(L"GCA-EoS: no material object");
		if (phaseLabels.size() != 2) fail(L"GCA-EoS: two-phase properties need two phase labels");
		std::vector<double> lnphi[2];
		for (int j = 0; j < 2; j++) {
			COBIA::CapeString lab = phaseLabels[j];
			int ip = phaseIndex(lab);
			double T, P;
			std::vector<double> x;
			getTPx(lab, T, P, x);
			lnphi[j] = phaseProps(T, P, x, ip == 0 ? -1 : 1, false).lnphi;
		}
		for (size_t k = 0; k < props.size(); k++) {
			COBIA::CapeString pr = props[k];
			bool logK = pr.icompare(L"logKvalue") == 0;
			if (!logK && pr.icompare(L"kvalue") != 0) fail(std::wstring(L"GCA-EoS: two-phase property not supported: ") + pr.c_str());
			COBIA::CapeArrayRealImpl values;
			values.resize(nc);
			for (int i = 0; i < nc; i++) {
				double lk = lnphi[1][i] - lnphi[0][i];
				values[i] = logK ? lk : std::exp(lk);
			}
			material.SetTwoPhaseProp(pr, phaseLabels, COBIA::CapeStringImpl(L""), values);
		}
	}

	COBIA::CapeBoolean CheckSinglePhasePropSpec(/*in*/ COBIA::CapeString property,/*in*/ COBIA::CapeString phaseLabel) {
		for (int i = 0; i < NPHASES; i++) {
			if (phaseLabel.icompare(labelOf(i)) != 0) continue;
			COBIA::CapeArrayStringImpl l;
			std::vector<std::wstring> props = singlePhaseProps();
			for (const std::wstring &p : props) if (property.icompare(p.c_str()) == 0) return true;
		}
		return false;
	}

	COBIA::CapeBoolean CheckTwoPhasePropSpec(/*in*/ COBIA::CapeString property,/*in*/ COBIA::CapeArrayString phaseLabels) {
		if (phaseLabels.size() != 2) return false;
		for (int j = 0; j < 2; j++) {
			bool known = false;
			for (int i = 0; i < NPHASES; i++) if (phaseLabels[j].icompare(labelOf(i)) == 0) known = true;
			if (!known) return false;
		}
		for (const std::wstring &p : twoPhaseProps()) if (property.icompare(p.c_str()) == 0) return true;
		return false;
	}

	static std::vector<std::wstring> singlePhaseProps() {
		return {L"fugacityCoefficient", L"logFugacityCoefficient", L"logFugacityCoefficient.Dtemperature",
		        L"logFugacityCoefficient.Dpressure", L"logFugacityCoefficient.Dmoles", L"fugacity", L"logFugacity",
		        L"enthalpy", L"entropy", L"gibbsEnergy", L"heatCapacityCp", L"enthalpy.Dtemperature", L"entropy.Dtemperature",
		        L"volume", L"density", L"compressibilityFactor", L"molecularWeight"};
	}

	void getSinglePhasePropList(/*out*/ COBIA::CapeArrayString props) {
		std::vector<std::wstring> l = singlePhaseProps();
		props.resize(l.size());
		for (size_t i = 0; i < l.size(); i++) props[i].set(l[i].c_str());
	}

	void getTwoPhasePropList(/*out*/ COBIA::CapeArrayString props) {
		std::vector<std::wstring> l = twoPhaseProps();
		props.resize(l.size());
		for (size_t i = 0; i < l.size(); i++) props[i].set(l[i].c_str());
	}

	//CAPEOPEN_1_2::ICapeThermoEquilibriumRoutine

	// Specification: {property, basis, phase}; supported pairs: temperature + pressure (TP flash), pressure +
	// enthalpy or entropy (Overall), and temperature or pressure + phaseFraction of Vapor (mole basis: the
	// vapour-fraction flash, liquid and vapour only)
	struct Spec { std::wstring prop, basis, phase; };
	static Spec readSpec(COBIA::CapeArrayString &s) {
		Spec r;
		if (s.size() > 0) r.prop = s[0].c_str();
		if (s.size() > 1) r.basis = s[1].c_str();
		if (s.size() > 2) r.phase = s[2].c_str();
		return r;
	}
	static bool is(const std::wstring &a, const wchar_t *b) { return _wcsicmp(a.c_str(), b) == 0; }

	COBIA::CapeBoolean CheckEquilibriumSpec(/*in*/ COBIA::CapeArrayString specification1,/*in*/ COBIA::CapeArrayString specification2,/*in*/ COBIA::CapeString solutionType) {
		return specSupported(readSpec(specification1), readSpec(specification2), solutionType);
	}

	static bool specSupported(Spec a, Spec b, const COBIA::CapeString &solutionType) {
		if (!(solutionType.empty() || solutionType.icompare(L"Unspecified") == 0)) return false;
		if (is(b.prop, L"temperature") || is(b.prop, L"pressure")) std::swap(a, b);
		if (is(a.prop, L"temperature") && is(b.prop, L"pressure")) return true;
		if (is(a.prop, L"pressure") && (is(b.prop, L"temperature") || is(b.prop, L"enthalpy") || is(b.prop, L"entropy"))) return true;
		if ((is(a.prop, L"temperature") || is(a.prop, L"pressure")) && is(b.prop, L"phaseFraction") && is(b.phase, L"Vapor")) return true;
		return false;
	}

	void CalcEquilibrium(/*in*/ COBIA::CapeArrayString specification1,/*in*/ COBIA::CapeArrayString specification2,/*in*/ COBIA::CapeString solutionType) {
		checkModel();
		if (!material) fail(L"GCA-EoS: no material object");
		if (!specSupported(readSpec(specification1), readSpec(specification2), solutionType)) fail(L"GCA-EoS: equilibrium specification not supported");
		GCAEoSLib &lib = GCAEoSLib::get();
		Spec a = readSpec(specification1), b = readSpec(specification2);
		if (is(b.prop, L"temperature") || is(b.prop, L"pressure")) std::swap(a, b);
		if (is(a.prop, L"pressure") && is(b.prop, L"temperature")) std::swap(a, b);
		// Phases allowed by the simulator
		COBIA::CapeArrayStringImpl presentLabels;
		COBIA::CapeArrayEnumerationImpl<CAPEOPEN_1_2::CapePhaseStatus> presentStatus;
		material.GetPresentPhases(presentLabels, presentStatus);
		bool allowed[NPHASES] = {false, false, false};
		for (size_t k = 0; k < presentLabels.size(); k++) {
			for (int i = 0; i < NPHASES; i++) if (_wcsicmp(presentLabels[k].c_str(), labelOf(i)) == 0) allowed[i] = true;
		}
		// Overall state. Not GetOverallTPFraction: in a flash without T specified (e.g. P and H) the material
		// has no temperature, and that call fails (COCO: "Temperature is not set"). Composition and the
		// specified variables are read one by one; T and P not specified are only estimates (NaN if absent).
		auto overall = [&](const wchar_t *prop, const wchar_t *basis) {
			COBIA::CapeArrayRealImpl r;
			material.GetOverallProp(COBIA::CapeStringImpl(prop), COBIA::CapeStringImpl(basis), r);
			if (r.size() < 1) fail(std::wstring(L"GCA-EoS: overall ") + prop + L" not available");
			return r[0];
		};
		auto estimate = [&](const wchar_t *prop) {
			try {
				COBIA::CapeArrayRealImpl r;
				material.GetOverallProp(COBIA::CapeStringImpl(prop), COBIA::CapeStringImpl(L""), r);
				if (r.size() >= 1 && std::isfinite(r[0]) && r[0] > 0) return (double)r[0];
			} catch (...) {
			}
			return 0.0;
		};
		std::vector<double> z;
		{
			COBIA::CapeArrayRealImpl comp;
			material.GetOverallProp(COBIA::CapeStringImpl(L"fraction"), COBIA::CapeStringImpl(L"mole"), comp);
			z.assign(comp.begin(), comp.end());
			if ((int)z.size() != nc) fail(L"GCA-EoS: the material has a number of compounds different from the package");
		}
		{
			// slightly negative fractions of a solver taken as 0 (as in cleanFractions); an empty feed is an error
			double sz = 0;
			for (int i = 0; i < nc; i++) {
				if (!std::isfinite(z[i]) || z[i] < -1e-6)
					fail(L"GCA-EoS: invalid overall mole fraction of " + compIds[i] + L": " + std::to_wstring(z[i]));
				if (z[i] < 0) z[i] = 0;
				sz += z[i];
			}
			if (!(sz > 0)) fail(L"GCA-EoS: all overall mole fractions are zero");
		}
		bool Tspec = is(a.prop, L"temperature"), Pspec = is(a.prop, L"pressure") || is(b.prop, L"pressure");
		double T = Tspec ? overall(L"temperature", L"") : estimate(L"temperature");
		double P = Pspec ? overall(L"pressure", L"") : estimate(L"pressure");
		const int MAXPH = 34;
		int nph = 0, kind[MAXPH];
		std::vector<double> beta(MAXPH), xs((size_t)nc*MAXPH), Zp(MAXPH);
		int info = 0;
		if (is(a.prop, L"temperature") && is(b.prop, L"pressure")) {
			info = lib.flash_tp(model, T, P, z.data(), MAXPH, &nph, kind, beta.data(), xs.data(), Zp.data());
		} else if (is(a.prop, L"pressure") && is(b.prop, L"enthalpy")) {
			double H = overall(L"enthalpy", L"mole");
			double Tw = T > 0 && std::isfinite(T) ? T : 0;
			info = lib.flash_ph(model, P, z.data(), H, &Tw, MAXPH, &nph, kind, beta.data(), xs.data(), Zp.data());
			T = Tw;
		} else if (is(a.prop, L"pressure") && is(b.prop, L"entropy")) {
			double S = overall(L"entropy", L"mole");
			double Tw = T > 0 && std::isfinite(T) ? T : 0;
			info = lib.flash_ps(model, P, z.data(), S, &Tw, MAXPH, &nph, kind, beta.data(), xs.data(), Zp.data());
			T = Tw;
		} else {
			// vapour fraction
			COBIA::CapeArrayRealImpl r;
			material.GetSinglePhaseProp(COBIA::CapeStringImpl(L"phaseFraction"), COBIA::CapeStringImpl(L"Vapor"),
			                            COBIA::CapeStringImpl(L"mole"), r);
			if (r.size() < 1) fail(L"GCA-EoS: vapour fraction not available");
			double vf = r[0];
			std::vector<double> xl(nc), yv(nc);
			double Zl = 0, Zv = 0;
			if (is(a.prop, L"temperature")) {
				double Pw = P > 0 && std::isfinite(P) ? P : 0;
				info = lib.flash_tvf(model, T, z.data(), vf, &Pw, xl.data(), yv.data(), &Zl, &Zv);
				P = Pw;
			} else {
				double Tw = T > 0 && std::isfinite(T) ? T : 0;
				info = lib.flash_pvf(model, P, z.data(), vf, &Tw, xl.data(), yv.data(), &Zl, &Zv);
				T = Tw;
			}
			if (info != 0) fail(L"GCA-EoS: vapour-fraction flash failed (code " + std::to_wstring(info) + L")");
			nph = 0;
			if (vf > 0) { kind[nph] = -1; beta[nph] = vf; Zp[nph] = Zv; for (int i = 0; i < nc; i++) xs[(size_t)nph*nc + i] = yv[i]; nph++; }
			if (vf < 1) { kind[nph] = 1; beta[nph] = 1 - vf; Zp[nph] = Zl; for (int i = 0; i < nc; i++) xs[(size_t)nph*nc + i] = xl[i]; nph++; }
		}
		if (info != 0) fail(L"GCA-EoS: flash failed (code " + std::to_wstring(info) + L")");
		// Labels: the fluid phase with the largest Z that is not liquid-like is Vapor; the remaining fluid
		// phases are liquids, Liquid the lightest (largest Z), Liquid2 the next one
		std::vector<int> order;
		for (int k = 0; k < nph; k++) {
			if (kind[k] == 2) fail(L"GCA-EoS: a pure solid phase was found; solids are not supported in this version");
			order.push_back(k);
		}
		std::sort(order.begin(), order.end(), [&](int p, int q) { return Zp[p] > Zp[q]; });
		std::vector<int> label(nph, -1);
		int next = 0;
		if (!order.empty() && kind[order[0]] != 1 && allowed[0]) { label[order[0]] = 0; next = 1; }
		int nliq = 1;
		for (size_t m = next; m < order.size(); m++) {
			if (nliq >= NPHASES) fail(L"GCA-EoS: more liquid phases than supported");
			label[order[m]] = nliq++;
		}
		for (int k = 0; k < nph; k++) {
			if (label[k] < 0 || !allowed[label[k]]) {
				if (label[k] == 0 && !allowed[0]) fail(L"GCA-EoS: a vapour phase was found but it is not allowed by the simulator");
				fail(L"GCA-EoS: the equilibrium has more liquid phases than allowed by the simulator");
			}
		}
		// Results: present phases, phase fractions and compositions, T and P
		COBIA::CapeArrayStringImpl labels;
		COBIA::CapeArrayEnumerationImpl<CAPEOPEN_1_2::CapePhaseStatus> status;
		labels.resize(nph);
		status.resize(nph);
		for (int k = 0; k < nph; k++) {
			labels[k] = COBIA::CapeStringImpl(labelOf(label[k]));
			status[k] = CAPEOPEN_1_2::CAPE_ATEQUILIBRIUM;
		}
		material.SetPresentPhases(labels, status);
		COBIA::CapeArrayRealImpl one, comp, tv, pv;
		one.resize(1); tv.resize(1); pv.resize(1); comp.resize(nc);
		tv[0] = T; pv[0] = P;
		for (int k = 0; k < nph; k++) {
			COBIA::CapeStringImpl lab(labelOf(label[k]));
			one[0] = beta[k];
			material.SetSinglePhaseProp(COBIA::CapeStringImpl(L"phaseFraction"), lab, COBIA::CapeStringImpl(L"mole"), one);
			for (int i = 0; i < nc; i++) comp[i] = xs[(size_t)k*nc + i];
			material.SetSinglePhaseProp(COBIA::CapeStringImpl(L"fraction"), lab, COBIA::CapeStringImpl(L"mole"), comp);
			material.SetSinglePhaseProp(COBIA::CapeStringImpl(L"temperature"), lab, COBIA::CapeStringImpl(L""), tv);
			material.SetSinglePhaseProp(COBIA::CapeStringImpl(L"pressure"), lab, COBIA::CapeStringImpl(L""), pv);
		}
		material.SetOverallProp(COBIA::CapeStringImpl(L"temperature"), COBIA::CapeStringImpl(L""), tv);
		material.SetOverallProp(COBIA::CapeStringImpl(L"pressure"), COBIA::CapeStringImpl(L""), pv);
	}

	//CAPEOPEN_1_2::ICapeThermoMaterialContext

	void SetMaterial(/*in*/ CAPEOPEN_1_2::CapeThermoMaterial material) { this->material = material; }
	void UnsetMaterial() { material.clear(); }

	//CAPEOPEN_1_2::ICapeThermoUniversalConstant

	void GetUniversalConstant(/*in*/ COBIA::CapeString constantId,/*out*/ COBIA::CapeValue constantValue) {
		if (constantId.icompare(L"avogadroConstant") == 0) constantValue.setRealValue(6.02214076e23);
		else if (constantId.icompare(L"boltzmannConstant") == 0) constantValue.setRealValue(1.380649e-23);
		else if (constantId.icompare(L"idealGasStateReferencePressure") == 0) constantValue.setRealValue(101325.0);
		else if (constantId.icompare(L"molarGasConstant") == 0) constantValue.setRealValue(8.314462618);
		else if (constantId.icompare(L"speedOfLightInVacuum") == 0) constantValue.setRealValue(299792458.0);
		else if (constantId.icompare(L"standardAccelerationOfGravity") == 0) constantValue.setRealValue(9.80665);
		else fail(std::wstring(L"GCA-EoS: unknown universal constant ") + constantId.c_str());
	}

	void getUniversalConstantList(/*out*/ COBIA::CapeArrayString constantIdList) {
		const wchar_t *l[] = {L"avogadroConstant", L"boltzmannConstant", L"idealGasStateReferencePressure", L"molarGasConstant",
		                      L"speedOfLightInVacuum", L"standardAccelerationOfGravity"};
		constantIdList.resize(6);
		for (int i = 0; i < 6; i++) constantIdList[i].set(l[i]);
	}

	//CAPEOPEN_1_2::ICapePersist

	void Save(/*in*/ CAPEOPEN_1_2::CapePersistWriter writer,/*in*/ COBIA::CapeBoolean clearDirty) {
		writer.Add(COBIA::CapeStringImpl(L"name"), COBIA::CapeStringImpl(name.c_str()));
		writer.Add(COBIA::CapeStringImpl(L"description"), COBIA::CapeStringImpl(description.c_str()));
		writer.Add(COBIA::CapeStringImpl(L"inputPath"), COBIA::CapeStringImpl(inputPath.c_str()));
		writer.Add(COBIA::CapeStringImpl(L"inputText"), COBIA::CapeStringImpl(widen(inputText).c_str()));
		std::wstring keys;
		for (auto &k : dbKeys) keys += (keys.empty() ? L"" : L";") + k;
		writer.Add(COBIA::CapeStringImpl(L"source"), COBIA::CapeStringImpl(fromDatabase ? L"database" : L"file"));
		writer.Add(COBIA::CapeStringImpl(L"dbPath"), COBIA::CapeStringImpl(dbPath.c_str()));
		writer.Add(COBIA::CapeStringImpl(L"dbKeys"), COBIA::CapeStringImpl(keys.c_str()));
		writer.Add(COBIA::CapeStringImpl(L"dbText"), COBIA::CapeStringImpl(widen(dbText).c_str()));
		// values of the user: one line per compound, key, Tc, dc, Tsat, Psat separated by tabs
		std::wstring user;
		for (auto &u : dbUser)
			user += u.first + L"\t" + u.second.Tc + L"\t" + u.second.dc + L"\t" + u.second.Tsat + L"\t" + u.second.Psat + L"\n";
		writer.Add(COBIA::CapeStringImpl(L"dbUser"), COBIA::CapeStringImpl(user.c_str()));
		if (clearDirty) dirty = false;
	}

	void Load(/*in*/ CAPEOPEN_1_2::CapePersistReader reader) {
		COBIA::CapeStringImpl s;
		reader.GetString(COBIA::CapeStringImpl(L"name"), s); name = s.c_str();
		reader.GetString(COBIA::CapeStringImpl(L"description"), s); description = s.c_str();
		reader.GetString(COBIA::CapeStringImpl(L"inputPath"), s); inputPath = s.c_str();
		reader.GetString(COBIA::CapeStringImpl(L"inputText"), s); inputText = narrow(s.c_str());
		// (simulations saved before the compound database have no "source")
		fromDatabase = false;
		try {
			reader.GetString(COBIA::CapeStringImpl(L"source"), s);
			fromDatabase = std::wstring(s.c_str()) == L"database";
			reader.GetString(COBIA::CapeStringImpl(L"dbPath"), s); dbPath = s.c_str();
			reader.GetString(COBIA::CapeStringImpl(L"dbKeys"), s);
			dbKeys.clear();
			std::wstring k = s.c_str();
			for (size_t a = 0; a <= k.size();) {
				size_t b = k.find(L';', a);
				if (b == std::wstring::npos) b = k.size();
				if (b > a) dbKeys.push_back(k.substr(a, b - a));
				a = b + 1;
			}
			reader.GetString(COBIA::CapeStringImpl(L"dbText"), s); dbText = narrow(s.c_str());
		} catch (...) {
			fromDatabase = false;
		}
		dbUser.clear();
		try {                                     // (simulations saved before the values of the user have no "dbUser")
			reader.GetString(COBIA::CapeStringImpl(L"dbUser"), s);
			std::wstring all = s.c_str();
			for (size_t a = 0; a < all.size();) {
				size_t b = all.find(L'\n', a);
				if (b == std::wstring::npos) b = all.size();
				std::vector<std::wstring> f;
				std::wstring line = all.substr(a, b - a);
				for (size_t c = 0;;) {
					size_t d = line.find(L'\t', c);
					f.push_back(line.substr(c, d == std::wstring::npos ? std::wstring::npos : d - c));
					if (d == std::wstring::npos) break;
					c = d + 1;
				}
				if (f.size() == 5 && !f[0].empty()) dbUser[f[0]] = {f[1], f[2], f[3], f[4]};
				a = b + 1;
			}
		} catch (...) {
			dbUser.clear();
		}
		if (fromDatabase ? !dbText.empty() : (!inputPath.empty() || !inputText.empty())) loadModel();
		dirty = false;
	}

	COBIA::CapeBoolean getIsDirty() { return dirty; }

};
