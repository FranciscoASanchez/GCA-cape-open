// gcaeos_dialog.h: dialog to choose the compounds of the GCA-EoS property package from the compound
// database (one line per compound, format in src/gca_database.f90; listed by gcaeos_db_list).
//
// Plain Win32: a modal dialog whose template (frame, title and font only) is built in memory, so the
// module needs no resource file; the controls are created in WM_INITDIALOG with positions in dialog
// units (MapDialogRect turns them into pixels for the font of the dialog).
//   - left: the compounds of the database (CAS, name, formula, status), filtered by the search box
//     (any part of the CAS, name or formula); double click or "Add" adds them;
//   - right: the compounds of the model, in their order ("Remove" removes, "Up" and "Down" reorder);
//   - "Database..." chooses another database file; "Input file..." closes the dialog to choose an
//     input file of the GC3/TPF format instead (the previous way of configuring the package);
//   - "Export..." writes the chosen compounds as such an input file (gcaeos_export_db), to edit d_c, its
//     saturation point or the parameters of the system and load it with "Input file...";
//   - "d_c / Psat..." (or double click on a compound of the model) gives a compound of the model its own
//     saturation point, to which d_c is fitted, or its own d_c (and Tc of d(T)): values of the user, kept
//     with the simulation and applied to the lines of the database when the model is built (the database
//     file is not changed).
// Compounds with invalid data cannot be added; those without ideal-gas Cp can, with a warning.
#pragma once
#include <windows.h>
#include <commdlg.h>
#include <string>
#include <cstring>
#include <cwchar>
#include <fstream>
#include <map>
#include <vector>
#include <algorithm>
#include "gcaeos_dll.h"

class CompoundDialog {
public:
	struct Entry { std::wstring cas, name, formula, status; };
	// Values of the user for a compound (text as typed; empty: that of the database). Tsat and Psat: d_c
	// is fitted to that saturation point (from the d_c of the database); otherwise dc, if given, is used
	// as it is. Tc: temperature of d(T), the pair of d_c.
	struct UserValues {
		std::wstring Tc, dc, Tsat, Psat;      // [K], [cm/mol^(1/3)], [K], [kPa]
		bool empty() const { return Tc.empty() && dc.empty() && Tsat.empty() && Psat.empty(); }
	};
	// kPa in the atm of the model (and of the database): 1 atm = 0.08314472*1000/82.05 bar = 101.3342 kPa (the
	// convention of GC3, thermo_models::atm2bar), so that the point is reproduced exactly in SI
	static constexpr double KPA_PER_ATM = 0.08314472 * 1000 / 82.05 * 100;
	static std::string kPaToAtm(const std::wstring &kPa) {
		char b[32];
		snprintf(b, sizeof b, "%.15g", wcstod(kPa.c_str(), nullptr) / KPA_PER_ATM);
		return b;
	}
	enum Result { CANCEL = 0, OK = 1, INPUT_FILE = 2 };
	static const int MAX_COMPOUNDS = 30;      // NCM of the GCA-EoS library

	std::wstring dbPath;                      // in: database to list; out: the one chosen
	std::vector<std::wstring> keys;           // in: compounds of the model (CAS or name); out: the chosen ones
	std::map<std::wstring, UserValues> user;  // in/out: values of the user, by key (only compounds of the model)

	int run(HWND parent) {
		std::vector<WORD> t = dialogTemplate(L"GCA-EoS: compounds", 520, 262);
		return (int)DialogBoxIndirectParamW(module(), (LPCDLGTEMPLATEW)t.data(), parent, proc, (LPARAM)this);
	}

	// Compounds of a database (empty and error text if it cannot be read)
	static std::vector<Entry> list(const std::wstring &path, std::wstring &error) {
		std::vector<Entry> v;
		error.clear();
		GCAEoSLib &lib = GCAEoSLib::get();
		std::string p = narrow(path);
		int n = lib.db_list(p.c_str(), nullptr, 0);
		if (n <= 0) {
			error = L"the database could not be read (missing, or without the columns name, MW, Tc_K, Pc_atm, groups): " + path;
			return v;
		}
		std::string buf(n, '\0');
		lib.db_list(p.c_str(), &buf[0], n);
		size_t a = 0;
		while (a < buf.size() && buf[a]) {
			size_t b = buf.find('\n', a);
			if (b == std::string::npos) b = strlen(buf.c_str());
			std::string line = buf.substr(a, b - a);
			a = b + 1;
			std::vector<std::wstring> f;
			size_t c = 0;
			for (;;) {
				size_t d = line.find('\t', c);
				f.push_back(widen(line.substr(c, d == std::string::npos ? std::string::npos : d - c)));
				if (d == std::string::npos) break;
				c = d + 1;
			}
			f.resize(4);
			v.push_back({f[0], f[1], f[2], f[3]});
		}
		return v;
	}

	static std::string narrow(const std::wstring &w) {
		int n = WideCharToMultiByte(CP_ACP, 0, w.c_str(), -1, nullptr, 0, nullptr, nullptr);
		std::string s(n > 0 ? n - 1 : 0, '\0');
		if (n > 1) WideCharToMultiByte(CP_ACP, 0, w.c_str(), -1, &s[0], n, nullptr, nullptr);
		return s;
	}
	static std::wstring widen(const std::string &s) {
		int n = MultiByteToWideChar(CP_ACP, 0, s.c_str(), -1, nullptr, 0);
		std::wstring w(n > 0 ? n - 1 : 0, L'\0');
		if (n > 1) MultiByteToWideChar(CP_ACP, 0, s.c_str(), -1, &w[0], n);
		return w;
	}
	static std::wstring upper(std::wstring s) {
		CharUpperBuffW(&s[0], (DWORD)s.size());
		return s;
	}
	// Key of an entry (its CAS, or its name if it has none) and match of a key (as gca_load_db)
	static std::wstring keyOf(const Entry &e) { return e.cas.empty() ? e.name : e.cas; }
	static bool matches(const std::wstring &key, const Entry &e) {
		return (!e.cas.empty() && key == e.cas) || upper(key) == upper(e.name);
	}

	// ---- lines of the compound database (comma-separated values; see src/gca_database.f90) ----
	static std::string trim8(const std::string &s) {
		size_t a = s.find_first_not_of(" \t"), b = s.find_last_not_of(" \t");
		return a == std::string::npos ? std::string() : s.substr(a, b - a + 1);
	}
	static std::string up8(std::string s) { for (auto &c : s) if (c >= 'a' && c <= 'z') c = (char)(c - 32); return s; }

	// Fields of a line (double quotes around fields with commas, "" for a quote inside them), trimmed
	static std::vector<std::string> csvSplit(const std::string &s) {
		std::vector<std::string> f(1);
		bool q = false;
		for (size_t i = 0; i < s.size(); i++) {
			char c = s[i];
			if (q) {
				if (c == '"') { if (i + 1 < s.size() && s[i + 1] == '"') { f.back() += '"'; i++; } else q = false; }
				else f.back() += c;
			} else if (c == '"') q = true;
			else if (c == ',') f.emplace_back();
			else f.back() += c;
		}
		for (auto &x : f) x = trim8(x);
		return f;
	}
	static std::string csvJoin(const std::vector<std::string> &f) {
		std::string s;
		for (size_t i = 0; i < f.size(); i++) {
			if (i) s += ',';
			if (f[i].find_first_of(",\"") == std::string::npos) { s += f[i]; continue; }
			s += '"';
			for (char c : f[i]) { if (c == '"') s += '"'; s += c; }
			s += '"';
		}
		return s;
	}

	// Header and lines of the compounds keys of a database file (the first line of each, as gca_load_db),
	// to save with the simulation. Names compared without case (ASCII), as gca_load_db.
	static std::string selectedLines(const std::wstring &file, const std::vector<std::wstring> &keys) {
		std::ifstream f(file, std::ios::binary);
		std::string line, header, out;
		int iCas = -1, iName = -1;
		std::vector<std::string> k8;
		for (auto &k : keys) k8.push_back(narrow(k));
		std::vector<bool> done(keys.size(), false);
		while (std::getline(f, line)) {
			if (!line.empty() && line.back() == '\r') line.pop_back();
			if (header.empty() && line.size() >= 3 && line.compare(0, 3, "\xEF\xBB\xBF") == 0) line = line.substr(3);
			std::string t = trim8(line);
			if (t.empty() || t[0] == '#') continue;
			std::vector<std::string> fl = csvSplit(t);
			if (header.empty()) {
				header = t;
				for (int i = 0; i < (int)fl.size(); i++) {
					if (up8(fl[i]) == "CAS") iCas = i;
					if (up8(fl[i]) == "NAME") iName = i;
				}
				continue;
			}
			std::string cas = (iCas >= 0 && iCas < (int)fl.size()) ? fl[iCas] : "";
			std::string nm = (iName >= 0 && iName < (int)fl.size()) ? up8(fl[iName]) : "";
			bool keep = false;
			for (size_t j = 0; j < k8.size(); j++)
				if (!done[j] && ((!cas.empty() && k8[j] == cas) || up8(k8[j]) == nm)) { done[j] = true; keep = true; }
			if (keep) out += t + "\n";
		}
		return "# Compounds of " + narrow(file) + " saved with the simulation\n" + header + "\n" + out;
	}

	// The lines of selectedLines with the values of the user: Tc_K; Tsat_K and Psat_atm (d_c fitted to them);
	// or dc (and no saturation point). Columns that the header lacks are added.
	static std::string applyUser(const std::string &text, const std::map<std::wstring, UserValues> &user) {
		if (user.empty()) return text;
		std::vector<std::string> lines;
		size_t a = 0;
		while (a < text.size()) {
			size_t b = text.find('\n', a);
			if (b == std::string::npos) b = text.size();
			lines.push_back(text.substr(a, b - a));
			a = b + 1;
		}
		std::string out;
		std::vector<std::string> hdr;
		int iCas = -1, iName = -1, iTc = -1, iDc = -1, iTs = -1, iPs = -1;
		for (auto &l : lines) {
			std::string t = trim8(l);
			if (t.empty() || t[0] == '#') { out += l + "\n"; continue; }
			std::vector<std::string> f = csvSplit(t);
			if (hdr.empty()) {
				hdr = f;
				auto col = [&](const char *name) {        // column of that name, added if missing
					for (int i = 0; i < (int)hdr.size(); i++) if (up8(hdr[i]) == up8(name)) return i;
					hdr.push_back(name);
					return (int)hdr.size() - 1;
				};
				iCas = col("CAS"); iName = col("name");
				iTc = col("Tc_K"); iDc = col("dc"); iTs = col("Tsat_K"); iPs = col("Psat_atm");
				out += csvJoin(hdr) + "\n";
				continue;
			}
			f.resize(hdr.size());
			for (auto &u : user) {
				std::string k = narrow(u.first);
				if (!((!f[iCas].empty() && k == f[iCas]) || up8(k) == up8(f[iName]))) continue;
				const UserValues &v = u.second;
				if (!v.Tc.empty()) f[iTc] = narrow(v.Tc);
				if (!v.Tsat.empty() && !v.Psat.empty()) {
					f[iTs] = narrow(v.Tsat);
					f[iPs] = kPaToAtm(v.Psat);
					if (!v.dc.empty()) f[iDc] = narrow(v.dc);          // starting value of the fit
				} else if (!v.dc.empty()) {
					f[iDc] = narrow(v.dc);
					f[iTs].clear();
					f[iPs].clear();
				}
				break;
			}
			out += csvJoin(f) + "\n";
		}
		return out;
	}

	// Field of a column (name without case) in the line of a compound (selectedLines of one key); "" if absent
	static std::wstring fieldOf(const std::string &text, const char *column) {
		std::vector<std::string> hdr;
		size_t a = 0;
		while (a < text.size()) {
			size_t b = text.find('\n', a);
			if (b == std::string::npos) b = text.size();
			std::string t = trim8(text.substr(a, b - a));
			a = b + 1;
			if (t.empty() || t[0] == '#') continue;
			std::vector<std::string> f = csvSplit(t);
			if (hdr.empty()) { hdr = f; continue; }
			for (size_t i = 0; i < hdr.size() && i < f.size(); i++) if (up8(hdr[i]) == column) return widen(f[i]);
			return L"";
		}
		return L"";
	}

private:
	enum { IDC_DBPATH = 1001, IDC_DBBROWSE, IDC_SEARCH, IDC_AVAIL, IDC_ADD, IDC_REMOVE, IDC_UP, IDC_DOWN, IDC_SELECTED,
	       IDC_STATUS, IDC_FILE, IDC_EXPORT, IDC_VALUES,
	       IDV_INFO = 1101, IDV_TC, IDV_DC, IDV_TSAT, IDV_PSAT, IDV_RESET };

	// ---- dialog of the values of the user for one compound ----
	struct ValuesDialog {
		std::wstring title, info;             // in: compound and values of the database
		UserValues v;                         // in/out
		HWND hwnd = nullptr;

		int run(HWND parent) {
			std::vector<WORD> t = dialogTemplate(title.c_str(), 300, 196);
			return (int)DialogBoxIndirectParamW(module(), (LPCDLGTEMPLATEW)t.data(), parent, proc, (LPARAM)this);
		}
		HWND control(const wchar_t *cls, const wchar_t *text, DWORD style, int id, int x, int y, int w, int h) {
			RECT r = {x, y, x + w, y + h};
			MapDialogRect(hwnd, &r);
			HWND c = CreateWindowExW(0, cls, text, WS_CHILD | WS_VISIBLE | style, r.left, r.top, r.right - r.left,
			                         r.bottom - r.top, hwnd, (HMENU)(INT_PTR)id, module(), nullptr);
			SendMessageW(c, WM_SETFONT, SendMessageW(hwnd, WM_GETFONT, 0, 0), TRUE);
			return c;
		}
		void init() {
			control(L"STATIC", info.c_str(), SS_LEFT, IDV_INFO, 7, 7, 286, 42);
			control(L"STATIC", L"Values of this simulation (empty: those of the database):", SS_LEFT, -1, 7, 54, 286, 10);
			struct { const wchar_t *label; int id; const std::wstring *val; } f[] = {
				{L"Tc of d(T) [K]:", IDV_TC, &v.Tc}, {L"d_c [cm/mol^(1/3)]:", IDV_DC, &v.dc},
				{L"Tsat [K]:", IDV_TSAT, &v.Tsat}, {L"Psat [kPa]:", IDV_PSAT, &v.Psat}};
			for (int k = 0; k < 4; k++) {
				control(L"STATIC", f[k].label, SS_LEFT, -1, 17, 70 + 16 * k, 80, 10);
				control(L"EDIT", f[k].val->c_str(), ES_AUTOHSCROLL | WS_BORDER | WS_TABSTOP, f[k].id, 100, 68 + 16 * k, 70, 12);
			}
			control(L"STATIC", L"With Tsat and Psat, d_c is fitted to that saturation point (from the d_c above, or that "
			        L"of the database). Otherwise, the d_c given is used as it is. Tc is the temperature of d(T): it "
			        L"goes with d_c.", SS_LEFT, -1, 7, 136, 286, 30);
			control(L"BUTTON", L"Database values", BS_PUSHBUTTON | WS_TABSTOP, IDV_RESET, 7, 175, 70, 14);
			control(L"BUTTON", L"OK", BS_DEFPUSHBUTTON | WS_TABSTOP, IDOK, 183, 175, 52, 14);
			control(L"BUTTON", L"Cancel", BS_PUSHBUTTON | WS_TABSTOP, IDCANCEL, 241, 175, 52, 14);
		}
		std::wstring text(int id) {
			wchar_t buf[64];
			GetDlgItemTextW(hwnd, id, buf, 64);
			std::wstring s = buf;
			size_t a = s.find_first_not_of(L" \t"), b = s.find_last_not_of(L" \t");
			return a == std::wstring::npos ? std::wstring() : s.substr(a, b - a + 1);
		}
		// Positive number (or empty); the decimal separator may be a point or a comma
		static bool number(std::wstring &s) {
			if (s.empty()) return true;
			std::replace(s.begin(), s.end(), L',', L'.');
			wchar_t *end = nullptr;
			double x = wcstod(s.c_str(), &end);
			return end && *end == 0 && x > 0;
		}
		bool accept() {
			UserValues u = {text(IDV_TC), text(IDV_DC), text(IDV_TSAT), text(IDV_PSAT)};
			const wchar_t *bad = !number(u.Tc) ? L"Tc" : !number(u.dc) ? L"d_c" : !number(u.Tsat) ? L"Tsat" :
			                     !number(u.Psat) ? L"Psat" : nullptr;
			if (bad) {
				MessageBoxW(hwnd, (std::wstring(bad) + L": a positive number, or empty").c_str(), L"GCA-EoS", MB_OK | MB_ICONWARNING);
				return false;
			}
			if (u.Tsat.empty() != u.Psat.empty()) {
				MessageBoxW(hwnd, L"Give both Tsat and Psat (or neither)", L"GCA-EoS", MB_OK | MB_ICONWARNING);
				return false;
			}
			v = u;
			return true;
		}
		static INT_PTR CALLBACK proc(HWND h, UINT msg, WPARAM wp, LPARAM lp) {
			ValuesDialog *d = (ValuesDialog *)GetWindowLongPtrW(h, GWLP_USERDATA);
			switch (msg) {
			case WM_INITDIALOG:
				SetWindowLongPtrW(h, GWLP_USERDATA, lp);
				d = (ValuesDialog *)lp;
				d->hwnd = h;
				d->init();
				return TRUE;
			case WM_COMMAND:
				if (!d) break;
				switch (LOWORD(wp)) {
				case IDV_RESET:
					for (int id : {IDV_TC, IDV_DC, IDV_TSAT, IDV_PSAT}) SetDlgItemTextW(h, id, L"");
					return TRUE;
				case IDOK: if (d->accept()) EndDialog(h, OK); return TRUE;
				case IDCANCEL: EndDialog(h, CANCEL); return TRUE;
				}
				break;
			}
			return FALSE;
		}
	};

	HWND hwnd = nullptr;
	std::vector<Entry> all;                   // entries of the database
	std::vector<int> sel;                     // compounds of the model (indices of all)

	static HINSTANCE module() {
		HMODULE self = nullptr;
		GetModuleHandleExW(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS | GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
		                   (LPCWSTR)&CompoundDialog::module, &self);
		return self;
	}

	// DLGTEMPLATE without controls: style, extended style, number of controls, position and size (dialog
	// units), menu, class, title and font (DS_SETFONT), all as 16-bit words
	static std::vector<WORD> dialogTemplate(const wchar_t *title, short cx, short cy) {
		std::vector<WORD> t;
		auto put32 = [&](DWORD v) { t.push_back(LOWORD(v)); t.push_back(HIWORD(v)); };
		auto putstr = [&](const wchar_t *s) { do t.push_back(*s); while (*s++); };
		put32(DS_MODALFRAME | DS_SETFONT | DS_CENTER | WS_POPUP | WS_CAPTION | WS_SYSMENU);
		put32(0);
		t.push_back(0);
		t.push_back(0); t.push_back(0); t.push_back((WORD)cx); t.push_back((WORD)cy);
		t.push_back(0); t.push_back(0);
		putstr(title);
		t.push_back(9);
		putstr(L"Segoe UI");
		return t;
	}

	HWND control(const wchar_t *cls, const wchar_t *text, DWORD style, int id, int x, int y, int w, int h, DWORD ex = 0) {
		RECT r = {x, y, x + w, y + h};
		MapDialogRect(hwnd, &r);
		HWND c = CreateWindowExW(ex, cls, text, WS_CHILD | WS_VISIBLE | style, r.left, r.top, r.right - r.left, r.bottom - r.top,
		                         hwnd, (HMENU)(INT_PTR)id, module(), nullptr);
		SendMessageW(c, WM_SETFONT, SendMessageW(hwnd, WM_GETFONT, 0, 0), TRUE);
		return c;
	}

	void status(const std::wstring &s) { SetDlgItemTextW(hwnd, IDC_STATUS, s.c_str()); }

	void init() {
		control(L"STATIC", L"Database:", SS_LEFT, -1, 7, 8, 40, 10);
		control(L"STATIC", L"", SS_LEFT | SS_PATHELLIPSIS, IDC_DBPATH, 48, 8, 400, 10);
		control(L"BUTTON", L"Database...", BS_PUSHBUTTON | WS_TABSTOP, IDC_DBBROWSE, 456, 5, 57, 14);
		control(L"STATIC", L"Search (CAS, name or formula):", SS_LEFT, -1, 7, 26, 110, 10);
		control(L"EDIT", L"", ES_AUTOHSCROLL | WS_BORDER | WS_TABSTOP, IDC_SEARCH, 118, 24, 182, 12);
		control(L"LISTBOX", nullptr, LBS_NOTIFY | LBS_EXTENDEDSEL | LBS_USETABSTOPS | LBS_NOINTEGRALHEIGHT | WS_VSCROLL | WS_BORDER |
		        WS_TABSTOP, IDC_AVAIL, 7, 40, 293, 180);
		control(L"BUTTON", L"Add >", BS_PUSHBUTTON | WS_TABSTOP, IDC_ADD, 306, 80, 50, 14);
		control(L"BUTTON", L"< Remove", BS_PUSHBUTTON | WS_TABSTOP, IDC_REMOVE, 306, 98, 50, 14);
		control(L"BUTTON", L"Up", BS_PUSHBUTTON | WS_TABSTOP, IDC_UP, 306, 130, 50, 14);
		control(L"BUTTON", L"Down", BS_PUSHBUTTON | WS_TABSTOP, IDC_DOWN, 306, 148, 50, 14);
		control(L"BUTTON", L"d_c / Psat...", BS_PUSHBUTTON | WS_TABSTOP, IDC_VALUES, 306, 180, 50, 14);
		control(L"STATIC", L"Compounds of the model:", SS_LEFT, -1, 362, 26, 150, 10);
		control(L"LISTBOX", nullptr, LBS_NOTIFY | LBS_NOINTEGRALHEIGHT | WS_VSCROLL | WS_BORDER | WS_TABSTOP, IDC_SELECTED,
		        362, 40, 151, 180);
		control(L"STATIC", L"", SS_LEFT, IDC_STATUS, 7, 224, 506, 10);
		control(L"BUTTON", L"Input file (GC3/TPF)...", BS_PUSHBUTTON | WS_TABSTOP, IDC_FILE, 7, 241, 100, 14);
		control(L"BUTTON", L"Export...", BS_PUSHBUTTON | WS_TABSTOP, IDC_EXPORT, 113, 241, 60, 14);
		control(L"BUTTON", L"OK", BS_DEFPUSHBUTTON | WS_TABSTOP, IDOK, 403, 241, 52, 14);
		control(L"BUTTON", L"Cancel", BS_PUSHBUTTON | WS_TABSTOP, IDCANCEL, 461, 241, 52, 14);
		int tabs[3] = {52, 210, 255};
		SendDlgItemMessageW(hwnd, IDC_AVAIL, LB_SETTABSTOPS, 3, (LPARAM)tabs);
		loadDatabase();
	}

	// Lists dbPath; the compounds of the model (keys) that it has are selected
	void loadDatabase() {
		std::wstring err;
		all = list(dbPath, err);
		SetDlgItemTextW(hwnd, IDC_DBPATH, dbPath.c_str());
		sel.clear();
		std::wstring missing;
		for (auto &k : keys) {
			auto it = std::find_if(all.begin(), all.end(), [&](const Entry &e) { return matches(k, e); });
			if (it == all.end()) missing += (missing.empty() ? L"" : L", ") + k;
			else if (std::find(sel.begin(), sel.end(), (int)(it - all.begin())) == sel.end()) sel.push_back((int)(it - all.begin()));
		}
		fillAvailable();
		fillSelected();
		if (!err.empty()) status(err);
		else if (!missing.empty()) status(L"Not in this database: " + missing);
		else status(std::to_wstring(all.size()) + L" compounds in the database");
	}

	void fillAvailable() {
		wchar_t buf[256];
		GetDlgItemTextW(hwnd, IDC_SEARCH, buf, 256);
		std::wstring q = upper(buf);
		HWND lb = GetDlgItem(hwnd, IDC_AVAIL);
		SendMessageW(lb, WM_SETREDRAW, FALSE, 0);
		SendMessageW(lb, LB_RESETCONTENT, 0, 0);
		for (size_t i = 0; i < all.size(); i++) {
			const Entry &e = all[i];
			if (!q.empty() && upper(e.cas + L"\x1f" + e.name + L"\x1f" + e.formula).find(q) == std::wstring::npos) continue;
			std::wstring s = e.cas + L"\t" + e.name + L"\t" + e.formula + L"\t" + (e.status == L"ok" ? L"" : e.status);
			LRESULT k = SendMessageW(lb, LB_ADDSTRING, 0, (LPARAM)s.c_str());
			SendMessageW(lb, LB_SETITEMDATA, k, (LPARAM)i);
		}
		SendMessageW(lb, WM_SETREDRAW, TRUE, 0);
		InvalidateRect(lb, nullptr, TRUE);
	}

	void fillSelected(int focus = -1) {
		HWND lb = GetDlgItem(hwnd, IDC_SELECTED);
		SendMessageW(lb, LB_RESETCONTENT, 0, 0);
		for (int i : sel) {
			const Entry &e = all[i];
			auto u = user.find(keyOf(e));
			std::wstring s = e.name + (e.cas.empty() ? L"" : L"  (" + e.cas + L")") + (e.status == L"no Cp" ? L"  [no Cp]" : L"") +
			                 (u == user.end() ? L"" : !u->second.Tsat.empty() ? L"  [user Psat]" : L"  [user d_c]");
			SendMessageW(lb, LB_ADDSTRING, 0, (LPARAM)s.c_str());
		}
		if (focus >= 0) SendMessageW(lb, LB_SETCURSEL, focus, 0);
	}

	void add() {
		HWND lb = GetDlgItem(hwnd, IDC_AVAIL);
		int n = (int)SendMessageW(lb, LB_GETSELCOUNT, 0, 0);
		if (n <= 0) return;
		std::vector<int> items(n);
		SendMessageW(lb, LB_GETSELITEMS, n, (LPARAM)items.data());
		std::wstring msg;
		for (int k : items) {
			int i = (int)SendMessageW(lb, LB_GETITEMDATA, k, 0);
			if (all[i].status == L"invalid") { msg = all[i].name + L": invalid data in the database, not added"; continue; }
			if (std::find(sel.begin(), sel.end(), i) != sel.end()) continue;
			if ((int)sel.size() == MAX_COMPOUNDS) { msg = L"At most " + std::to_wstring(MAX_COMPOUNDS) + L" compounds"; break; }
			sel.push_back(i);
		}
		SendMessageW(lb, LB_SETSEL, FALSE, -1);
		fillSelected((int)sel.size() - 1);
		status(msg.empty() ? std::to_wstring(sel.size()) + L" compound(s) in the model" : msg);
	}

	void removeOrMove(int how) {     // 0 remove, -1 up, +1 down
		int k = (int)SendDlgItemMessageW(hwnd, IDC_SELECTED, LB_GETCURSEL, 0, 0);
		if (k < 0 || k >= (int)sel.size()) return;
		if (how == 0) {
			sel.erase(sel.begin() + k);
			fillSelected(k < (int)sel.size() ? k : (int)sel.size() - 1);
		} else {
			int j = k + how;
			if (j < 0 || j >= (int)sel.size()) return;
			std::swap(sel[k], sel[j]);
			fillSelected(j);
		}
	}

	// Values of the user (saturation point or d_c) for the compound selected in the list of the model
	void editValues() {
		int k = (int)SendDlgItemMessageW(hwnd, IDC_SELECTED, LB_GETCURSEL, 0, 0);
		if (k < 0 || k >= (int)sel.size()) {
			status(L"Select a compound of the model");
			return;
		}
		const Entry &e = all[sel[k]];
		std::wstring key = keyOf(e);
		std::string line = selectedLines(dbPath, {key});
		auto val = [&](const char *c) { std::wstring s = fieldOf(line, c); return s.empty() ? std::wstring(L"-") : s; };
		ValuesDialog d;
		d.title = L"GCA-EoS: " + e.name;
		d.info = L"Database: Tc of d(T) = " + val("TC_K") + L" K, d_c = " + val("DC") + L" cm/mol^(1/3)";
		std::wstring ts = fieldOf(line, "TSAT_K");
		if (ts.empty()) d.info += L" (as given)";
		else {
			wchar_t kPa[32];
			swprintf(kPa, 32, L"%.6g", wcstod(fieldOf(line, "PSAT_ATM").c_str(), nullptr) * KPA_PER_ATM);
			d.info += L", fitted to Psat(" + ts + L" K) = " + kPa + L" kPa";
		}
		std::wstring tcc = fieldOf(line, "TC_CRIT_K");
		if (!tcc.empty()) d.info += L"\nCritical temperature: " + tcc + L" K (Tc above is only the reference of d(T))";
		std::wstring src = fieldOf(line, "DC_SOURCE");
		if (!src.empty()) d.info += L"\nd_c: " + src;
		auto u = user.find(key);
		if (u != user.end()) d.v = u->second;
		if (d.run(hwnd) != OK) return;
		if (d.v.empty()) user.erase(key);
		else user[key] = d.v;
		fillSelected(k);
		status(d.v.empty() ? e.name + L": values of the database" : e.name + L": values of this simulation (applied with OK)");
	}

	void browse() {
		wchar_t file[MAX_PATH] = L"";
		wcsncpy_s(file, dbPath.c_str(), MAX_PATH - 1);
		OPENFILENAMEW ofn = {};
		ofn.lStructSize = sizeof(ofn);
		ofn.hwndOwner = hwnd;
		ofn.lpstrFilter = L"GCA-EoS compound database (*.csv)\0*.csv\0All files\0*.*\0";
		ofn.lpstrFile = file;
		ofn.nMaxFile = MAX_PATH;
		ofn.lpstrTitle = L"GCA-EoS: compound database";
		ofn.Flags = OFN_FILEMUSTEXIST | OFN_PATHMUSTEXIST;
		if (!GetOpenFileNameW(&ofn)) return;
		// the compounds chosen so far are kept if the new database has them
		keys.clear();
		for (int i : sel) keys.push_back(keyOf(all[i]));
		dbPath = file;
		loadDatabase();
	}

	// The chosen compounds as an input file of GC3/TPF (group databases: those next to the compound
	// database, else data\ next to this module, as the package)
	void exportFile() {
		if (sel.empty()) {
			status(L"Choose the compounds to export");
			return;
		}
		wchar_t file[MAX_PATH] = L"GCA-EoS system.txt";
		OPENFILENAMEW ofn = {};
		ofn.lStructSize = sizeof(ofn);
		ofn.hwndOwner = hwnd;
		ofn.lpstrFilter = L"Input file of GC3/TPF (*.txt; *.dat)\0*.txt;*.dat\0All files\0*.*\0";
		ofn.lpstrFile = file;
		ofn.nMaxFile = MAX_PATH;
		ofn.lpstrTitle = L"GCA-EoS: export the compounds as an input file";
		ofn.lpstrDefExt = L"txt";
		ofn.Flags = OFN_OVERWRITEPROMPT | OFN_PATHMUSTEXIST;
		if (!GetSaveFileNameW(&ofn)) return;
		std::string k;
		std::vector<std::wstring> kw;
		for (int i : sel) { k += narrow(keyOf(all[i])) + ";"; kw.push_back(keyOf(all[i])); }
		std::wstring folder = dbPath.substr(0, dbPath.find_last_of(L"\\/") + 1);
		if (GetFileAttributesW((folder + L"FOR010.DAT").c_str()) == INVALID_FILE_ATTRIBUTES)
			folder = GCAEoSLib::get().folder + L"data\\";
		// with the values of the user: their lines in a scratch database
		std::wstring src = dbPath, temp;
		if (!user.empty()) {
			wchar_t dir[MAX_PATH], tmp[MAX_PATH];
			GetTempPathW(MAX_PATH, dir);
			GetTempFileNameW(dir, L"gca", 0, tmp);
			temp = src = tmp;
			std::ofstream(temp, std::ios::binary) << applyUser(selectedLines(dbPath, kw), user);
		}
		int bad = 0;
		int r = GCAEoSLib::get().export_db(narrow(src).c_str(), narrow(folder).c_str(), k.c_str(), narrow(file).c_str(), &bad);
		if (!temp.empty()) DeleteFileW(temp.c_str());
		if (r == 0) {
			status(std::wstring(L"Written: ") + file);
			MessageBoxW(hwnd, (std::wstring(L"Written:\n") + file + L"\n\nEach compound has as saturation point its own, or (0.7 Tc, "
			            L"Psat of the model): d_c is fitted to it when the file is read. Edit it (or d_c, with Tsat = 0 and "
			            L"omega = 0), the parameters of the system, etc., and load the file with \"Input file...\".").c_str(),
			            L"GCA-EoS", MB_OK | MB_ICONINFORMATION);
		} else {
			std::wstring who = (bad > 0 && bad <= (int)sel.size()) ? L" (" + all[sel[bad - 1]].name + L")" : L"";
			status(L"The file could not be written (code " + std::to_wstring(r) + L")" + who);
		}
	}

	bool accept() {
		if (sel.empty()) {
			status(L"Choose at least one compound");
			return false;
		}
		keys.clear();
		std::wstring noCp;
		for (int i : sel) {
			keys.push_back(keyOf(all[i]));
			if (all[i].status == L"no Cp") noCp += L"\n  " + all[i].name;
		}
		for (auto u = user.begin(); u != user.end();)            // only the compounds of the model keep their values
			u = (std::find(keys.begin(), keys.end(), u->first) == keys.end()) ? user.erase(u) : std::next(u);
		if (!noCp.empty() &&
		    MessageBoxW(hwnd, (L"Without ideal-gas Cp coefficients (their enthalpy and entropy lack the ideal-gas part; energy "
		                       L"balances will be wrong):" + noCp + L"\n\nUse them anyway?").c_str(),
		                L"GCA-EoS", MB_YESNO | MB_ICONWARNING) != IDYES)
			return false;
		return true;
	}

	static INT_PTR CALLBACK proc(HWND h, UINT msg, WPARAM wp, LPARAM lp) {
		CompoundDialog *d = (CompoundDialog *)GetWindowLongPtrW(h, GWLP_USERDATA);
		switch (msg) {
		case WM_INITDIALOG:
			SetWindowLongPtrW(h, GWLP_USERDATA, lp);
			d = (CompoundDialog *)lp;
			d->hwnd = h;
			d->init();
			return TRUE;
		case WM_COMMAND:
			if (!d) break;
			switch (LOWORD(wp)) {
			case IDC_SEARCH: if (HIWORD(wp) == EN_CHANGE) d->fillAvailable(); return TRUE;
			case IDC_AVAIL: if (HIWORD(wp) == LBN_DBLCLK) d->add(); return TRUE;
			case IDC_SELECTED: if (HIWORD(wp) == LBN_DBLCLK) d->editValues(); return TRUE;
			case IDC_VALUES: d->editValues(); return TRUE;
			case IDC_ADD: d->add(); return TRUE;
			case IDC_REMOVE: d->removeOrMove(0); return TRUE;
			case IDC_UP: d->removeOrMove(-1); return TRUE;
			case IDC_DOWN: d->removeOrMove(1); return TRUE;
			case IDC_DBBROWSE: d->browse(); return TRUE;
			case IDC_FILE: EndDialog(h, INPUT_FILE); return TRUE;
			case IDC_EXPORT: d->exportFile(); return TRUE;
			case IDOK: if (d->accept()) EndDialog(h, OK); return TRUE;
			case IDCANCEL: EndDialog(h, CANCEL); return TRUE;
			}
			break;
		}
		return FALSE;
	}
};
