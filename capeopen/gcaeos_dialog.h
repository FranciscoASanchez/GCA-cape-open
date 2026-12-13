// gcaeos_dialog.h: dialog to choose the compounds of the GCA-EoS property package from the compound
// database (one line per compound, format in src/gca_database.f90; listed by gcaeos_db_list).
//
// Plain Win32: a modal dialog whose template (frame, title and font only) is built in memory, so the
// module needs no resource file; the controls are created in WM_INITDIALOG with positions in dialog
// units (MapDialogRect turns them into pixels for the font of the dialog).
//   - left: the compounds of the database (CAS, name, formula, status), filtered by the search box
//     (any part of the CAS, name or formula); double click or "Add" adds them;
//   - right: the compounds of the model, in their order (double click or "Remove" removes, "Up" and
//     "Down" reorder);
//   - "Database..." chooses another database file; "Input file..." closes the dialog to choose an
//     input file of the GC3/TPF format instead (the previous way of configuring the package);
//   - "Export..." writes the chosen compounds as such an input file (gcaeos_export_db), to edit d_c, its
//     saturation point or the parameters of the system and load it with "Input file...".
// Compounds with invalid data cannot be added; those without ideal-gas Cp can, with a warning.
#pragma once
#include <windows.h>
#include <commdlg.h>
#include <string>
#include <cstring>
#include <vector>
#include <algorithm>
#include "gcaeos_dll.h"

class CompoundDialog {
public:
	struct Entry { std::wstring cas, name, formula, status; };
	enum Result { CANCEL = 0, OK = 1, INPUT_FILE = 2 };
	static const int MAX_COMPOUNDS = 30;      // NCM of the GCA-EoS library

	std::wstring dbPath;                      // in: database to list; out: the one chosen
	std::vector<std::wstring> keys;           // in: compounds of the model (CAS or name); out: the chosen ones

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

private:
	enum { IDC_DBPATH = 1001, IDC_DBBROWSE, IDC_SEARCH, IDC_AVAIL, IDC_ADD, IDC_REMOVE, IDC_UP, IDC_DOWN, IDC_SELECTED,
	       IDC_STATUS, IDC_FILE, IDC_EXPORT };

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
			std::wstring s = e.name + (e.cas.empty() ? L"" : L"  (" + e.cas + L")") + (e.status == L"no Cp" ? L"  [no Cp]" : L"");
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
		for (int i : sel) k += narrow(keyOf(all[i])) + ";";
		std::wstring folder = dbPath.substr(0, dbPath.find_last_of(L"\\/") + 1);
		if (GetFileAttributesW((folder + L"FOR010.DAT").c_str()) == INVALID_FILE_ATTRIBUTES)
			folder = GCAEoSLib::get().folder + L"data\\";
		int bad = 0;
		int r = GCAEoSLib::get().export_db(narrow(dbPath).c_str(), narrow(folder).c_str(), k.c_str(), narrow(file).c_str(), &bad);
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
			case IDC_SELECTED: if (HIWORD(wp) == LBN_DBLCLK) d->removeOrMove(0); return TRUE;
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
