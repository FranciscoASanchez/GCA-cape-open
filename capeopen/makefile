# capeopen: CAPE-OPEN Thermo 1.1 property package of the GCA-EoS (COBIA, C++), Windows only for now.
#   make            builds bin/GCAEoS_CAPEOPEN.dll and copies next to it gcaeos.dll (capi) and the group
#                   databases (bin/data/FOR010.DAT ... FOR015.DAT, from data/) and the compound database
#                   (bin/data/compounds.csv, from pure-properties/: the default database of the dialog)
#   make register   registers the package for the current user (COBIA, and COM through COMBIA)
#   make unregister
#   make installer  bin/GCA-EoS-setup.exe: self-extracting installer for other computers (IExpress, part of
#                   Windows): copies the package to %LOCALAPPDATA%\GCA-EoS and registers it (installer/)
# The C++ runtime is linked statically (-MT): the package needs no Visual C++ Redistributable.
# Needs the COBIA SDK (environment variable COBIA_INCLUDE, set by its installer) and Visual Studio (cl).
TOP = ..
include $(TOP)/config.mk

# COBIA headers through INCLUDE (their path has spaces and parentheses: on the command line make would
# run cl through Git's sh, whose "link" hides the linker of Visual Studio)
COBIA_INCLUDE ?= C:\Program Files (x86)\Common Files\CAPE-OPEN Laboratories Network\Include
export INCLUDE := $(INCLUDE);$(COBIA_INCLUDE)
# the 64-bit one: make may be a 32-bit process, for which ProgramFiles is "Program Files (x86)" (where the
# 32-bit COBIA runtime is, which cannot load the 64-bit package)
COBIA_REGISTER = $(subst \,/,$(or $(CommonProgramW6432),$(CommonProgramFiles)))/CAPE-OPEN Laboratories Network/COBIA/cobiaRegister.exe

all: bin/GCAEoS_CAPEOPEN.dll bin/gcaeos.dll bin/data/FOR010.DAT bin/data/compounds.csv

bin/GCAEoS_CAPEOPEN.dll: PMCEntryPoints.cpp GCAEoSPropertyPackage.h gcaeos_dll.h gcaeos_dialog.h
	mkdir -p bin/obj
	cl -nologo -EHsc -std:c++17 -O2 -MT -LD -W3 PMCEntryPoints.cpp -Fobin/obj/ -Fe:bin/GCAEoS_CAPEOPEN.dll user32.lib comdlg32.lib advapi32.lib

bin/gcaeos.dll: ../capi/gcaeos.dll
	mkdir -p bin
	cp ../capi/gcaeos.dll bin/

../capi/gcaeos.dll:
	$(MAKE) -C ../capi

bin/data/FOR010.DAT: ../data/FOR010.DAT
	mkdir -p bin/data
	cp ../data/FOR01?.DAT bin/data/

bin/data/compounds.csv: ../pure-properties/compounds.csv
	mkdir -p bin/data
	cp ../pure-properties/compounds.csv bin/data/

bin/test_pmc.exe: test_pmc.cpp
	mkdir -p bin/obj
	cl -nologo -EHsc -std:c++17 -O2 -MD -W3 test_pmc.cpp -Fobin/obj/ -Fe:bin/test_pmc.exe advapi32.lib

bin/test_user.exe: test_user.cpp gcaeos_dialog.h gcaeos_dll.h
	mkdir -p bin/obj
	cl -nologo -EHsc -std:c++17 -O2 -MT -W3 test_user.cpp -Fobin/obj/ -Fe:bin/test_user.exe user32.lib comdlg32.lib

# Values of the user for a compound of the database (toluene, saturation point near its NBP); test through
# COBIA (the package must be registered): CO2 + EtOH + H2O at 313 K and 20 bar, from the input file and from
# a compound database with the same data
test: all bin/test_pmc.exe bin/test_user.exe
	bin/test_user.exe bin/data/compounds.csv 108-88-3 383.75 101.325
	GCAEOS_INPUT=../capi/CO2_EtOH_H2O_cas.txt bin/test_pmc.exe 313.15 2e6 0.4 0.05 0.55
	$(PYTHON) ../tools/legacy_to_db.py ../capi/CO2_EtOH_H2O_cas.txt > bin/compounds_test.csv
	GCAEOS_DB=bin/compounds_test.csv GCAEOS_COMPOUNDS="124-38-9;ethanol;H2O" bin/test_pmc.exe 313.15 2e6 0.4 0.05 0.55

installer: all
	$(PYTHON) installer/make_installer.py bin bin

register: all
	"$(COBIA_REGISTER)" bin/GCAEoS_CAPEOPEN.dll

unregister:
	"$(COBIA_REGISTER)" -u bin/GCAEoS_CAPEOPEN.dll

clean:
	rm -rf bin

.PHONY: all test installer register unregister clean
