// PMCEntryPoints.cpp: entry points of the CAPE-OPEN module (generated with COBIA_CodeGen /e):
// capeCreateObject, capeRegisterObjects, capeUnregisterObjects and DllMain, defined by COBIA_PMC.h
// for the classes listed with COBIA_PMC_REGISTER.
#include <COBIA.h>
//this definition prior to COBIA_PMC.h ensures the entry points are created. Do this only in one compilation unit
#define COBIA_PMC_ENTRY_POINTS
//this definition prior to COBIA_PMC.h ensures the a default DllMain entry point is created (if COBIA_PMC_ENTRY_POINTS and _WIN32 are defined)
#define COBIA_PMC_DEFAULT_DLLMAIN
//PMC entry points are defined here:
#include <COBIA_PMC.h>
#include <algorithm>
#include "GCAEoSPropertyPackage.h"

//! Registration scope: the current user (no administrator rights needed)
bool isPMCRegistrationForAllUsers() {
	return false;
}

COBIA_PMC_REGISTER(GCAEoSPropertyPackage)
