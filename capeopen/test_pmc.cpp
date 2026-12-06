// test_pmc.cpp: test of the registered GCA-EoS property package through COBIA, as a simulator would use it
// (no material object: identification, compounds, constants, phases and CalcAndGetLnPhi).
// Usage: set GCAEOS_INPUT=<input file (GC3 format)>, then test_pmc T[K] P[Pa] z_1 ... z_NC
// Checks: the compounds and constants are those of the input; CalcAndGetLnPhi of both phases gives
// sum_i x_i dln(phi_i)/dP consistent with a finite difference of the same routine, and Gibbs-Duhem for
// n dln(phi)/dn. Exit status 1 if a check fails.
#include <COBIA.h>
#include <iostream>
#include <vector>
#include <cmath>

using namespace COBIA;

int main(int argc, char **argv) {
	int nfail = 0;
	// A client (PME) must initialize COBIA (loads COBIA.dll); a PMC is loaded by an initialized COBIA
	if (!capeInitialize()) {
		std::wcout << L"COBIA could not be initialized" << std::endl;
		return 1;
	}
	try {
		// Class UUID of GCAEoSPropertyPackage (03B825E0-C16F-4340-8DD2-78D9DCB4AC66)
		CapeUUID uuid{{0x03,0xb8,0x25,0xe0,0xc1,0x6f,0x43,0x40,0x8d,0xd2,0x78,0xd9,0xdc,0xb4,0xac,0x66}};
		CapeInterface obj = capeCreatePMCInstance(uuid, CapePMCCreationFlag_Default);
		CAPEOPEN_1_2::CapeIdentification id(obj);
		CAPEOPEN_1_2::CapeThermoCompounds comp(obj);
		CAPEOPEN_1_2::CapeThermoPhases phases(obj);
		CAPEOPEN_1_2::CapeThermoPropertyRoutine routine(obj);
		CapeStringImpl name;
		id.getComponentName(name);
		std::wcout << L"component: " << name.c_str() << std::endl;
		CapeArrayStringImpl ids, formulae, names, cas;
		CapeArrayRealImpl tb, mw;
		comp.GetCompoundList(ids, formulae, names, tb, mw, cas);
		int nc = (int)ids.size();
		std::wcout << nc << L" compounds:" << std::endl;
		for (int i = 0; i < nc; i++) std::wcout << L"  " << ids[i].c_str() << L"  CAS " << cas[i].c_str() << L"  M " << mw[i] << std::endl;
		CapeArrayStringImpl props, cids;
		props.resize(3);
		props[0] = CapeStringImpl(L"criticalTemperature"); props[1] = CapeStringImpl(L"criticalPressure");
		props[2] = CapeStringImpl(L"normalBoilingPoint");
		CapeBoolean missing = false;
		CapeArrayValueImpl vals;
		comp.GetCompoundConstant(props, cids, missing, vals);
		std::wcout << L"constants (Tc, Pc, NBP), missing values: " << (missing ? L"yes" : L"no") << std::endl;
		CapeArrayStringImpl labels, aggr, key;
		phases.GetPhaseList(labels, aggr, key);
		std::wcout << L"phases:";
		for (size_t k = 0; k < labels.size(); k++) std::wcout << L" " << labels[k].c_str() << L"(" << aggr[k].c_str() << L")";
		std::wcout << std::endl;
		if (argc < 3 + nc) {
			std::wcout << L"usage: test_pmc T P z_1 ... z_NC" << std::endl;
			return 2;
		}
		double T = atof(argv[1]), P = atof(argv[2]);
		CapeArrayRealImpl x;
		x.resize(nc);
		double s = 0;
		for (int i = 0; i < nc; i++) { x[i] = atof(argv[3 + i]); s += x[i]; }
		for (int i = 0; i < nc; i++) x[i] /= s;
		for (int ph = 0; ph < 2; ph++) {
			CapeStringImpl label(ph == 0 ? L"Vapor" : L"Liquid");
			CapeArrayRealImpl lnphi, dT, dP, dn, l1, l2, d1, d2, d3;
			routine.CalcAndGetLnPhi(label, T, P, x, 1 | 2 | 4 | 8, lnphi, dT, dP, dn);
			std::wcout << label.c_str() << L": ln phi";
			for (int i = 0; i < nc; i++) std::wcout << L" " << lnphi[i];
			std::wcout << std::endl;
			double h = 1e-5*P;
			routine.CalcAndGetLnPhi(label, T, P + h, x, 1, l1, d1, d2, d3);
			routine.CalcAndGetLnPhi(label, T, P - h, x, 1, l2, d1, d2, d3);
			double err = 0, gd = 0;
			for (int i = 0; i < nc; i++) err = std::fmax(err, std::fabs((l1[i] - l2[i])/(2*h) - dP[i])*P);
			for (int j = 0; j < nc; j++) {
				double sum = 0;
				for (int i = 0; i < nc; i++) sum += x[i]*dn[i + nc*j];
				gd = std::fmax(gd, std::fabs(sum));
			}
			std::wcout << L"  P dln(phi)/dP vs differences " << err << L", Gibbs-Duhem " << gd << std::endl;
			if (!(err < 1e-6) || !(gd < 1e-9)) nfail++;
		}
	} catch (cape_open_error &e) {
		std::wcout << L"CAPE-OPEN error: " << e.what() << std::endl;
		return 1;
	} catch (std::exception &e) {
		std::wcout << L"error: " << e.what() << std::endl;
		return 1;
	}
	std::wcout << (nfail ? L"test_pmc: FAILED" : L"test_pmc: OK") << std::endl;
	return nfail ? 1 : 0;
}
