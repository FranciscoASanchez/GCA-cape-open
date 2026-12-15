GCA-EoS CAPE-OPEN property package (version @VERSION@)
=====================================================

CAPE-OPEN Thermo 1.1 property package of the GCA-EoS (group contribution equation of state with
association), built on COBIA. Windows, 64 bits.

Requirements
------------
- The COBIA runtime of CO-LaN (CAPE-OPEN Laboratories Network), free:
  C:\Program Files\Common Files\CAPE-OPEN Laboratories Network\COBIA\cobiaRegister.exe must exist.
- A 64-bit CAPE-OPEN simulator: COCO (with ChemSep inside COCO), DWSIM, ...

What the setup does
-------------------
- Copies the package to %LOCALAPPDATA%\GCA-EoS (no administrator rights needed):
    GCAEoS_CAPEOPEN.dll   the property package
    gcaeos.dll            the GCA-EoS model and the phase-equilibrium algorithms
    data\FOR010.DAT ... FOR015.DAT   group parameters
    data\compounds.csv    compound database (group configurations, Tc, d_c, ideal-gas Cp)
- Registers it for the current user with COBIA (also for COM through COMBIA).
- Adds an entry to "Apps and features" to uninstall it (or run uninstall.cmd in that folder).

Use
---
In COCO the package appears as "GCA-EoS" among the property packages. "Edit" opens the configuration
dialog: choose the compounds from the database, or load an input file in the format of GC3/TPF.
"Export..." writes the chosen compounds as such an input file (to change d_c, the saturation point
used to fit it, or the interaction parameters of the system) that "Input file..." loads back.
The chosen compounds are saved with the simulation: a new database is used by new simulations (or
after choosing the compounds again).

Updating the database: replace the files of %LOCALAPPDATA%\GCA-EoS\data (simulators closed).

Sources of the ideal-gas heat capacities in compounds.csv (column Cp_source): Passut and Danner
(1972); Burcat, Goos, Ruscic, Extended Third Millennium Ideal Gas Thermochemical Database
(burcat.technion.ac.il, used with citation as its terms ask); Constantinou and Gani (1994) group
contribution method.
