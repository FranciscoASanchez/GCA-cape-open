# GCA-cape-open

Copyright (c) 2026 Francisco A. Sánchez and contributors.

The source code of this project is subject to the terms of the Mozilla Public License, v. 2.0 (file
`LICENSE`). If a copy of the MPL was not distributed with this project, you can obtain one at
https://mozilla.org/MPL/2.0/.

## Data from third parties

The compound database (`pure-properties/compounds.csv`) and the files it is built from contain data of
published sources, cited value by value in their source columns. Some of them have terms of their own:

- **Burcat database** (`pure-properties/ideal_gas_burcat.csv` and the ideal-gas heat capacities of
  `compounds.csv` whose `Cp_source` cites it): coefficients fitted to the NASA polynomials of A. Burcat,
  B. Ruscic et al., *Extended Third Millennium Ideal Gas Thermochemical Database*
  (burcat.technion.ac.il). Free to use with citation; **the database may not be sold**.
- Group parameters and pure-compound pairs (T_c, d_c) of the GCA-EoS: from the publications cited in
  the files.
- No data of the DIPPR 801 database is distributed.

The runtime and the headers of COBIA (CAPE-OPEN Laboratories Network) are not part of this project; they
are used under their own license.
