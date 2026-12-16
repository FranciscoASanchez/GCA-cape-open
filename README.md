# GCA-cape-open

*CAPE-OPEN Thermo 1.1 property package of the GCA-EoS (group contribution equation of state with
association), with its phase-equilibrium algorithms in Fortran.*

Paquete de propiedades **CAPE-OPEN Thermo 1.1** de la **GCA-EoS** (ecuación de estado a contribución grupal
con asociación; Gros, Bottini y Brignole, 1996), para usar en simuladores de procesos como COCO (y ChemSep
dentro de COCO). Incluye:

- el modelo y los algoritmos de equilibrio de fases: flash multifásico TP, PH y PS (con sólidos puros),
  flash L-V con fracción de vapor, puntos de burbuja y rocío;
- una **base de compuestos** (`pure-properties/compounds.csv`) con la configuración grupal, el par
  (T_c, d_c) y el C_p de gas ideal de cada compuesto, con la fuente de cada dato;
- la posibilidad de cargar los compuestos desde un archivo de entrada con el formato de GC3/TPF.

## Instalación (Windows, 64 bits)

1. **Requisitos**:
   - un simulador CAPE-OPEN de 64 bits, por ejemplo [COCO](https://www.cocosimulator.org/);
   - el **runtime de COBIA** de CO-LaN (gratuito). Si está instalado, existe
     `C:\Program Files\Common Files\CAPE-OPEN Laboratories Network\COBIA\cobiaRegister.exe`. Si no, se
     descarga de la página de CO-LaN (<https://colan.repositoryhosting.com/trac/colan_cobia/downloads>).
2. Bajar `GCA-EoS-setup.exe` de la última versión, en
   [Releases](https://github.com/FranciscoASanchez/GCA-cape-open/releases), y ejecutarlo. No hace falta ser
   administrador: el paquete se copia en `%LOCALAPPDATA%\GCA-EoS` y se registra para el usuario.
3. Reiniciar el simulador. En COCO, el paquete aparece como **GCA-EoS** entre los paquetes de propiedades.

Para desinstalarlo: "Aplicaciones" de Windows (*GCA-EoS CAPE-OPEN property package*), o
`%LOCALAPPDATA%\GCA-EoS\uninstall.cmd`.

## Uso

En el simulador, **Edit** sobre el paquete abre el diálogo de configuración:

- **Compuestos**: se buscan en la base (por CAS, nombre o fórmula) y se agregan con *Add*. El orden de la
  lista de la derecha es el del modelo.
- **d_c / Psat...** (o doble clic sobre un compuesto del modelo): da a ese compuesto un punto de saturación
  propio (T_sat, P_sat), al que se reajusta d_c, o un d_c propio. Se guarda con la simulación; la base no
  se modifica.
- **Export...**: escribe los compuestos elegidos como archivo de entrada de GC3/TPF, para editar los
  parámetros del sistema; **Input file...** carga un archivo de ese formato.

Los compuestos y los valores elegidos se guardan con la simulación.

## Compilación

Requisitos: Intel Fortran (`ifx`, oneAPI), Visual Studio (C++), el SDK de COBIA de CO-LaN (los
encabezados se toman de su instalación, variable `COBIA_INCLUDE`) y GNU make, con el `sh` de Git. Desde una
consola de oneAPI:

- `make -C capeopen`: biblioteca de cálculo (`capi/gcaeos.dll`) y paquete CAPE-OPEN (`capeopen/bin/`);
- `make -C capeopen register`: lo registra para el usuario actual;
- `make -C capeopen installer`: arma `capeopen/bin/GCA-EoS-setup.exe`;
- `make pruebas`: pruebas de regresión.

Las opciones de compilación de cada plataforma están en `config.mk`.

## Licencia

[Mozilla Public License 2.0](LICENSE). Los datos de terceros incluidos (por ejemplo, los C_p de gas ideal
de la base de Burcat) tienen sus propios términos: ver [NOTICE.md](NOTICE.md).

## Referencias

- Gros, H. P., Bottini, S. B., Brignole, E. A. (1996). A group contribution equation of state for
  associating mixtures. *Fluid Phase Equilib.* 116, 537–544.
- Skjold-Jørgensen, S. (1984). Gas solubility calculations. II. Application of a new group-contribution
  equation of state. *Fluid Phase Equilib.* 16, 317–351.
- Las fuentes de los parámetros de grupo y de cada compuesto están citadas en los archivos de datos.
