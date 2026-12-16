Generator of `docs/solver_volumen/` (document on `src/volume_solver.f90`), run with LibreOffice's Python
(UNO). The ODT and the ODG are meant to be edited by hand afterwards: regenerating them overwrites those edits.

    "P:/Program Files/LibreOffice/program/python.exe" build_diagrams.py <profile_dir> <out_dir>
    "P:/Program Files/LibreOffice/program/python.exe" build_odt.py <profile_dir> <out_dir> \
        "J:/Users/Francisco/Dropbox/LibreOffice/user/template/Scientific manuscript v-0.0.1.ott" <out_dir>/solver_volumen.odt

- `content.py`: text, equations (StarMath), tables and figure captions.
- `diagrams.py`: flowcharts and the figure of the isotherm types (Draw shapes and connectors).
- `<profile_dir>`: a scratch LibreOffice profile (any empty folder).
