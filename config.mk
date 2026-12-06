# Compiler and platform settings shared by all makefiles (Linux and Windows).
# Each makefile sets TOP (relative path to the repository root) and includes this file.
#
# Windows: run make from a oneAPI command prompt (setvars.bat). GNU make uses Git's sh for
# the recipes, so the shell commands (./prog, grep, for loops) are the same as on Linux.
# ifx options are written as -option instead of /option: Git's sh would take an argument
# starting with "/" for a path and rewrite it (ifx accepts both prefixes on Windows).
# Compile-and-link lines must not contain shell metacharacters (; | > && ...): make then runs
# them through Git's sh, which puts /usr/bin first in PATH, and its "link" (coreutils)
# hides the linker of Visual Studio.
#
# Usage in recipes:
#   $(FC) $(OPT0) $(CHECK) $(FPE0) $(DIAG) $(call modules,dir) $(call exe,prog.$(X)) sources
#   $(FC) $(OPT2) $(DIAG) $(call obj,file.$(O)) source.f90
#   $(PYTHON) script.py

FC = ifx

ifeq ($(OS),Windows_NT)
  X        = exe
  O        = obj
  OPT0     = -nologo -Od -Zi -traceback
  OPT2     = -nologo -O2
  CHECK    = -check:bounds,pointers,stack,shape
  CHECKB   = -check:bounds
  FPE0     = -fpe:0
  DIAG     = -Qdiag-disable:10448,5462,6717,8291,7712
  modules  = -module:$(1)
  exe      = -exe:$(1)
  obj      = -c -object:$(1)
  # directory for the object files of a compile-and-link command (ifx leaves them in the
  # current directory on Windows)
  objdir   = -object:$(1)/
  PYTHON   = python
  # Bit-for-bit references of ref/gca_nueva generated on this platform (the Intel math
  # library differs from Linux in the last bit of a few values, also in the original code)
  REFSUF   = _win
  # HOME is not defined outside Git Bash
  LEGACY  ?= $(subst \,/,$(USERPROFILE))/Dropbox/Fortran
  # Shared library (capi): DLL with the Intel runtime linked statically (no dependency on the
  # Intel DLLs in the machine of the simulator); C compiler of Visual Studio.
  # -recursive: every local variable on the stack. Without it ifx kept some locals in static
  # memory (e.g. the pointer to the new instance in gcaeos_create), shared by all threads: COCO
  # creates and uses packages from several threads, and it crashed (2026-12-06).
  SHARED   = -dll -libs:static -threads -recursive
  shlib    = -exe:$(1).dll
  CC       = cl
  CFLAGS   = -nologo -O2
  cexe     = -Fe:$(1)
  # link a C program with the library: its import library
  clib     = $(1).lib
else
  X        = x
  O        = o
  OPT0     = -O0 -g -traceback
  OPT2     = -O2
  CHECK    = -check bounds,pointers,stack,shape
  CHECKB   = -check bounds
  FPE0     = -fpe0
  DIAG     = -diag-disable=10448,5462,6717,8291,7712
  modules  = -module $(1)
  exe      = -o $(1)
  obj      = -c -o $(1)
  objdir   =
  PYTHON   = python3
  REFSUF   =
  LEGACY  ?= $(HOME)/Dropbox/Fortran
  SHARED   = -shared -fPIC -recursive
  shlib    = -o lib$(1).so
  CC       = icx
  CFLAGS   = -O2
  cexe     = -o $(1)
  clib     = -L. -l$(1) -Wl,-rpath,.
endif

# Build products to remove in "make clean" (Windows also leaves .obj and .pdb files)
CLEANFILES = *.x *.exe *.o *.obj *.mod *.pdb *.ilk *genmod*
