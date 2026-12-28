"""The parts of utils/yaml2flint.py (docs/development/chemistry_generation.md):

  mechanism   the YAML file read by Cantera, and its reactions sorted into the rate classes of FLINT
  tables      the native input files
  routine     the Fortran source term routine
  jacobian    its analytical Jacobian
  install     the routine and its contract record in an external family

A new rate law goes into mechanism.py (its class), tables.py (its columns) and, if it does not fit the table of a
class that exists, routine.py, jacobian.py, FLINT_Lib_Chemistry_falloff and FLINT_Load_Chemistry.
"""
