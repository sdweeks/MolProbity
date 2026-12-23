"""
Writes both the bond/angle/chirality table and the outlier kinemage from
mmtbx.mp_geo, while interpreting the model and its restraints only once.

mp_geo can only produce one kind of output per run, and nearly all of its time
goes into building the restraints. This gives the same output as:

  mmtbx.mp_geo pdb=PDB out_file=TABLE cdl=CDL outliers_only=False bonds_and_angles=True
  mmtbx.mp_geo pdb=PDB out_file=KIN   cdl=CDL outliers_only=True  kinemage=True

usage: python mp_geo_with_kin.py PDB TABLE KIN CDL
  CDL is True or False. KIN is appended to, as mp_geo does.
"""
from __future__ import absolute_import, division, print_function
import copy
import sys
from mmtbx.validation.molprobity import mp_geo

class run_once(object):
  """Calls a function the first time, and repeats that answer afterwards"""
  def __init__(self, function):
    self.function = function
    self.called = False

  def __call__(self, *args, **kwds):
    if not self.called:
      self.result = self.function(*args, **kwds)
      self.called = True
    return self.result

class shared_model(object):
  """A processed model whose restraints are built only once"""
  def __init__(self, processed_pdb_file):
    self._processed = processed_pdb_file
    self.geometry_restraints_manager = run_once(
      processed_pdb_file.geometry_restraints_manager)
    self.xray_structure = run_once(processed_pdb_file.xray_structure)

  def __getattr__(self, name):
    return getattr(self._processed, name)

def only_outliers(combined):
  """The subset of results that mp_geo gets with outliers_only=True"""
  combined = copy.copy(combined)
  for geo_type in ("bonds", "angles", "chiralities"):
    validation = copy.copy(getattr(combined, geo_type))
    validation.results = [r for r in validation.results if r.outlier]
    setattr(combined, geo_type, validation)
  return combined

def run(args):
  if len(args) != 4:
    sys.exit(__doc__)
  pdb_file, table_file, kin_file, cdl = args

  process = mp_geo.pdb_interpretation.process
  mp_geo.pdb_interpretation.process = run_once(
    lambda *a, **k: shared_model(process(*a, **k)))

  validate_all = run_once(mp_geo.get_bond_and_angle_outliers)
  def validate(*args, **kwds):
    # the table is made first, so what is remembered always covers everything
    outliers_only = kwds.pop("outliers_only", False)
    combined = validate_all(*args, outliers_only=False, **kwds)
    if outliers_only:
      return only_outliers(combined)
    return combined
  mp_geo.get_bond_and_angle_outliers = validate

  model_args = ["pdb=%s" % pdb_file, "cdl=%s" % cdl]
  mp_geo.run(model_args + ["out_file=%s" % table_file,
    "outliers_only=False", "bonds_and_angles=True"])
  mp_geo.run(model_args + ["out_file=%s" % kin_file,
    "outliers_only=True", "kinemage=True"])

if __name__ == "__main__":
  run(sys.argv[1:])
