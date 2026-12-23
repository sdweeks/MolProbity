"""
Validate a model (and its X-ray data) from the command line.

  mpvalidate model.pdb [data.mtz] [restraints.cif] [options]

This is molprobity.molprobity, as installed with CCP4, Phenix or cctbx, run
faster and with output that is easier to use. Files are written to the folder
<model>_molprobity:

  <model>_molprobity_summary.txt  what to look at first: START HERE
  <model>_molprobity_coot.py      to-do list for Coot
  <model>_molprobity_probe.txt    contact dots, loaded by the Coot script
  <model>_molprobity_maps.mtz     2mFo-DFc and mFo-DFc maps (with data)
  <model>_molprobity.out          standard molprobity.molprobity report
  <model>_molprobity.log          log of the run

Options:
  nproc=N       processes to use (default: 4, or fewer if the machine has less)
  outdir=DIR    write to this folder instead
  Any molprobity.molprobity option also works, for example
  xray_data.labels=..., output.maps=False. With output.prefix=NAME, files are
  named NAME_summary.txt and so on, in the current folder.

The numbers are those of molprobity.molprobity. Time is saved by not repeating
calculations whose inputs have not changed, and by running independent ones at
the same time.
"""
from __future__ import absolute_import, division, print_function

import os
import pickle
import re
import sys
import tempfile
import time

# ---------------------------------------------------------------------------
# Running parts in the background

class Background(object):
  """
  Runs functions in forked processes. get() returns (True, result), or
  (False, None) if there is none, in which case the caller computes it itself.
  """
  def __init__(self, nproc):
    self.enabled = nproc > 1 and hasattr(os, "fork")
    self.nproc = nproc
    self.jobs = {}     # name -> child
    self.results = {}

  def start(self, tasks):
    """tasks: list of (name, function), run one after another in one process"""
    if not self.enabled: return
    handle = tempfile.TemporaryFile()
    sys.stdout.flush()
    sys.stderr.flush()
    try:
      pid = os.fork()
    except OSError:
      handle.close()
      return
    if pid == 0:
      status = 1
      try:
        done = {}
        for name, function in tasks:
          try: done[name] = function()
          except Exception: pass # computed again, and reported, by the parent
        pickle.dump(done, handle, pickle.HIGHEST_PROTOCOL)
        handle.flush()
        status = 0
      except BaseException:
        pass
      finally:
        os._exit(status)
    child = {"pid": pid, "handle": handle, "names": [t[0] for t in tasks]}
    for name in child["names"]: self.jobs[name] = child

  def get(self, name):
    child = self.jobs.get(name)
    if child is not None:
      for n in child["names"]: self.jobs.pop(n, None)
      status = os.waitpid(child["pid"], 0)[1]
      try:
        if status == 0:
          child["handle"].seek(0)
          self.results.update(pickle.load(child["handle"]))
      except Exception:
        pass
      finally:
        child["handle"].close()
    if name in self.results: return True, self.results[name]
    return False, None

  def stop(self):
    import signal
    for child in dict((c["pid"], c) for c in self.jobs.values()).values():
      try:
        os.kill(child["pid"], signal.SIGTERM)
        os.waitpid(child["pid"], 0)
      except OSError:
        pass
      child["handle"].close()
    self.jobs = {}

# ---------------------------------------------------------------------------
# Not repeating calculations

def same_data(a, b):
  """True if two flex arrays hold exactly the same values"""
  if a is None or b is None: return a is b
  if a is b: return True
  return a.size() == b.size() and (a == b).count(False) == 0

def skip_repeated_scaling():
  """
  Overall scaling repeats three calculations with unchanged input:
  - outliers are searched for five times in a row, twice per scaling, even
    once a search has found none;
  - scaling is done again for each possible twin law;
  - filling in missing reflections scales the data again for each map.
  """
  import mmtbx.f_model
  import mmtbx.map_tools
  manager = mmtbx.f_model.manager
  original_remove = manager.remove_outliers
  original_scale = manager.update_all_scales
  original_missing = mmtbx.map_tools.model_missing_reflections.get_missing

  # The latest state in which a search found nothing, and the latest scaling.
  # Kept here, not in the f_model object, which checks its own attributes.
  clean = {}
  scaled = {"last": None}

  def remove_outliers(self, log=None, use_model=True):
    if log is not None:
      return original_remove(self, log=log, use_model=use_model)
    # what the search depends on
    state = [self.f_obs().data(), self.r_free_flags().data()]
    if use_model: state.append(self.f_model().data())
    known = clean.get(use_model)
    if known is not None and len(known) == len(state) and \
       all(same_data(a, b) for a, b in zip(known, state)):
      return None
    n_before = state[0].size()
    result = original_remove(self, log=log, use_model=use_model)
    if self.f_obs().data().size() == n_before:
      clean[use_model] = [a.deep_copy() for a in state]
    return result

  filling = {"active": False, "scales": []}

  def update_all_scales(self, *args, **kwds):
    log = kwds.get("log")
    options = dict((k, v) for k, v in kwds.items() if k not in ("log", "params"))
    if args or kwds.get("apply_back_trace") or kwds.get("optimize_mask") or \
       getattr(self, "twin_law", None) is not None:
      return original_scale(self, *args, **kwds)
    if filling["active"]:
      # only the returned scales are used
      state = [self.f_obs().data(), self.r_free_flags().data(),
        self.f_calc().data()] + [f.data() for f in self.f_masks()]
      for known_options, known, scales in filling["scales"]:
        if known_options == options and len(known) == len(state) and \
           all(same_data(a, b) for a, b in zip(known, state)):
          return scales
      state = [a.deep_copy() for a in state]
      scales = original_scale(self, **kwds)
      filling["scales"].append((options, state, scales))
      return scales
    # Scales are reset first, so scaling again gives the same result if the
    # last time started from the data that it ended with.
    previous = scaled["last"]
    if previous is not None and not (previous["fmodel"] is self and
       previous["options"] == options and
       previous["xray_structure"] is self.xray_structure and
       same_data(previous["f_model"], self.f_model().data())):
      previous = None
    if kwds.get("apply_scale_k1_to_f_obs", True):
      self.apply_scale_k1_to_f_obs()
    before = self.f_obs().data().deep_copy()
    if previous is not None and same_data(previous["f_obs"], before):
      if log is not None:
        print("scaling not repeated: nothing has changed", file=log)
      return previous["result"]
    result = original_scale(self, **kwds)
    scaled["last"] = None
    if same_data(before, self.f_obs().data()):
      scaled["last"] = dict(fmodel=self, options=options, f_obs=before,
        xray_structure=self.xray_structure, result=result,
        f_model=self.f_model().data().deep_copy())
    return result

  def get_missing(self, *args, **kwds):
    filling["active"] = True
    try: return original_missing(self, *args, **kwds)
    finally: filling["active"] = False

  manager.remove_outliers = remove_outliers
  manager.update_all_scales = update_all_scales
  mmtbx.map_tools.model_missing_reflections.get_missing = get_missing

# ---------------------------------------------------------------------------
# Running independent calculations at the same time

STATISTICS = [["clash"], ["rama_z_score", "ramachandran", "rotamer"],
              ["cablam", "c_beta", "omega"]]

def run_in_background(background, progress):
  import mmtbx.maps.utils
  import mmtbx.model
  import mmtbx.model.statistics
  import mmtbx.utils
  import mmtbx.validation.molprobity as molprobity_module
  manager = mmtbx.model.manager
  statistics = mmtbx.model.statistics.geometry
  original_process = manager.process
  original_statistics = manager.geometry_statistics
  original_maps = mmtbx.maps.utils.get_maps_from_fmodel
  original_init = molprobity_module.molprobity.__init__
  options = dict(use_hydrogens=False, condensed_probe=False, fast_clash=False)
  state = {"model": None, "started": False, "table": None, "maps": None}

  def table_of(model):
    return model.get_xray_structure().scattering_type_registry().last_table()

  def start_statistics(model):
    if state["started"] or not background.enabled: return
    state["started"] = True
    state["model"], state["table"] = model, table_of(model)
    model.get_hierarchy().atoms().reset_i_seq()
    n_groups = max(1, min(len(STATISTICS), background.nproc - 1))
    groups = [STATISTICS[i::n_groups] for i in range(n_groups)]
    for group in groups:
      # shared by the tasks of one process
      holder = {}
      def compute(name, holder=holder):
        if "s" not in holder:
          holder["s"] = original_statistics(model, **options)
        return getattr(holder["s"], name)()
      background.start([(name, lambda name=name, c=compute: c(name))
        for names in group for name in names if hasattr(statistics, name)])

  def process(self, *args, **kwds):
    result = original_process(self, *args, **kwds)
    if not state["started"]: state["model"] = self
    return result

  def with_statistics(original):
    # structure factors come after the model is ready: start its validation
    def wrapper(*args, **kwds):
      if state["model"] is not None and not state["started"] and \
         state["model"].get_restraints_manager() is not None:
        start_statistics(state["model"])
      return original(*args, **kwds)
    return wrapper

  def geometry_statistics(self, *args, **kwds):
    result = original_statistics(self, *args, **kwds)
    if self is state["model"] and state["started"] and not args and \
       kwds == options and table_of(self) == state["table"]:
      result._mpv_background = True
    return result

  def precomputed(name, original):
    def wrapper(self, *args, **kwds):
      if getattr(self, "_mpv_background", False) and not args and not kwds:
        found, result = background.get(name)
        if found: return result
      return original(self, *args, **kwds)
    return wrapper

  def init(self, *args, **kwds):
    progress("Checking geometry, contacts and fit to density")
    model, fmodel = kwds.get("model"), kwds.get("fmodel")
    params = kwds.get("map_params")
    if model is state["model"] and kwds.get("keep_hydrogens") is False:
      start_statistics(model)
    if fmodel is not None and params is not None and params.output.maps is True:
      map_options = dict(
        fill_missing_f_obs=params.output.map_options.fill_missing_f_obs,
        exclude_free_r_reflections=
          params.output.map_options.exclude_free_r_reflections)
      state["maps"] = (fmodel, map_options)
      background.start([("maps", lambda: original_maps(fmodel=fmodel,
        **map_options))])
    return original_init(self, *args, **kwds)

  def get_maps_from_fmodel(*args, **kwds):
    if state["maps"] is not None and not args:
      fmodel, map_options = state["maps"]
      if kwds.get("fmodel") is fmodel and \
         dict((k, v) for k, v in kwds.items() if k != "fmodel") == map_options:
        found, result = background.get("maps")
        if found: return result
    return original_maps(*args, **kwds)

  manager.process = process
  manager.geometry_statistics = geometry_statistics
  mmtbx.utils.fmodel_simple = with_statistics(mmtbx.utils.fmodel_simple)
  mmtbx.utils.fmodel_manager = with_statistics(mmtbx.utils.fmodel_manager)
  for name in [n for group in STATISTICS for n in group]:
    if hasattr(statistics, name):
      setattr(statistics, name, precomputed(name, getattr(statistics, name)))
  mmtbx.maps.utils.get_maps_from_fmodel = get_maps_from_fmodel
  molprobity_module.molprobity.__init__ = init

# ---------------------------------------------------------------------------
# Collecting problems by residue

RAMA, OMEGA, ROTAMER, CBETA, GEOMETRY, CLASH, DENSITY = \
  "Ramachandran", "peptide", "rotamer", "C-beta", "geometry", "clash", "density"
KINDS = [RAMA, OMEGA, ROTAMER, CBETA, GEOMETRY, CLASH, DENSITY]

class Residue(object):
  def __init__(self, key, xyz):
    self.key = key           # chain, residue number, name
    self.xyz = xyz
    self.problems = []       # kind, severity, text

  def label(self):
    return "%s %s %s" % self.key

  def kinds(self):
    return [k for k in KINDS if any(p[0] == k for p in self.problems)]

  def severity(self):
    worst = {}
    for kind, severity, text in self.problems:
      worst[kind] = max(worst.get(kind, 0), severity)
    return (len(worst), sum(worst.values()))

def text_or_blank(value):
  return (value or "").strip()

def residue_key(result):
  return (text_or_blank(result.chain_id),
          text_or_blank(result.resseq) + text_or_blank(result.icode),
          text_or_blank(result.resname))

def sort_key(key):
  number = re.match(r"-?\d+", key[1])
  return (key[0], int(number.group()) if number else 0, key[1])

def point(xyz):
  return tuple(round(float(x), 3) for x in xyz)

def outliers(validation):
  if validation is None: return []
  return [r for r in validation.results if r.is_outlier()]

def conformer(result):
  alt = text_or_blank(getattr(result, "altloc", ""))
  return " (conformer %s)" % alt if alt else ""

def more(n):
  return "" if n < 2 else " (+%d more)" % (n - 1)

class Problems(object):
  """
  Everything that validation flagged, by residue.
  """
  def __init__(self, validation):
    self.validation = v = validation
    self.residues = {}
    self.centers = {}
    self.order = []       # chains in file order
    self.chain_size = {}  # polymer residues, without water
    self.n_waters = 0
    for chain in v.pdb_hierarchy.models()[0].chains():
      name = chain.id.strip()
      if name not in self.order: self.order.append(name)
      for group in chain.residue_groups():
        resname = group.atom_groups()[0].resname.strip()
        for atom_group in group.atom_groups():
          key = (name, (group.resseq + group.icode).strip(),
                 atom_group.resname.strip())
          if key in self.centers: continue
          atoms = atom_group.atoms()
          center = [a.xyz for a in atoms if a.name.strip() == "CA"]
          self.centers[key] = point(center[0] if center
            else atoms.extract_xyz().mean())
        if resname in ("HOH", "DOD", "WAT"): self.n_waters += 1
        else: self.chain_size[name] = self.chain_size.get(name, 0) + 1
    self.cis_prolines = []
    self.clashes, self.n_clashes, self.geometry = [], 0, []
    self._backbone_and_sidechains(v)
    self._geometry(v)
    self._clashes(v)
    self._density(v)

  def add(self, result, kind, severity, text, xyz=None):
    key = residue_key(result)
    if key not in self.residues:
      self.residues[key] = Residue(key,
        self.centers.get(key) or point(xyz or result.xyz))
    self.residues[key].problems.append((kind, severity, text))

  def _backbone_and_sidechains(self, v):
    for r in outliers(v.ramalyze):
      self.add(r, RAMA, 2, "Ramachandran outlier phi %.0f, psi %.0f%s" % (
        r.phi, r.psi, conformer(r)))
    for r in outliers(v.omegalyze):
      proline = text_or_blank(r.resname) == "PRO"
      if r.omega_type == 1 and proline:
        self.cis_prolines.append(r) # common and usually right
      else:
        self.add(r, OMEGA, 2, "%s peptide before this residue, omega %.0f%s" % (
          "cis" if r.omega_type == 1 else "twisted", r.omega, conformer(r)))
    for r in outliers(v.rotalyze):
      self.add(r, ROTAMER, 1, "rotamer outlier, score %.2f%%%s" % (
        r.score, conformer(r)))
    for r in outliers(v.cbetadev):
      self.add(r, CBETA, r.deviation / 0.25, "C-beta deviation %.2f A%s" % (
        r.deviation, conformer(r)))

  def _geometry(self, v):
    if v.restraints is None: return
    for name, label, unit in [("bonds", "bond", " A"), ("angles", "angle", ""),
        ("dihedrals", "dihedral", ""), ("chiralities", "chirality", ""),
        ("planarities", "plane", "")]:
      for r in outliers(getattr(v.restraints, name, None)):
        atoms = r.atoms_info
        # an angle belongs to the residue of its middle atom
        home = atoms[0] if name in ("bonds", "chiralities", "planarities") \
          else atoms[len(atoms) // 2]
        names = [text_or_blank(a.name) for a in atoms]
        sigmas = float(r.score or 0)
        if name == "planarities":
          sigmas = sigmas ** 0.5 if sigmas > 0 else 0 # score is a residual
          text = "group %s not planar, up to %.2f A off" % (
            "/".join(names[:4]) + ("/..." if len(names) > 4 else ""),
            r.delta_max)
        else:
          if name == "dihedrals" and names == ["CA", "C", "N", "CA"]:
            label_ = "peptide omega"
          else:
            label_ = "%s %s" % (label, "-".join(names))
          digits = 3 if name == "bonds" else 2 if name == "chiralities" else 1
          text = "%s %.*f%s, ideal %.*f (%.1f sigma)" % (label_, digits,
            r.model, unit, digits, r.target, sigmas)
        text += conformer(home)
        self.add(home, GEOMETRY, sigmas / 4., text, xyz=r.xyz)
        self.geometry.append((sigmas, residue_key(home), text, point(r.xyz)))
    self.geometry.sort(key=lambda g: -g[0])

  def _clashes(self, v):
    # One entry per pair of residues, for the worst contact between them: a
    # hydrogen and the atom that carries it are often both reported.
    # list of [worst clash, number of contacts]
    pairs = {}
    for r in sorted(outliers(v.clashes), key=lambda r: r.overlap):
      self.n_clashes += 1
      pair = tuple(sorted(residue_key(a) for a in r.atoms_info[:2]))
      if pair in pairs: pairs[pair][1] += 1
      else:
        pairs[pair] = [r, 1]
        self.clashes.append(pairs[pair])
    for r, n in self.clashes:
      a, b = r.atoms_info[:2]
      for this, other in ((a, b), (b, a)):
        same = residue_key(this) == residue_key(other)
        if same and this is b: continue
        self.add(this, CLASH, abs(r.overlap) / 0.4,
          "clash %.2f A: %s with %s%s%s" % (abs(r.overlap),
            text_or_blank(this.name),
            "its own " if same else "%s %s %s " % residue_key(other),
            text_or_blank(other.name), more(n)), xyz=r.xyz)

  def _density(self, v):
    self.poor_density = []
    if v.real_space is None: return
    for r in list(v.real_space.protein) + list(v.real_space.other):
      if not r.is_outlier(): continue
      self.poor_density.append(r)
      self.add(r, DENSITY, 1 + (0.8 - r.score) / 0.4,
        "poor density fit, CC %.2f, B %.0f" % (r.score, r.b_iso))

  def worst(self):
    return sorted(self.residues.values(), key=lambda r:
      (tuple(-x for x in r.severity()), sort_key(r.key)))

  def in_order(self):
    return sorted(self.residues.values(), key=lambda r:
      (self.order.index(r.key[0]) if r.key[0] in self.order else 0,)
      + sort_key(r.key))

  def waters(self):
    w = self.validation.waters
    return [] if w is None else [r for r in w.results if r.is_outlier()]

  def flips(self):
    return outliers(self.validation.nqh_flips)

# ---------------------------------------------------------------------------
# Summary file

WIDTH = 78

def heading(text):
  return ["", "", text, "-" * len(text)]

def wrapped(items, indent="  ", separator=", "):
  import textwrap
  return textwrap.wrap(separator.join(items), WIDTH, initial_indent=indent,
    subsequent_indent=indent, break_long_words=False, break_on_hyphens=False)

def rating(value, good, fair, low_is_good=True):
  if value is None: return ""
  if not low_is_good: value, good, fair = -value, -good, -fair
  return "good" if value <= good else "fair" if value <= fair else "POOR"

def scores(v):
  """name, value, goal, rating. Goals are those of the MolProbity web site."""
  msr = v.model_statistics_geometry_result
  d_min = v.d_min()
  rows = []
  def add(name, value, form, goal="", grade=""):
    if value is not None: rows.append((name, form % value, goal, grade))
  score = v.molprobity_score()
  if d_min and score is not None:
    add("MolProbity score", score, "%.2f", "< resolution (%.2f)" % d_min,
      rating(score, d_min, d_min + 0.5))
  else:
    add("MolProbity score", score, "%.2f", "low")
  add("Clashscore", v.clashscore(), "%.2f", "low")
  if v.ramalyze is not None and v.ramalyze.n_total:
    add("Ramachandran favored", v.rama_favored(), "%.2f %%", "> 98 %",
      rating(v.rama_favored(), 98, 95, low_is_good=False))
    add("Ramachandran outliers", v.rama_outliers(), "%.2f %%", "< 0.05 %",
      rating(v.rama_outliers(), 0.05, 0.5))
    whole = getattr(getattr(msr, "rama_z", None), "whole", None)
    z = getattr(whole, "value", None)
    if z is not None:
      add("Ramachandran Z-score", z, "%.2f", "-2 to 2", rating(abs(z), 2, 3))
  if v.rotalyze is not None and v.rotalyze.n_total:
    add("Rotamer outliers", v.rota_outliers(), "%.2f %%", "< 0.3 %",
      rating(v.rota_outliers(), 0.3, 1.5))
    add("C-beta deviations > 0.25 A", v.cbeta_outliers(), "%d", "0",
      rating(msr.c_beta.outliers, 0, 5))
  add("Bond lengths, rmsd", v.rms_bonds(), "%.3f A")
  add("Bond angles, rmsd", v.rms_angles(), "%.2f deg")
  return rows

def stretches(results):
  """Groups consecutive residues: list of lists"""
  groups = []
  for r in results:
    key = residue_key(r)
    if groups:
      last = residue_key(groups[-1][-1])
      if last[0] == key[0] and 0 <= sort_key(key)[1] - sort_key(last)[1] <= 1:
        groups[-1].append(r)
        continue
    groups.append([r])
  return groups

def repeated(problems):
  """The same problem at the same residue in three or more chains"""
  found = {}
  for r in problems.residues.values():
    for kind in r.kinds():
      if kind in (DENSITY, CLASH): continue
      found.setdefault((r.key[1], r.key[2]), {}).setdefault(kind, []).append(
        r.key[0])
  lines = []
  for (number, name), kinds in sorted(found.items(),
      key=lambda item: sort_key(("",) + item[0])):
    parts = ["%s (%s)" % (kind, " ".join(sorted(kinds[kind])))
      for kind in KINDS if len(kinds.get(kind, ())) >= 3]
    if parts: lines.append("  %-4s %-4s %s" % (name, number, ", ".join(parts)))
  return lines

def residue_lines(residue, number=None, most=100):
  """most: how many lines to give to one kind of problem"""
  lead = "%3d. " % number if number else "  "
  indent = " " * len(lead)
  lines = []
  texts = []
  for kind in KINDS:
    of_kind = [p[2] for p in residue.problems if p[0] == kind]
    texts += of_kind[:most]
    if len(of_kind) > most:
      texts.append("and %d more %s outliers" % (len(of_kind) - most, kind)
        if kind != CLASH else "and clashes with %d more residue%s" % (
        len(of_kind) - most, "" if len(of_kind) == most + 1 else "s"))
  for i, text in enumerate(texts):
    lines.append("%s%-13s %s" % (lead if i == 0 else indent,
      residue.label() if i == 0 else "", text))
  return lines

def write_summary(file_name, problems, model_file, data_file, names):
  v = problems.validation
  lines = ["MolProbity summary", "==================", "",
    "Model:  %s" % model_file]
  if data_file: lines.append("Data:   %s" % data_file)
  lines.append("Date:   %s" % time.strftime("%Y-%m-%d %H:%M"))

  lines += heading("Overall quality")
  lines.append("  %-29s %10s   %s" % ("", "value", "goal"))
  for row in scores(v):
    lines.append(("  %-29s %10s   %-20s %s" % row).rstrip())
  d = v.data_stats
  if d is not None:
    lines += ["",
      "  Resolution %.2f - %.2f A, %.1f %% complete (outer shell %.1f %%)" % (
        d.d_max, d.d_min, 100 * d.completeness, 100 * d.completeness_outer),
      "  R-work %.4f, R-free %.4f, gap %.4f" % (d.r_work, d.r_free,
        d.r_free - d.r_work),
      "  Outer shell (%.2f - %.2f A): R-work %.4f, R-free %.4f" % (
        d.d_max_outer, d.d_min_outer, d.r_work_outer, d.r_free_outer)]

  lines += heading("Problems by chain")
  short = ["Rama", "peptide", "rotamer", "C-beta", "geom", "clash", "density"]
  lines.append("  chain  residues " + "".join("%8s" % s for s in short))
  chains = [c for c in problems.order if problems.chain_size.get(c)]
  for chain in chains:
    counts = [sum(1 for r in problems.residues.values() if r.key[0] == chain
      and kind in r.kinds()) for kind in KINDS]
    lines.append("  %-6s %8d " % (chain or "-", problems.chain_size[chain]) +
      "".join("%8s" % (c or ".") for c in counts))
  lines += ["", "  Numbers are residues with that problem."]

  worst = problems.worst()
  top = [r for r in worst if r.severity()[0] > 1][:20]
  top += worst[len(top):max(10, len(top))]
  if top:
    lines += heading("Look at these first")
    lines += ["  Residues with the most kinds of problem, worst first.", ""]
    for i, residue in enumerate(top):
      lines += residue_lines(residue, i + 1, most=3)

  same = repeated(problems)
  if same:
    lines += heading("Same residue flagged in several chains")
    lines += ["  Often one cause: a modified residue, a missing link or ligand,",
      "  a restraint, or something real in the structure.", ""] + same

  if problems.poor_density:
    lines += heading("Poor density (CC below 0.8)")
    for group in stretches(problems.poor_density):
      first, last = residue_key(group[0]), residue_key(group[-1])
      if first == last:
        label = "%s %s %s" % first
      else:
        label = "%s %s-%s" % (first[0], first[1], last[1])
      cc, b = [r.score for r in group], [r.b_iso for r in group]
      span = lambda values, form: form % values[0] if len(values) == 1 else \
        (form + " to " + form) % (min(values), max(values))
      lines.append("  %-13s %2d residue%s  CC %-13s B %s" % (label, len(group),
        " " if len(group) == 1 else "s", span(cc, "%.2f"), span(b, "%.0f")))

  if problems.clashes:
    lines += heading("Clashes (%d contacts, %d pairs of residues)" % (
      problems.n_clashes, len(problems.clashes)))
    lines += ["  The worst contact of each pair. The Coot script lists them all.",
      ""]
    for r, n in problems.clashes:
      a, b = r.atoms_info[:2]
      lines.append("  %5.2f A   %-13s %-5s %-13s %-5s%s" % ((abs(r.overlap),) +
        ("%s %s %s" % residue_key(a), text_or_blank(a.name)) +
        ("%s %s %s" % residue_key(b), text_or_blank(b.name), more(n))))

  flips = problems.flips()
  if flips:
    lines += heading("Side chains to flip (%d)" % len(flips))
    lines += ["  Asn, Gln or His that fits its surroundings better turned by "
      "180 degrees.", ""]
    lines += wrapped(["%s %s %s%s" % (residue_key(r) + (conformer(r),))
      for r in flips])

  waters = problems.waters()
  if waters:
    lines += heading("Waters to check (%d of %d)" % (len(waters),
      problems.n_waters))
    lines += ["  Weak density or poor fit. Lowest CC first.", ""]
    lines += wrapped(["%s %s (%.2f)" % (residue_key(r)[:2] + (r.score,))
      for r in sorted(waters, key=lambda r: r.score)])

  if problems.cis_prolines:
    lines += heading("Cis-prolines (%d)" % len(problems.cis_prolines))
    lines += ["  Usually real. Listed so that you can confirm them.", ""]
    lines += wrapped(["%s %s" % residue_key(r)[:2]
      for r in problems.cis_prolines])

  # residues that only clash are in the list of clashes
  listed = [r for r in problems.in_order() if r.kinds() != [CLASH]]
  if listed:
    lines += heading("Flagged residues in chain order (%d)" % len(listed))
    lines += ["  Without residues whose only problem is a clash.", ""]
    chain = None
    for residue in listed:
      if chain is not None and residue.key[0] != chain: lines.append("")
      chain = residue.key[0]
      lines += residue_lines(residue)

  if v.rna is not None:
    lines += heading("RNA")
    lines += ["  Sugar pucker and backbone suites are in the .out file only."]

  lines += heading("Files")
  lines += ["  %-*s  %s" % (max(len(n) for n, t in names), name, text)
    for name, text in names]
  lines += ["", "  In Coot: Calculate > Run Script..., choose the _coot.py file.",
    ""]
  with open(file_name, "w") as f:
    f.write("\n".join(lines))
  return lines

# ---------------------------------------------------------------------------
# Coot script

COOT_TAIL = '''
# Added by mpvalidate: more lists, and contact dots found next to this script
class mpvalidate_gui(coot_molprobity_todo_list_gui):
  data_keys = [ "worst", "rama", "peptide", "rota", "cbeta", "geometry",
                "probe", "density", "flips", "waters" ]
  data_titles = dict(coot_molprobity_todo_list_gui.data_titles,
    worst    = "Look at these first",
    peptide  = "Cis and twisted peptides",
    geometry = "Bond, angle and other geometry outliers",
    probe    = "Clashes",
    density  = "Residues in poor density",
    flips    = "Asn/Gln/His to flip",
    waters   = "Waters to check")
  data_names = dict(coot_molprobity_todo_list_gui.data_names,
    worst    = ["Residue", "Problems"],
    peptide  = ["Residue", "Type", "Omega"],
    geometry = ["Residue", "Problem", "Sigma"],
    density  = ["Residue", "CC", "B"],
    flips    = ["Residue"],
    waters   = ["Water", "CC", "B"])
  data_types = dict(coot_molprobity_todo_list_gui.data_types)
  if (gobject is not None):
    _text, _number = gobject.TYPE_STRING, gobject.TYPE_FLOAT
    _point = gobject.TYPE_PYOBJECT
    data_types.update(
      worst    = [_text, _text, _point],
      peptide  = [_text, _text, _number, _point],
      geometry = [_text, _text, _number, _point],
      density  = [_text, _number, _number, _point],
      flips    = [_text, _point],
      waters   = [_text, _number, _number, _point])

def mpvalidate_probe_file(name, folder):
  # The files may have been moved or renamed together since they were written
  import os.path
  places = []
  try:
    script = os.path.abspath(__file__)
    places.append(os.path.join(os.path.dirname(script), name))
    if script.endswith("_coot.py"):
      places.append(script[:-len("_coot.py")] + "_probe.txt")
  except NameError:
    pass
  places.extend([name, os.path.join(folder, name)])
  for place in places:
    if os.path.isfile(place): return place
  print("MolProbity: contact dots not shown, cannot find " + name)
  return None

'''

def improve_coot_script(file_name, problems, probe_file):
  with open(file_name) as f: text = f.read()
  start = text.find("\nhandle_read_draw_probe_dots_unformatted(")
  if start < 0: start = text.find("\ngui = coot_molprobity_todo_list_gui(")
  if start < 0 or "class coot_molprobity_todo_list_gui" not in text:
    return False # a version this does not know: leave its script alone
  lists = {}
  lists["worst"] = [(r.label(), ", ".join(r.kinds()), r.xyz)
    for r in problems.worst() if r.severity()[0] > 1][:50]
  lists["peptide"] = [("%s %s %s" % residue_key(r),
    {1: "cis", 2: "twisted"}.get(r.omega_type, ""),
    round(r.omega, 1), point(r.xyz)) for r in outliers(problems.validation.omegalyze)]
  lists["geometry"] = [("%s %s %s" % key, text_, round(sigmas, 1), xyz)
    for sigmas, key, text_, xyz in problems.geometry]
  lists["density"] = [("%s %s %s" % residue_key(r), round(r.score, 2),
    round(r.b_iso, 1), point(r.xyz))
    for r in sorted(problems.poor_density, key=lambda r: r.score)]
  lists["flips"] = [("%s %s %s" % residue_key(r), point(r.xyz))
    for r in problems.flips()]
  lists["waters"] = [("%s %s" % residue_key(r)[:2], round(r.score, 2),
    round(r.b_iso, 1), point(r.xyz))
    for r in sorted(problems.waters(), key=lambda r: r.score)]
  tail = COOT_TAIL
  for name in sorted(lists): tail += "data[%r] = %r\n" % (name, lists[name])
  if probe_file is not None:
    tail += "probe_file = mpvalidate_probe_file(%r, %r)\n" % (
      os.path.basename(probe_file), os.path.dirname(os.path.abspath(probe_file)))
    tail += "if (probe_file is not None):\n"
    tail += "  handle_read_draw_probe_dots_unformatted(probe_file, 0, 0)\n"
    tail += "  show_probe_dots(True, True)\n"
  tail += "gui = mpvalidate_gui(data=data)\n"
  with open(file_name, "w") as f: f.write(text[:start] + "\n" + tail)
  return True

# ---------------------------------------------------------------------------

def is_model(name):
  return re.search(r"\.(pdb|ent|cif|mmcif)(\.gz)?$", name.lower()) is not None

def parse(args):
  """Takes out nproc, outdir and output.prefix; the rest goes to MolProbity"""
  try: n_cpu = len(os.sched_getaffinity(0))
  except AttributeError: n_cpu = os.cpu_count() or 1
  nproc, outdir, prefix, rest = min(4, n_cpu), None, None, []
  for arg in args:
    name, equals, value = arg.partition("=")
    name = name.lstrip("-")
    if equals and name == "nproc":
      if not value.isdigit() or int(value) < 1:
        sys.exit("mpvalidate: nproc must be a whole number, 1 or more")
      nproc = int(value)
    elif equals and name == "outdir": outdir = value
    elif equals and name in ("output.prefix", "prefix"): prefix = value
    else: rest.append(arg)
  return nproc, outdir, prefix, rest

def default_name(args):
  """The model file: the first coordinate file that has atoms in it"""
  for arg in args:
    name = arg.partition("=")[2] if "=" in arg and not os.path.exists(arg) \
      else arg
    if not is_model(name) or not os.path.isfile(name): continue
    if name.lower().endswith("cif"):
      with open(name, errors="replace") as f:
        if not any(line.startswith("_atom_site.") for line in f): continue
    base = os.path.basename(name)
    return re.sub(r"\.(pdb|ent|cif|mmcif)(\.gz)?$", "", base, flags=re.I)
  return None

def main(args):
  if not args or "-h" in args or "--help" in args:
    print(__doc__.strip())
    return 0
  nproc, outdir, prefix, args = parse(args)
  for arg in args:
    if "=" not in arg and not arg.startswith("-") and not os.path.exists(arg):
      sys.exit("mpvalidate: no such file: %s" % arg)
  if prefix is None:
    name = default_name(args)
    if name is None:
      sys.exit("mpvalidate: no model file (.pdb or .cif) found in the arguments")
    prefix = name + "_molprobity"
    if outdir is None: outdir = prefix
  if outdir:
    if not os.path.isdir(outdir): os.makedirs(outdir)
    prefix = os.path.join(outdir, os.path.basename(prefix))

  start = time.time()
  def progress(text):
    print("%5.0f s  %s" % (time.time() - start, text))
    sys.stdout.flush()

  progress("Reading the model and data, calculating R-factors")
  from libtbx.utils import Sorry
  from mmtbx.command_line import molprobity
  background = Background(nproc)
  skip_repeated_scaling()
  run_in_background(background, progress)
  log_name = prefix + ".log"
  try:
    with open(log_name, "w", buffering=1) as log:
      try:
        validation, inputs = molprobity.run(args + ["output.prefix=" + prefix],
          out=log, return_input_objects=True)
      except Sorry as e:
        print("Sorry: %s" % e, file=log)
        print("Sorry: %s" % e, file=sys.stderr)
        print("The log is in %s" % log_name, file=sys.stderr)
        return 1
  finally:
    background.stop()

  progress("Writing the summary")
  problems = Problems(validation)
  names = []
  def file_of(suffix, text):
    if os.path.isfile(prefix + suffix) and \
       os.path.getmtime(prefix + suffix) >= start - 2:
      names.append((os.path.basename(prefix) + suffix, text))
      return prefix + suffix
    return None
  coot_file = file_of("_coot.py", "to-do list for Coot")
  probe_file = file_of("_probe.txt", "contact dots, loaded by the Coot script")
  file_of("_maps.mtz", "2mFo-DFc and mFo-DFc maps")
  file_of(".out", "full MolProbity report")
  file_of(".log", "log of the run")
  if coot_file is not None: improve_coot_script(coot_file, problems, probe_file)
  params = inputs.params.input
  data_file = params.xray_data.file_name
  lines = write_summary(prefix + "_summary.txt", problems,
    params.pdb.file_name[0], data_file, names)
  progress("Done")
  end = lines.index("Problems by chain")
  first = lines.index("Overall quality")
  print("\n" + "\n".join(lines[first:end]).rstrip())
  print("\nWhat to look at first: %s_summary.txt" % prefix)
  return 0

if __name__ == "__main__":
  sys.exit(main(sys.argv[1:]))
