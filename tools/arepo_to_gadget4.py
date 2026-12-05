#!/usr/bin/env python3
"""Translate the settings of an AREPO run (Config.sh and param.txt) into those of GADGET-4 with VORONOI.

usage: arepo_to_gadget4.py AREPO_DIR OUT_DIR

AREPO_DIR holds AREPO's Config.sh and param.txt; the GADGET-4 versions are written to OUT_DIR (which may be the
same directory: the files are then overwritten). Option and parameter names follow the mapping of
documentation/moving_mesh_design.md, section 14:

- Mesh-only options and parameters keep their AREPO names.
- Concepts that GADGET-4 already has get the GADGET-4 name (NSOFTTYPES -> NSOFTCLASSES, LONGIDS -> IDS_64BIT, ...).
- Run-time switches of AREPO that are compile-time options in GADGET-4 (CoolingOn, StarformationOn,
  PeriodicBoundariesOn) are checked against the configuration and dropped.
- Parameters that only GADGET-4 has get the value that reproduces AREPO's behaviour (e.g. Hubble from the units).
- RCUT is translated as given; without it GADGET-4 uses its default of 7.0 (AREPO's is 4.5): AREPO runs that are compared
  with GADGET-4 set RCUT=7 in their Config.sh.
- PLACEHIGHRESREGION adds RANDOMIZE_DOMAINCENTER (which GADGET-4 needs for it) and HRPMGRID = GRIDBOOST * PMGRID (AREPO's size
  of the high-resolution grid; GRIDBOOST defaults to 2); ENLARGEREGION is dropped; HIERARCHICAL_GRAVITY with PMGRID adds
  TREEPM_NOTIMESPLIT (GADGET-4's requirement).
- ALLOW_DIRECT_SUMMATION without DIRECT_SUMMATION_THRESHOLD adds DIRECT_SUMMATION_THRESHOLD=3000, AREPO's default (GADGET-4's
  is 500).
- PLACEHIGHRESREGION gives a warning: GADGET-4 stops if the high-resolution particles span 1/8 of the box or more, which the
  translator cannot check (it does not read the initial conditions).
- ICFormat 1 or 2 adds GADGET2_HEADER: such files (AREPO's own, MUSIC's) have the 256-byte header of GADGET-2, which
  GADGET-4 reads only with this option.

The script stops with an error for every option or parameter it does not know, and for settings that GADGET-4
cannot reproduce (e.g. reflective boundaries), instead of silently dropping them.
"""

import os
import re
import sys

# ------------------------------------------------------------------------------------------------ Config.sh

# AREPO option -> GADGET-4 option (None: dropped, because GADGET-4 needs no counterpart)
OPTION_MAP = {
    "NSOFTTYPES": "NSOFTCLASSES",
    "NSOFTTYPES_HYDRO": "NSOFTCLASSES_HYDRO",
    "USE_SFR": "STARFORMATION",
    "LONGIDS": "IDS_64BIT",
    "OUTPUTPOTENTIAL": "OUTPUT_POTENTIAL",
    "OUTPUTACCELERATION": "OUTPUT_ACCELERATION",
    "OUTPUTTIMESTEP": "OUTPUT_TIMESTEP",
    "HAVE_HDF5": None,
    "INPUT_IN_DOUBLEPRECISION": None,
    "DEBUG": None,
    "NGB_TREE_DOUBLEPRECISION": None,
    "PROCESS_TIMES_OF_OUTPUTLIST": None,
    "VORONOI_DYNAMIC_UPDATE": None,
    "DO_NOT_RANDOMIZE_DOMAINCENTER": None,  # GADGET-4 shifts the box only with RANDOMIZE_DOMAINCENTER (design document, section 16)
    "MULTIPLE_NODE_SOFTENING": None,  # GADGET-4's tree handles nodes with particles of different softening by itself
    "ENLARGEREGION": None,  # GADGET-4 enlarges the high-resolution PM region by aligning it with its placing blocks
    "OUTPUT_COORDINATES_IN_DOUBLEPRECISION": "OUTPUT_IN_DOUBLEPRECISION",
}

# AREPO options that are macros of GADGET-4's code without an entry in Template-Config.sh (defines_extra): kept as they are
OPTION_KEEP = {"DIRECT_SUMMATION_THRESHOLD"}

# AREPO options that GADGET-4 cannot reproduce (design document, sections 11 and 16)
OPTION_UNSUPPORTED = {
    "REFLECTIVE_X": "reflective and inflow/outflow boundaries are not ported",
    "REFLECTIVE_Y": "reflective and inflow/outflow boundaries are not ported",
    "REFLECTIVE_Z": "reflective and inflow/outflow boundaries are not ported",
    "LONG_X": "stretched boxes with arbitrary factors are not available",
    "LONG_Y": "stretched boxes with arbitrary factors are not available",
    "LONG_Z": "stretched boxes with arbitrary factors are not available",
    "CELL_CENTER_GRAVITY": "not ported",
}


def read_config(fname):
    """returns a list of (name, value or None, comment)"""
    opts = []
    for line in open(fname):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        m = re.match(r"([A-Za-z_][A-Za-z0-9_]*)(=(\S+))?\s*(#.*)?$", s)
        if not m:
            raise SystemExit("cannot parse line of %s: %s" % (fname, line.rstrip()))
        opts.append((m.group(1), m.group(3), (m.group(4) or "").lstrip("#").strip()))
    return opts


def gadget4_options(template):
    names = set()
    for line in open(template):
        m = re.match(r"#?\s*([A-Z_][A-Z0-9_]*)(=\S+)?\s", line + " ")
        if m:
            names.add(m.group(1))
    return names


def translate_config(arepo_cfg, template):
    known = gadget4_options(template)
    out = [("VORONOI", None, "moving-mesh hydrodynamics (added by arepo_to_gadget4.py)")]
    have = {"VORONOI"}
    errors = []
    gridboost = 2  # AREPO's default (gravity/pm/pm_nonperiodic.c)
    for name, value, comment in read_config(arepo_cfg):
        if name == "GRIDBOOST":
            gridboost = int(value)
            continue
        if name in OPTION_KEEP:
            out.append((name, value, comment))
            have.add(name)
            continue
        if name in OPTION_UNSUPPORTED:
            errors.append("%s: %s" % (name, OPTION_UNSUPPORTED[name]))
            continue
        if name in OPTION_MAP:
            name = OPTION_MAP[name]
            if name is None:
                continue
        if name not in known:
            errors.append("%s: unknown to GADGET-4 (not in Template-Config.sh)" % name)
            continue
        if name not in have:
            out.append((name, value, comment))
            have.add(name)
    if "PERIODIC" not in have:
        out.insert(1, ("PERIODIC", None, "periodic box (AREPO's default; required by VORONOI)"))
    # (RCUT: GADGET-4 keeps its default of 7.0; AREPO is run with RCUT=7 for the comparisons, user decision of 2026-12-03)
    values = {name: value for name, value, comment in out}
    if "PLACEHIGHRESREGION" in have:
        # GADGET-4 places the high-resolution region with the random shift of the box; AREPO shifts the box by default
        if "RANDOMIZE_DOMAINCENTER" not in have:
            out.append(("RANDOMIZE_DOMAINCENTER", None, "required by PLACEHIGHRESREGION in GADGET-4 (added by arepo_to_gadget4.py)"))
            have.add("RANDOMIZE_DOMAINCENTER")
        # the same number of cells in the high-resolution FFT grid: AREPO's has GRIDBOOST * PMGRID, GADGET-4's HRPMGRID. (The
        # regions they cover are sized differently, AREPO: ENLARGEREGION times the region plus margins of the short-range
        # cut-off; GADGET-4: the smallest power-of-two block of at least 1.125 times the region. So the cell sizes differ.)
        if "HRPMGRID" not in have and "PMGRID" in values:
            out.append(("HRPMGRID", str(gridboost * int(values["PMGRID"])),
                        "GRIDBOOST * PMGRID of AREPO's configuration (added by arepo_to_gadget4.py)"))
        print("arepo_to_gadget4.py: WARNING: with PLACEHIGHRESREGION, GADGET-4 stops at the first domain decomposition if the "
              "high-resolution particles span 1/8 of the box or more in any direction (domain_box.cc); AREPO has no such limit")
    if "ALLOW_DIRECT_SUMMATION" in have and "DIRECT_SUMMATION_THRESHOLD" not in have:
        # the defaults differ: AREPO 3000 (main/allvars.h), GADGET-4 500 (data/constants.h)
        out.append(("DIRECT_SUMMATION_THRESHOLD", "3000", "AREPO's default; GADGET-4's is 500 (added by arepo_to_gadget4.py)"))
    if "HIERARCHICAL_GRAVITY" in have and "PMGRID" in have and "TREEPM_NOTIMESPLIT" not in have:
        # GADGET-4 allows hierarchical gravity with the PM force only without the time splitting of the force
        out.append(("TREEPM_NOTIMESPLIT", None, "required by HIERARCHICAL_GRAVITY with PMGRID in GADGET-4 (added by arepo_to_gadget4.py)"))
    if errors:
        raise SystemExit("Config.sh cannot be translated:\n  " + "\n  ".join(errors))
    return out


def write_config(opts, fname, source):
    with open(fname, "w") as f:
        f.write("# GADGET-4 configuration translated from %s by tools/arepo_to_gadget4.py\n\n" % source)
        for name, value, comment in opts:
            s = name if value is None else "%s=%s" % (name, value)
            f.write("%-40s # %s\n" % (s, comment) if comment else s + "\n")


# ------------------------------------------------------------------------------------------------ param.txt

PARAM_RENAME = {
    "NumFilesWrittenInParallel": "MaxFilesWithConcurrentIO",
}

PARAM_RENAME_PATTERNS = [
    (r"SofteningComovingType(\d+)$", r"SofteningComovingClass\1"),
    (r"SofteningMaxPhysType(\d+)$", r"SofteningMaxPhysClass\1"),
    (r"SofteningTypeOfPartType(\d+)$", r"SofteningClassOfPartType\1"),
]

# AREPO parameters without a counterpart in GADGET-4
# (ErrTolThetaSubfind: AREPO's opening angle of SUBFIND's tree walks; GADGET-4's SUBFIND uses its gravity tree's criterion)
PARAM_DROP = {"ResubmitOn", "ResubmitCommand", "TypeOfTimestepCriterion", "MultipleDomains", "ErrTolThetaSubfind"}

# AREPO run-time switches that are compile-time options in GADGET-4: value required by the configuration
PARAM_SWITCH = {"CoolingOn": "COOLING", "StarformationOn": "STARFORMATION", "PeriodicBoundariesOn": "PERIODIC"}

# parameters that GADGET-4 knows in every configuration
PARAM_BASE = """InitCondFile OutputDir SnapshotFileBase OutputListFilename OutputListOn Omega0 OmegaBaryon OmegaLambda Hubble
HubbleParam BoxSize MaxMemSize TimeOfFirstSnapshot CpuTimeBetRestartFile TimeBetStatistics TimeBegin TimeMax TimeBetSnapshot
UnitVelocity_in_cm_per_s UnitLength_in_cm UnitMass_in_g GravityConstantInternal ErrTolIntAccuracy ErrTolTheta ErrTolThetaMax
ErrTolForceAcc MaxSizeTimestep MinSizeTimestep CourantFac DesNumNgb TopNodeFactor ActivePartFracForNewDomainDecomp
MaxNumNgbDeviation ComovingIntegrationOn ICFormat SnapFormat NumFilesPerSnapshot MaxFilesWithConcurrentIO
TypeOfOpeningCriterion TimeLimitCPU InitGasTemp MinEgySpec MinGasTemp MinimumDensityOnStartUp LimitUBelowThisDensity
LimitUBelowCertainDensityToThisValue""".split()

HUBBLE = 3.2407789e-18  # in h/sec (AREPO: allvars.h)


def conditional_params(opts):
    """parameters of GADGET-4 that exist only in some configurations (data/allvars.cc)"""
    o = {name for name, value, comment in opts}
    p = set()
    if "VORONOI_STATIC_MESH" not in o:
        p.add("CellShapingSpeed")
        p.add("CellMaxAngleFactor" if "REGULARIZE_MESH_FACE_ANGLE" in o else "CellShapingFactor")
    if "REFINEMENT_SPLIT_CELLS" in o or "REFINEMENT_MERGE_CELLS" in o:
        p |= {"ReferenceGasPartMass", "TargetGasMassFactor", "RefinementCriterion", "DerefinementCriterion"}
    if "REFINEMENT_VOLUME_LIMIT" in o:
        p |= {"MaxVolumeDiff", "MinVolume", "MaxVolume"}
    if "ONEDIMS_SPHERICAL" in o:
        p |= {"CoreRadius", "CoreMass"}
    if "MHD_SEEDFIELD" in o:
        p |= {"MHDSeedDir", "MHDSeedValue"}
    if "ADAPTIVE_HYDRO_SOFTENING" in o:
        p |= {"MinimumComovingHydroSoftening", "AdaptiveHydroSofteningSpacing", "GasSoftFactor"}
    if "TREEPM_NOTIMESPLIT" in o or "PLACEHIGHRESREGION" in o:
        p.add("ActivePartFracForPMinsteadOfEwald")
    if "SUBFIND" in o:
        p.add("DesLinkNgb")
    if "COOLING" in o:
        p.add("TreecoolFile")
    if "STARFORMATION" in o:
        p |= {"CritOverDensity", "CritPhysDensity", "FactorSN", "FactorEVP", "TempSupernova", "TempClouds", "MaxSfrTimescale"}
    return p


def read_params(fname):
    params = []
    for line in open(fname):
        s = line.split("%")[0].strip()
        if not s:
            continue
        parts = s.split()
        # as AREPO's parameter reader (sscanf of two words), only the first word after the name is the value; the rest of the
        # line is a comment (e.g. after ';')
        params.append((parts[0], parts[1] if len(parts) > 1 else ""))
    return params


def translate_params(arepo_par, opts):
    o = {name: value for name, value, comment in opts}
    nsoft = int(o["NSOFTCLASSES"]) if o.get("NSOFTCLASSES") else 6  # GADGET-4's default is NTYPES = 6
    allowed = set(PARAM_BASE) | conditional_params(opts)
    for i in range(nsoft):
        allowed |= {"SofteningComovingClass%d" % i, "SofteningMaxPhysClass%d" % i}
    for i in range(6):
        allowed.add("SofteningClassOfPartType%d" % i)

    out, errors, dropped = {}, [], []
    for name, value in read_params(arepo_par):
        if name in PARAM_DROP:
            dropped.append(name)
            continue
        if name in PARAM_SWITCH:
            on = PARAM_SWITCH[name] in o
            if name == "PeriodicBoundariesOn" and int(value) == 0 and "GRAVITY_NOT_PERIODIC" in o:
                on = False  # AREPO: open gravity in the periodic box of the cells; GADGET-4: PERIODIC with GRAVITY_NOT_PERIODIC
            if int(value) != int(on):
                errors.append("%s=%s, but the configuration has %s %s" % (name, value, PARAM_SWITCH[name], "on" if on else "off"))
            dropped.append(name)
            continue
        new = PARAM_RENAME.get(name, name)
        for pat, rep in PARAM_RENAME_PATTERNS:
            new = re.sub(pat, rep, new)
        m = re.match(r"Softening(Comoving|MaxPhys)Class(\d+)$", new)
        if m and int(m.group(2)) >= nsoft:
            dropped.append(name)  # softening classes that this configuration does not have
            continue
        if new not in allowed:
            if name == "GasSoftFactor":  # in GADGET-4 only used with ADAPTIVE_HYDRO_SOFTENING
                dropped.append(name)
                continue
            errors.append("%s: unknown to GADGET-4 in this configuration" % name)
            continue
        out[new] = value

    # parameters that only GADGET-4 has
    if "Hubble" not in out:
        out["Hubble"] = "%.8g" % (HUBBLE * float(out["UnitLength_in_cm"]) / float(out["UnitVelocity_in_cm_per_s"]))
    if "ErrTolThetaMax" not in out:
        out["ErrTolThetaMax"] = "1.0"
    if "ActivePartFracForPMinsteadOfEwald" in allowed and "ActivePartFracForPMinsteadOfEwald" not in out:
        # with TREEPM_NOTIMESPLIT or PLACEHIGHRESREGION: the fraction of active particles above which GADGET-4 uses TreePM instead
        # of the tree with Ewald correction (only a choice of method for the same total force); the value of its documentation
        out["ActivePartFracForPMinsteadOfEwald"] = "0.1"
    for name in sorted(allowed - set(out)):
        if not name.startswith("Softening"):
            errors.append("%s: required by GADGET-4, but not set in %s" % (name, arepo_par))
    if errors:
        raise SystemExit("param.txt cannot be translated:\n  " + "\n  ".join(errors))
    return out, dropped


def check_output_times(params):
    """GADGET-4 rounds every output time to the nearest multiple of the largest power-of-two subdivision of the run time
    that is not larger than MaxSizeTimestep (main/run.cc, find_next_outputtime()); AREPO writes at the first
    synchronization point after the requested time. Returns a warning if the two codes would write at different times
    (only checked for non-comoving runs without output list)."""
    if int(params.get("ComovingIntegrationOn", 0)) or int(params.get("OutputListOn", 0)):
        return None
    t0, t1 = float(params["TimeBegin"]), float(params["TimeMax"])
    first, step = float(params["TimeOfFirstSnapshot"]), float(params["TimeBetSnapshot"])
    timebase = 1 << 29  # TIMEBASE of GADGET-4 and AREPO (TIMEBINS = 29)
    interval = (t1 - t0) / timebase
    timax = timebase
    while timax > int(float(params["MaxSizeTimestep"]) / interval):
        timax >>= 1
    shifted = []
    t = first
    while t <= t1 * (1 + 1e-12):
        if t >= t0:
            ti = (t - t0) / interval
            if abs(ti / timax - round(ti / timax)) > 1e-9:
                shifted.append(t)
        t += step
    if shifted:
        return ("output times %s are not multiples of %g after TimeBegin: GADGET-4 rounds them to the nearest multiple, "
                "AREPO writes at the next synchronization point, so the snapshots of the two codes will not be at the same "
                "times" % (", ".join("%g" % x for x in shifted[:5]) + (", ..." if len(shifted) > 5 else ""), timax * interval))
    return None


def write_params(params, fname, source, dropped):
    with open(fname, "w") as f:
        f.write("%% GADGET-4 parameters translated from %s by tools/arepo_to_gadget4.py\n" % source)
        if dropped:
            f.write("%% dropped (no counterpart in GADGET-4): %s\n" % " ".join(dropped))
        f.write("\n")
        for name, value in params.items():
            f.write("%-40s %s\n" % (name, value))


def main():
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    src, dst = sys.argv[1], sys.argv[2]
    template = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "Template-Config.sh")
    opts = translate_config(os.path.join(src, "Config.sh"), template)
    params, dropped = translate_params(os.path.join(src, "param.txt"), opts)
    if params.get("ICFormat") in ("1", "2") and "GADGET2_HEADER" not in [name for name, value, comment in opts]:
        # initial conditions in AREPO's formats 1 and 2 have the 256-byte header of GADGET-2
        opts.append(("GADGET2_HEADER", None, "ICFormat %s: GADGET-2 header (added by arepo_to_gadget4.py)" % params["ICFormat"]))
    warning = check_output_times(params)
    if warning:
        print("arepo_to_gadget4.py: WARNING: " + warning)
    os.makedirs(dst, exist_ok=True)
    label = os.path.basename(os.path.normpath(src))  # no absolute paths in the written files
    write_config(opts, os.path.join(dst, "Config.sh"), os.path.join(label, "Config.sh"))
    write_params(params, os.path.join(dst, "param.txt"), os.path.join(label, "param.txt"), dropped)
    print("arepo_to_gadget4.py: wrote %s and %s" % (os.path.join(dst, "Config.sh"), os.path.join(dst, "param.txt")))


if __name__ == "__main__":
    main()
