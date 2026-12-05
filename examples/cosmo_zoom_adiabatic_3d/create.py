""" cosmo_zoom_adiabatic_3d/create.py
Copies zoom initial conditions (dark matter only; made with MUSIC from the parameter file of AREPO's
cosmo_zoom_gravity_only_3d) into the run directory and writes the output list.
The ICs are made once, outside this script, in ~/mm-reference/music-src/ (see README.md).
Usage: create.py <run directory>      (environment variable ZOOM_ICS selects another IC file)
"""
import os
import shutil
import sys

import numpy as np

simulation_directory = str(sys.argv[1])
print("create.py " + simulation_directory)

# default: 32^3 background grid (levelmin 5), 256^3 effective resolution in the zoom region (levelmax 8)
ics = os.path.expanduser("~/mm-reference/music-src/" + os.environ.get("ZOOM_ICS", "ics_zoom_min5_l8"))
if not os.path.exists(ics):
    print("CREATE: ERROR: missing " + ics)
    sys.exit(1)
shutil.copyfile(ics, os.path.join(simulation_directory, "ics"))

# same output times as cosmo_zoom_gravity_only_3d: z = 50, 4, 3, 2, 1, 0.5, 0
outputTimes = np.array([0.0197, 0.2, 0.25, 0.33, 0.5, 0.66, 1], dtype=np.float64)
np.savetxt(os.path.join(simulation_directory, "output_list.txt"), np.array([outputTimes, np.ones_like(outputTimes)]).T, fmt="%g %1.f")
sys.exit(0)
