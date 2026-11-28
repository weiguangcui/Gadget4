#!/bin/bash


# Dark matter cosmological simulation with 128^3 resolution in a 50 Mpc/h box for
# which ICs are created on the fly, and the LEAN option is used.
make -j 8 DIR=examples/DM-L50-N128


# DM-only zoom simulation of the formation of a Milky Way-sized halo.
make -j 8 DIR=examples/DM-Zoom-Aq-C-5


# Simple galaxy collision with gas and ongoing star formation.
make -j 8 DIR=examples/CollidingGalaxiesSFR


# A simulation of the Santa Barbara cluster at 2 x 64^3 resolution using pressure-SPH.
make -j 8 DIR=examples/SantaBarbara-PSPH-64



# The following examples are realizations of the (small) test problems contained
# in the GADGET-2 distribution from Springel (2005).

# collisionless galaxy collision
make -j 8 DIR=examples/G2-galaxy

# cosmological simulation of a galaxy cluster
make -j 8 DIR=examples/G2-cluster 

# gravitational collapse of a cold gas cloud ("Evrard test")
make -j 8 DIR=examples/G2-gassphere 

# low resolution cosmological simulation with gas
make -j 8 DIR=examples/G2-lcdm-gas 


# Moving-mesh hydrodynamics (VORONOI, ported from AREPO), 1D tests: a sound wave (AREPO's wave_1d) and a periodic
# double shock tube; see the README.md in each directory.
make -j 8 DIR=examples/wave_1d
make -j 8 DIR=examples/shocktube_double_1d

# Moving-mesh hydrodynamics in 2D and 3D: AREPO's Yee and Gresho vortices, and a point explosion in a periodic box;
# see the README.md in each directory.
make -j 8 DIR=examples/yee_2d
make -j 8 DIR=examples/gresho_2d
make -j 8 DIR=examples/sedov_3d

# Moving-mesh hydrodynamics with self-gravity (Evrard collapse, polytrope) and with refinement (point explosion);
# see the README.md in each directory.
make -j 8 DIR=examples/evrard_3d
make -j 8 DIR=examples/polytrope_3d
make -j 8 DIR=examples/sedov_refine_3d

# Moving-mesh hydrodynamics in comoving coordinates: Zel'dovich pancake; see its README.md.
make -j 8 DIR=examples/zeldovich_3d

# Moving-mesh hydrodynamics with passive scalars, and with GADGET-4's cooling and star formation acting on cells
# (each of the last two also has an SPH version, Config-sph.sh); see the README.md in each directory.
make -j 8 DIR=examples/scalar_advection_2d
make -j 8 DIR=examples/scalar_refine_3d
make -j 8 DIR=examples/cooling_box_3d
make -j 8 DIR=examples/sfr_box_3d

# Moving-mesh hydrodynamics with open gravity in the periodic box of the cells (GRAVITY_NOT_PERIODIC); see its README.md.
make -j 8 DIR=examples/evrard_open_3d

# Moving-mesh hydrodynamics with GADGET-4's analysis modules: FoF and SUBFIND, light-cones (needs chealpix and cfitsio),
# merger trees (each of the last two also has an SPH version, Config-sph.sh); see the README.md in each directory.
make -j 8 DIR=examples/cosmo_box_adiabatic_3d
make -j 8 DIR=examples/lightcone_3d
make -j 8 DIR=examples/mergertree_box_3d

# M11: spherically symmetric 1D mesh (AREPO's polytrope example), and refinement restricted to high-resolution gas;
# see the README.md in each directory. OPTIMIZE_MEMORY_USAGE is tested on sedov_3d and sedov_refine_3d (Config-add).
make -j 8 DIR=examples/polytrope_1d_spherical
make -j 8 DIR=examples/sedov_highres_3d

# M11b: magnetohydrodynamics (AREPO's Alfven wave and current sheet examples); see the README.md in each directory.
make -j 8 DIR=examples/alfven_wave_1d
make -j 8 DIR=examples/current_sheet_2d
