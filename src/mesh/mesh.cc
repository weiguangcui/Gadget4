/*******************************************************************************
 * \copyright   This file is part of the GADGET4 N-body/SPH code developed
 * \copyright   by Volker Springel. Copyright (C) 2014-2020 by Volker Springel
 * \copyright   (vspringel@mpa-garching.mpg.de) and all contributing authors.
 *******************************************************************************/

/*! \file  mesh.cc
 *
 *  \brief start-up of the moving-mesh solver
 *
 *  This file is new in GADGET-4. Its start-up functions do for the cells what AREPO (public version, commit
 *  351aa81) does in begrun() (src/init/begrun.c), init() (src/init/init.c) and read_ic() (src/io/read_ic.c);
 *  the statements taken from there are marked. It also holds the cell-side part of the coupling to GADGET-4's star
 *  formation (remove_cells_converted_into_stars()).
 */

#include "gadgetconfig.h"

#ifdef VORONOI

#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <algorithm>

#include "../data/allvars.h"
#include "../data/dtypes.h"
#include "../data/mymalloc.h"
#include "../data/simparticles.h"
#include "../domain/domain.h"
#include "../main/main.h"
#include "../mesh/mesh.h"
#include "../mpi_utils/mpi_utils.h"
#include "../system/system.h"

/*! \brief Sets up what the mesh solver needs independently of the initial conditions.
 *
 *  Called by mesh_init() at start-up, and by the first create_mesh() of a run that is resumed from restart
 *  files. In AREPO these statements are in begrun() and init().
 */
/*! AREPO's begrun(): a minimum specific energy (MinEgySpec) of zero means that it is derived from MinGasTemp. Also called after
 *  the parameters are read again at a restart (restart::load()): the derived value is stored in All, but the zero of the
 *  parameter file replaces it there (in AREPO, begrun() derives it before the restart files are read).
 */
void voronoi::set_minimum_specific_energy(void)
{
  double meanweight = 4.0 / (1 + 3 * HYDROGEN_MASSFRAC); /* note: assuming NEUTRAL GAS */

  if(All.MinEgySpec == 0)
    {
      All.MinEgySpec = 1 / meanweight * (1.0 / GAMMA_MINUS1) * (BOLTZMANN / PROTONMASS) * All.MinGasTemp;
      All.MinEgySpec *= All.UnitMass_in_g / All.UnitEnergy_in_cgs;

      D->mpi_printf("BEGRUN: MinEgySpec set to %g based on MinGasTemp=%g\n", All.MinEgySpec, All.MinGasTemp);
    }
}

void voronoi::mesh_prepare(void)
{
  if(MeshPrepared)
    return;

  MeshPrepared = 1;

  /* the mesh box is the periodic box of GADGET-4 */
  boxSize_X = All.BoxSize;
  boxSize_Y = All.BoxSize;
  boxSize_Z = All.BoxSize;
  boxHalf_X = 0.5 * boxSize_X;
  boxHalf_Y = 0.5 * boxSize_Y;
  boxHalf_Z = 0.5 * boxSize_Z;

  /* AREPO: begrun() */
  EgyInjection = 0;

  init_scalars();

  init_gradients();

  set_minimum_specific_energy();

  /* AREPO: init() */
  Mesh      = {};
  DeRefMesh = {};

  DeRefMesh.Indi.AllocFacNdp = MIN_ALLOC_NUMBER;
  DeRefMesh.Indi.AllocFacNdt = MIN_ALLOC_NUMBER;

  Mesh.Indi.AllocFacNdp = 1.2 * Tp->NumGas + MIN_ALLOC_NUMBER;
  Mesh.Indi.AllocFacNdt = 8.0 * Tp->NumGas + MIN_ALLOC_NUMBER;
  Mesh.Indi.AllocFacNvf = 8.0 * Tp->NumGas + MIN_ALLOC_NUMBER;

#if defined(DEBUG_VORONOI_CONNECTIVITY)
  /* (M13, debug only) small, so that the list of connections must grow often, also in the repair and by a move to the top of the
   * memory stack (voronoi_grow_connectivity()); this changes the memory layout, which can change results only through the
   * export limit of the ghost search (a fraction of the free memory, voronoi_ghost_search.cc) */
  Mesh.Indi.AllocFacNvc = 2.0 * Tp->NumGas + MIN_ALLOC_NUMBER;
#else
  Mesh.Indi.AllocFacNvc = 16.0 * Tp->NumGas + MIN_ALLOC_NUMBER;
#endif
  Nvc                   = 0;

  Mesh.Indi.AllocFacNinlist     = 1.2 * Tp->NumGas + MIN_ALLOC_NUMBER;
  Mesh.Indi.AllocFacN_DP_Buffer = 0.2 * Tp->NumGas + MIN_ALLOC_NUMBER;
  Mesh.Indi.AllocFacNflux       = 0.01 * Tp->NumGas + MIN_ALLOC_NUMBER;
  Mesh.Indi.AllocFacNradinflux  = 0.01 * Tp->NumGas + MIN_ALLOC_NUMBER;
}

/*! \brief Prepares the cells at start-up.
 *
 *  Called from sim::init() once the neighbour tree exists, for runs that start from initial conditions or from
 *  a snapshot. The function takes the place of GADGET-4's SPH density loop and entropy initialisation: it
 *  constructs the mesh and sets the conserved variables of the cells from the quantities read in
 *  (AREPO: read_ic() and init()).
 */
void voronoi::mesh_init(void)
{
#ifdef ONEDIMS
  D->mpi_printf("VORONOI: moving-mesh hydrodynamics in 1D\n");
#else
  D->mpi_printf("VORONOI: moving-mesh hydrodynamics in %dD, exact geometric predicates use GMP %s\n", DIMS, gmp_version);
#endif

  /* GADGET-4: the global number of cells is counted anew. (With GENERATE_GAS_IN_ICS, upstream GADGET-4 counts the generated
   * gas twice, once in advance when the initial conditions are read or made and once when the gas is generated; with cells,
   * init() now counts the totals anew right after the gas is generated, so this is a check.) */
  long long totnumgas;
  sumup_large_ints(1, &Tp->NumGas, &totnumgas, D->Communicator);
  if(totnumgas != Tp->TotNumGas)
    {
      D->mpi_printf("VORONOI: the global number of gas cells was given as %lld, but is %lld; corrected\n", (long long)Tp->TotNumGas,
                    totnumgas);
      Tp->TotNumGas = totnumgas;
    }

  if(Tp->TotNumGas == 0)
    return;

  mesh_prepare();

  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  /* cell masses change with time: they are always stored for each cell, also in snapshot files (AREPO: read_ic()) */
  All.MassTable[0] = 0;

  /* AREPO: read_ic() */
  if(All.RestartFlag == RST_BEGIN)
    {
      if(All.InitGasTemp > 0)
        {
          for(int i = 0; i < Tp->NumGas; i++)
            {
              if(D->ThisTask == 0 && i == 0 && SphP[i].Utherm == 0)
                printf("READIC: Initializing u from InitGasTemp!\n");

              if(SphP[i].Utherm == 0)
                SphP[i].Utherm = All.InitGasU;
            }
        }
    }

  for(int i = 0; i < Tp->NumGas; i++)
    SphP[i].Utherm = std::max<double>(All.MinEgySpec, SphP[i].Utherm);

#ifdef REFINEMENT
  /* AREPO: init(), the global variables that depend on the mean cell mass (computed, as in AREPO, from the masses as
   * they are read, i.e. before READ_MASS_AS_DENSITY_IN_INPUT converts them) */
  {
    long long num = 0, glob_num;
    double mass = 0, glob_mass;

    for(int i = 0; i < Tp->NumGas; i++)
#ifdef REFINEMENT_HIGH_RES_GAS
      if(SphP[i].AllowRefinement != 0) /* as AREPO: only cells that may be refined */
#else
      if(P[i].getType() == 0)
#endif
        {
          num += 1;
          mass += P[i].getMass();
        }

    MPI_Allreduce(&num, &glob_num, 1, MPI_LONG_LONG, MPI_SUM, D->Communicator);
    MPI_Allreduce(&mass, &glob_mass, 1, MPI_DOUBLE, MPI_SUM, D->Communicator);

    if(Tp->TotNumGas > 0 && (glob_num == 0 || glob_mass == 0))
      Terminate("TotNumGas(=%lld) > 0 && (glob_num(=%lld) == 0 || glob_mass(=%g) == 0)", (long long)Tp->TotNumGas, glob_num,
                glob_mass);

    if(All.ReferenceGasPartMass == 0)
      {
        if(!All.ComovingIntegrationOn)
          Terminate("In non-comoving runs, ReferenceGasPartMass must be set to a non-zero value");

        All.ReferenceGasPartMass = glob_mass / glob_num;

        D->mpi_printf("REFINEMENT: The mean cell mass, which is used as a reference, is %g\n", All.ReferenceGasPartMass);
      }
    else
      D->mpi_printf("REFINEMENT: The given reference cell mass is %g\n", All.ReferenceGasPartMass);

    All.TargetGasMass = All.TargetGasMassFactor * All.ReferenceGasPartMass;
    D->mpi_printf("REFINEMENT: setting All.TargetGasMass=%g\n", All.TargetGasMass);
  }
#endif

  /* AREPO: init(), initialization of the cell properties. In AREPO the centre of mass is read from a snapshot if it
   * is stored there (RestartFlag == 2 sets it to the position only in the same way); here it always starts at the
   * position of the mesh-generating point, and create_mesh() below computes it. */
  for(int i = 0; i < Tp->NumGas; i++)
    {
      double pos[3];
      Tp->intpos_to_pos(P[i].IntPos, pos);

      for(int j = 0; j < 3; j++)
        SphP[i].Center[j] = pos[j];

      /* (SphP.Hsml and SphP.MaxDelaunayRadius were set by sim::setup_smoothinglengths()) */
      SphP[i].ActiveArea        = 0;
      SphP[i].SurfaceArea       = 0;
      SphP[i].first_connection  = -1;
      SphP[i].last_connection   = -1;
      SphP[i].CurrentMaxTiStep  = 0;
      SphP[i].Csnd              = 0;
      SphP[i].Grad              = {};

#if defined(REGULARIZE_MESH_FACE_ANGLE) || defined(OUTPUT_MESH_FACE_ANGLE)
      SphP[i].MaxFaceAngle = 0;
#endif
#if defined(REGULARIZE_MESH_CM_DRIFT_USE_SOUNDSPEED) || defined(OUTPUT_CURLVEL)
      SphP[i].CurlVel = 0;
#endif
#if defined(OUTPUT_DIVVEL)
      SphP[i].DivVel = 0;
#endif
#ifdef MHD
      SphP[i].DivB = 0; /* (in 1D, AREPO computes neither the divergence nor the curl of the magnetic field) */
      for(int j = 0; j < 3; j++)
        SphP[i].CurlB[j] = 0;
#endif
#ifdef REFINEMENT_SPLIT_CELLS
      for(int j = 0; j < 3; j++)
        SphP[i].SepVector[j] = 0;
#endif
    }

  /* AREPO: init(), from here on */
  create_mesh();
  mesh_setup_exchange();

  double mass = 0;

  for(int i = 0; i < Tp->NumGas; i++)
    {
      if(All.RestartFlag == RST_BEGIN)
        {
#ifdef READ_MASS_AS_DENSITY_IN_INPUT
          P[i].setMass(P[i].getMass() * SphP[i].Volume);
#endif /* #ifdef READ_MASS_AS_DENSITY_IN_INPUT */
        }

      SphP[i].Density = P[i].getMass() / SphP[i].Volume;

      if(SphP[i].Density < All.MinimumDensityOnStartUp)
        {
          SphP[i].Density = All.MinimumDensityOnStartUp;

          P[i].setMass(SphP[i].Volume * SphP[i].Density);
        }

      SphP[i].Momentum[0] = P[i].getMass() * P[i].Vel[0];
      SphP[i].Momentum[1] = P[i].getMass() * P[i].Vel[1];
      SphP[i].Momentum[2] = P[i].getMass() * P[i].Vel[2];

#ifdef MHD
#ifdef MHD_SEEDFIELD
      if(All.RestartFlag == RST_BEGIN)
        {
          if(i == 0)
            {
              D->mpi_printf("MHD Seed field=%g, direction=%d\n", All.B_value, All.B_dir);
            }

          int k;
          double bfac = 1. / (sqrt(All.UnitMass_in_g / All.UnitLength_in_cm) / (All.UnitTime_in_s / All.HubbleParam));

          double B_value = All.B_value;

          for(k = 0; k < 3; k++)
            if(All.B_dir & (1 << k))
              {
                SphP[i].BConserved[k] = B_value * SphP[i].Volume * bfac;
                SphP[i].B[k]          = SphP[i].BConserved[k] / SphP[i].Volume;
              }
            else
              {
                SphP[i].BConserved[k] = 0;
                SphP[i].B[k]          = SphP[i].BConserved[k] / SphP[i].Volume;
              }

          if(i == 0)
            {
              D->mpi_printf("BConserved[0] = %g|%g|%g\n", SphP[i].BConserved[0], SphP[i].BConserved[1], SphP[i].BConserved[2]);
              D->mpi_printf("Volume[0] %g bfac %g\n", SphP[i].Volume, bfac);
            }
          /* convert Gauss-cgs to heavyside - lorentz */
          {
            int kk;
            for(kk = 0; kk < 3; kk++)
              {
                SphP[i].BConserved[kk] /= sqrt(4. * M_PI);
                SphP[i].B[kk] /= sqrt(4. * M_PI);
              }
          }
        }
      else
        {
          SphP[i].BConserved[0] = SphP[i].B[0] * SphP[i].Volume;
          SphP[i].BConserved[1] = SphP[i].B[1] * SphP[i].Volume;
          SphP[i].BConserved[2] = SphP[i].B[2] * SphP[i].Volume;
        }
#else  /* #ifdef MHD_SEEDFIELD */
      SphP[i].BConserved[0] = SphP[i].B[0] * SphP[i].Volume;
      SphP[i].BConserved[1] = SphP[i].B[1] * SphP[i].Volume;
      SphP[i].BConserved[2] = SphP[i].B[2] * SphP[i].Volume;

#endif /* #ifdef MHD_SEEDFIELD #else */
#endif /* #ifdef MHD */

      /* utherm has been loaded from IC file */
      SphP[i].Energy = P[i].getMass() * All.cf_atime * All.cf_atime * SphP[i].Utherm +
                       0.5 * P[i].getMass() * (P[i].Vel[0] * P[i].Vel[0] + P[i].Vel[1] * P[i].Vel[1] + P[i].Vel[2] * P[i].Vel[2]);

#ifdef MHD
      SphP[i].Energy += 0.5 * (SphP[i].B[0] * SphP[i].B[0] + SphP[i].B[1] * SphP[i].B[1] + SphP[i].B[2] * SphP[i].B[2]) *
                        SphP[i].Volume * All.cf_atime;
#endif /* #ifdef MHD */

      for(int j = 0; j < 3; j++)
        SphP[i].VelVertex[j] = P[i].Vel[j];

      mass += P[i].getMass();
    }

#ifdef PASSIVE_SCALARS
  for(int i = 0; i < Tp->NumGas; i++)
    {
      for(int j = 0; j < PASSIVE_SCALARS; j++)
        SphP[i].PConservedScalars[j] = SphP[i].PScalars[j] * P[i].getMass();
    }
#endif /* #ifdef PASSIVE_SCALARS */

#ifdef STARFORMATION
  /* new in GADGET-4: the metallicity is an advected scalar; its conserved variable is needed by the update of the primitive
   * variables below (sim::init() sets both fields again afterwards, in the same way) */
  for(int i = 0; i < Tp->NumGas; i++)
    {
      SphP[i].Metallicity     = P[i].Metallicity;
      SphP[i].MassMetallicity = SphP[i].Metallicity * P[i].getMass();
    }
#endif /* #ifdef STARFORMATION */

  update_primitive_variables();

  update_primitive_variables();

  exchange_primitive_variables();

  calculate_gradients();

  exchange_primitive_variables_and_gradients();

  free_mesh();

  double masstot;
  MPI_Allreduce(&mass, &masstot, 1, MPI_DOUBLE, MPI_SUM, D->Communicator);

  D->mpi_printf("VORONOI: start-up of %lld cells done, total gas mass = %g\n", (long long)Tp->TotNumGas, masstot);
}

#ifdef VORONOI_STATIC_MESH
/*! \brief Constructs the static mesh if it does not exist.
 *
 *  With VORONOI_STATIC_MESH the mesh is kept from one synchronization point to the next. It is constructed at
 *  the first synchronization point of a run, and again after a domain decomposition, which changes the storage
 *  order of the cells (sim::run() frees the mesh before it). The mesh must hold all cells, also when only some
 *  of them are active. Therefore all cells are declared active while it is constructed, as AREPO's run() does
 *  for the mesh that it constructs after a restart.
 */
void voronoi::create_static_mesh(void)
{
  if(Tp->TotNumGas == 0 || MeshExists)
    return;

  particle_data *P = Tp->P;

  int n_hydro_backup   = Tp->TimeBinsHydro.NActiveParticles;
  /* (movable, because they are freed while the mesh, allocated after them, still exists) */
  int *time_bin_hydro  = (int *)Mem.mymalloc_movable(&time_bin_hydro, "time_bin_hydro", Tp->NumGas * sizeof(int));
  int *hydro_particles = (int *)Mem.mymalloc_movable(&hydro_particles, "hydro_particles", n_hydro_backup * sizeof(int));
  for(int j = 0; j < Tp->TimeBinsHydro.NActiveParticles; j++)
    hydro_particles[j] = Tp->TimeBinsHydro.ActiveParticleList[j];

  for(int j = 0; j < Tp->NumGas; j++)
    {
      time_bin_hydro[j] = P[j].getTimeBinHydro();
      P[j].setTimeBinHydro(All.HighestActiveTimeBin);
      Tp->TimeBinsHydro.ActiveParticleList[j] = j;

      /* GADGET-4: the mesh-generating points of a static mesh do not move, so that the drift only updates the time */
      if(P[j].get_Ti_Current() != All.Ti_Current)
        Tp->drift_particle(&P[j], &Tp->SphP[j], All.Ti_Current);
    }
  Tp->TimeBinsHydro.NActiveParticles = Tp->NumGas;

  create_mesh();
  mesh_setup_exchange();

  for(int j = 0; j < Tp->NumGas; j++)
    P[j].setTimeBinHydro(time_bin_hydro[j]);

  Tp->TimeBinsHydro.NActiveParticles = n_hydro_backup;
  for(int j = 0; j < Tp->TimeBinsHydro.NActiveParticles; j++)
    Tp->TimeBinsHydro.ActiveParticleList[j] = hydro_particles[j];

  Mem.myfree_movable(hydro_particles);
  Mem.myfree_movable(time_bin_hydro);
}
#endif

#ifdef STARFORMATION
/*! \brief Takes the cells that star formation has turned into stars out of the connectivity and the list of active cells.
 *
 *  GADGET-4's star formation (cooling_sfr/starformation.cc) only changes the type of a particle that it turns into a star.
 *  For a cell, AREPO in addition removes the connections of the cell (voronoi_remove_connection() in convert_cell_into_star())
 *  and takes it out of the hydrodynamical time bins (timebin_remove_particle() in make_star(), star_formation/starformation.c);
 *  this is done here. The list of active cells is then compacted, because the loops of GADGET-4 over this list, unlike those
 *  of AREPO, do not skip removed entries. The volume of the cell goes to its neighbours when the mesh is built next.
 */
void voronoi::remove_cells_converted_into_stars(void)
{
  TimeBinData *tb = &Tp->TimeBinsHydro;

  int count = 0;

  for(int idx = 0; idx < tb->NActiveParticles; idx++)
    {
      int i = tb->ActiveParticleList[idx];

      if(i < 0)
        continue;

      if(Tp->P[i].getType() != 0)
        {
          if(DC) /* the connectivity does not exist in 1D, nor after a domain decomposition unless VORONOI_REPAIR_CONNECTIVITY
                  * has repaired it there */
            voronoi_remove_connection(i);

          tb->timebin_remove_particle(idx, Tp->P[i].getTimeBinHydro());

          count++;
        }
    }

  if(count > 0)
    {
      int n = 0;

      for(int idx = 0; idx < tb->NActiveParticles; idx++)
        if(tb->ActiveParticleList[idx] >= 0)
          tb->ActiveParticleList[n++] = tb->ActiveParticleList[idx];

      tb->NActiveParticles = n;
    }

  sumup_large_ints(1, &tb->NActiveParticles, &tb->GlobalNActiveParticles, D->Communicator);
}
#endif /* #ifdef STARFORMATION */

#endif /* #ifdef VORONOI */
