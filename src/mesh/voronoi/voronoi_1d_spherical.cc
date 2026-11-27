/*!
 * \copyright   This file is part of the public version of the AREPO code.
 * \copyright   Copyright (C) 2009-2019, Max-Planck Institute for Astrophysics
 * \copyright   Developed by Volker Springel (vspringel@MPA-Garching.MPG.DE) and
 *              contributing authors.
 * \copyright   Arepo is free software: you can redistribute it and/or modify
 *              it under the terms of the GNU General Public License as published by
 *              the Free Software Foundation, either version 3 of the License, or
 *              (at your option) any later version.
 *
 *              Arepo is distributed in the hope that it will be useful,
 *              but WITHOUT ANY WARRANTY; without even the implied warranty of
 *              MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *              GNU General Public License for more details.
 *
 *              A copy of the GNU General Public License is available under
 *              LICENSE as part of this program.  See also
 *              <https://www.gnu.org/licenses/>.
 *
 * \file        src/mesh/voronoi/voronoi_1d_spherical.c
 * \date        05/2018
 * \brief       Routines to build a 1d Voronoi mesh in spherical symmetry
 * \details     Note that some of these routines have the same name as the ones
 *              in voronoi_1d.c and just replace them in case the Config-option
 *              ONEDIMS_SPHERICAL is active. This is also the reason why some of
 *              these functions are empty but nonetheless have to exist in this
 *              file.
 *              contains functions:
 *                void write_voronoi_mesh(tessellation * T, char *fname,
 *                  int writeTask, int lastTask)
 *                void initialize_and_create_first_tetra(tessellation * T)
 *                void compute_circumcircles(tessellation * T)
 *                void set_integers_for_point(tessellation * T, int pp)
 *                int insert_point(tessellation * T, int pp, int ttstart)
 *                int voronoi_ghost_search(tessellation * T)
 *                int count_undecided_tetras(tessellation * T)
 *                int voronoi_ghost_search_alternative(tessellation * T)
 *                void compute_voronoi_faces_and_volumes(void)
 *                void voronoi_1D_order(void)
 *                int voronoi_1D_compare_key(const void *a, const void *b)
 *                void voronoi_1D_reorder_gas(void)
 *
 * \par Port to GADGET-4
 *
 * Ported to GADGET-4 from AREPO (public version, commit 351aa81), file src/mesh/voronoi/voronoi_1d_spherical.c, and
 * gravity_monopole_1d_spherical() from src/gravity/grav_external.c. The functions are members of class voronoi
 * (mesh/mesh.h). Changes:
 * - voronoi_ghost_search_alternative() checks, as the port's voronoi_1d.cc, that the mesh holds all cells in the order of
 *   their positions, and takes the positions from the points of the mesh (AREPO: P[].Pos[0]).
 * - compute_voronoi_faces_and_volumes() also stores half the width of each shell (ShellHalfWidth), which AREPO's
 *   get_cell_radius() computes from the faces of the mesh.
 * - gravity_monopole_1d_spherical() leaves out the gravitational constant, which GADGET-4's gravity driver multiplies in
 *   afterwards (sim::gravity_comoving_factors()), and takes the positions from the integer coordinates.
 * - voronoi_1D_order() is the one of voronoi_1d.cc (AREPO has the same function in both files).
 * - Left out: write_voronoi_mesh().
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 21.05.2018 Prepared file for public release -- Rainer Weinberger
 */

#include "gadgetconfig.h"

#if defined(VORONOI) && defined(ONEDIMS) && defined(ONEDIMS_SPHERICAL)

#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../../data/allvars.h"
#include "../../data/dtypes.h"
#include "../../data/mymalloc.h"
#include "../../data/simparticles.h"
#include "../../domain/domain.h"
#include "../../logs/logs.h"
#include "../../mesh/mesh.h"
#include "../../system/system.h"

/*! \brief Initialises spherical 1d tesslation and create all-enclosing
 *         segment.
 *
 *  \param[out] T Pointer to tessllation structure which is set and its arrays
 *              are allocated in this routine.
 *
 *  \return void
 */
void voronoi::initialize_and_create_first_tetra(tessellation *T)
{
  if(D->NTask > 1)
    Terminate("1D code works only for 1 CPU\n");

  T->MaxNdp = Tp->NumGas + 4;
  T->MaxNdt = 4 + T->MaxNdp * 2;
  T->MaxNvf = T->MaxNdt;

  if(Tp->NumGas == 0)
    Terminate("NumGas=%d on Task=%d, but need at least one particle!\n", Tp->NumGas, D->ThisTask);

  T->Ndp = 0;
  T->Nvf = 0;
  T->Ndt = 0;

  T->VF = (face *)Mem.mymalloc_movable(&T->VF, "VF", T->MaxNvf * sizeof(face));

  T->DP = (point *)Mem.mymalloc_movable(&T->DP, "DP", (T->MaxNdp + 5) * sizeof(point));
  T->DP += 5;

  T->DT = (tetra *)Mem.mymalloc_movable(&T->DT, "DT", T->MaxNdt * sizeof(tetra));
}

/*! \brief Computes circumcircles in 1d spherical coordinates.
 *
 *  Not necessary in 1d spherical. However, this function has to exist for
 *  the 1d spherical code to work.
 *
 *  \param[in] T Pointer to tessllation structure.
 *
 *  \return void
 */
void voronoi::compute_circumcircles(tessellation *T) {}

/*! \brief Empty funciton in 1d spherical case.
 *
 *  Not necessary in 1d spherical. However, this function has to exist for
 *  the 1d spherical code to work.
 *
 *  \return void
 */
void voronoi::set_integers_for_point(tessellation *T, int pp) {}

/*! \brief Empty funciton in 1d spherical case.
 *
 *  Not necessary in 1d spherical. However, this function has to exist for
 *  the 1d spherical code to work.
 *
 *  \return 0
 */
int voronoi::insert_point(tessellation *T, int pp, int ttstart) { return 0; }

/*! \brief Wrapper routine to search for ghost cells for boundary cells.
 *
 *  \param[out] T Pointer to tessellation.
 *
 *  \return 0
 */
int voronoi::voronoi_ghost_search(tessellation *T) { return voronoi_ghost_search_alternative(T); }

/*! \brief Empty funciton in 1d spherical case.
 *
 *  Not necessary in 1d spherical. However, this function has to exist for
 *  the 1d spherical code to work.
 *
 *  \return 0
 */
int voronoi::count_undecided_tetras(tessellation *T) { return 0; }

/*! \brief Searches for ghost cells in 1d spherical Voronoi mesh.
 *
 *  Sets the mirror points of the innermost cell at CoreRadius and of the outermost cell at the outer boundary (BoxSize).
 *  This routine assumes a radially ordered cell array.
 *
 *  \param[out] T pointer to tessellation.
 *
 *  \return 0
 */
int voronoi::voronoi_ghost_search_alternative(tessellation *T)
{
  particle_data *P = Tp->P;

  point *DP = T->DP;

  /* GADGET-4: the 1D mesh consists of all cells in the order of their positions, and DP[i] is cell i (see voronoi_1d.cc) */
  if(T->Ndp != Tp->NumGas)
    Terminate("The 1D mesh needs all cells to be active (Ndp=%d, NumGas=%d): use FORCE_EQUAL_TIMESTEPS", T->Ndp, Tp->NumGas);

  for(int i = 0; i < Tp->NumGas; i++)
    {
      if(DP[i].index != i)
        Terminate("1D mesh: point %d belongs to cell %d", i, DP[i].index);

      if(i > 0 && DP[i].x < DP[i - 1].x)
        Terminate("1D mesh: cells %d and %d are not ordered by radius (%g, %g)", i - 1, i, DP[i - 1].x, DP[i].x);
    }

  /* reflective inner boundaries */
  DP[-1].x     = 2. * All.CoreRadius - DP[0].x;
  DP[-1].y     = 0;
  DP[-1].z     = 0;
  DP[-1].task  = D->ThisTask;
  DP[-1].ID    = P[0].ID.get();
  DP[-1].index = Tp->NumGas; /* this is a mirrored local point */

  /* outflow outer boundaries */
  DP[Tp->NumGas].x     = boxSize_X + (boxSize_X - DP[Tp->NumGas - 1].x);
  DP[Tp->NumGas].y     = 0;
  DP[Tp->NumGas].z     = 0;
  DP[Tp->NumGas].task  = D->ThisTask;
  DP[Tp->NumGas].ID    = P[Tp->NumGas - 1].ID.get();
  DP[Tp->NumGas].index = Tp->NumGas - 1 + Tp->NumGas; /* this is a mirrored local point */

  return 0;
}

/*! \brief Compute faces and volume of cells in 1d spherical Voronoi mesh.
 *
 *  Also computes the center of mass.
 *
 *  \return void
 */
void voronoi::compute_voronoi_faces_and_volumes(void)
{
  sph_particle_data *SphP = Tp->SphP;

  int i;

  tessellation *T = &Mesh;

  T->Nvf    = 0;
  point *DP = T->DP;
  face *VF  = T->VF;

  for(i = -1; i < Tp->NumGas; i++)
    {
      VF[T->Nvf].p1 = i;
      VF[T->Nvf].p2 = i + 1;

      VF[T->Nvf].cx   = 0.5 * (DP[i].x + DP[i + 1].x);
      VF[T->Nvf].cy   = 0;
      VF[T->Nvf].cz   = 0;
      VF[T->Nvf].area = 4. * M_PI * VF[T->Nvf].cx * VF[T->Nvf].cx;

      T->Nvf++;
    }

  for(i = 0; i < Tp->NumGas; i++)
    {
      SphP[i].Volume    = 4.0 / 3.0 * M_PI * (VF[i + 1].cx * VF[i + 1].cx * VF[i + 1].cx - VF[i].cx * VF[i].cx * VF[i].cx);
      SphP[i].Center[0] = 0.5 * (VF[i + 1].cx + VF[i].cx);
      SphP[i].Center[1] = 0;
      SphP[i].Center[2] = 0;

      SphP[i].SurfaceArea = VF[i].area + VF[i + 1].area;
      SphP[i].ActiveArea  = SphP[i].SurfaceArea;

      /* GADGET-4: the "radius" of the cell (AREPO: get_cell_radius()) */
      SphP[i].ShellHalfWidth = 0.5 * (VF[i + 1].cx - VF[i].cx);
    }
}

/*! \brief One-dimensional gravity in the spherically symmetric case.
 *
 *  (AREPO: gravity/grav_external.c.) GADGET-4: the accelerations and potentials are computed without the gravitational
 *  constant, which sim::gravity_comoving_factors() multiplies in, as for the tree.
 *
 *  \return void
 */
void voronoi::gravity_monopole_1d_spherical(void)
{
  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  D->mpi_printf("Doing 1D gravity...\n");

  int i;
  double msum = All.CoreMass;

  for(i = 0; i < Tp->NumGas; i++)
    {
      double r0;
      if(i > 0)
        {
          double pos_i[3], pos_im1[3];
          Tp->intpos_to_pos(P[i].IntPos, pos_i);
          Tp->intpos_to_pos(P[i - 1].IntPos, pos_im1);
          r0 = 0.5 * (pos_i[0] + pos_im1[0]);
        }
      else
        r0 = All.CoreRadius;
      double dm  = 4. / 3. * M_PI * (SphP[i].Center[0] * SphP[i].Center[0] * SphP[i].Center[0] - r0 * r0 * r0) * SphP[i].Density;
      double rad = SphP[i].Center[0];

      P[i].GravAccel[0] = -(msum + dm) / (rad * rad);

#ifdef EVALPOTENTIAL
      P[i].Potential = -(msum + dm) / rad;
#endif /* #ifdef EVALPOTENTIAL */

      msum += P[i].getMass();

      P[i].GravAccel[1] = 0;
      P[i].GravAccel[2] = 0;
    }

  D->mpi_printf("... 1D gravity done.\n");
}

#endif /* #if defined(VORONOI) && defined(ONEDIMS) && defined(ONEDIMS_SPHERICAL) */
