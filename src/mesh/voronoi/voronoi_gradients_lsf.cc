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
 * \file        src/mesh/voronoi/voronoi_gradients.c
 * \date        05/2018
 * \brief       Least square fit gradient calculation.
 * \details     Described in Pakmor et al (2016).
 *              contains functions:
 *                static void inline add_row(double X[NUMDIMS][NUMDIMS],
 *                  double y[NUMDIMS], int source_row, double fac,
 *                  int target_row)
 *                static void solve_matrix_problem(double X[NUMDIMS][NUMDIMS],
 *                  double y[NUMDIMS], double grad[NUMDIMS])
 *                void calculate_gradients(void)
 *                void compute_divergences()
 *                  double Value, int type, unsigned int *image_flags)
 *                void limit_gradients(void)
 *                void limit_vel_gradient(double *d, MySingle * grad_vx,
 *                  MySingle * grad_vy, MySingle * grad_vz, double csnd)
 *                void limit_gradient(double *d, double phi, double min_phi,
 *                  double max_phi, MySingle * dphi)
 *                double boundaryX(double dx)
 *                double boundaryY(double dx)
 *                double boundaryZ(double dx)
 *
 * \par Port to GADGET-4
 *
 * Ported to GADGET-4 from AREPO (public version, commit 351aa81), file src/mesh/voronoi/voronoi_gradients_lsf.c.
 * The functions are members of class voronoi (mesh/mesh.h). Positions of mesh-generating points are
 * converted from GADGET-4's integer coordinates. Left out: the reflective boundaries and the branches of
 * AREPO's DOUBLE_STENCIL option. (The gradients of the passive scalars need no code of their own here:
 * they are entries of the gradient table, hydro/gradients.cc.) The branches of MHD are ported (M11b).
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 23.05.2018 Prepared file for public release -- Rainer Weinberger
 */

#include "gadgetconfig.h"

#if defined(VORONOI) && !defined(ONEDIMS)

#include <gsl/gsl_linalg.h>
#include <gsl/gsl_math.h>
#include <math.h>
#include <mpi.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <algorithm>

#include "../../data/allvars.h"
#include "../../data/dtypes.h"
#include "../../data/mymalloc.h"
#include "../../data/simparticles.h"
#include "../../domain/domain.h"
#include "../../logs/logs.h"
#include "../../logs/timer.h"
#include "../../mesh/mesh.h"
#include "../../mpi_utils/mpi_utils.h"
#include "../../sort/cxxsort.h"
#include "../../system/system.h"
#include "../../time_integration/driftfac.h"

static double *minvalues, *maxvalues;

/*! \brief Adds row to another one in matrix equation.
 *
 *  Auxiliary routine to solve_matrix_problem.
 *
 *  \param[in, out] X Matrix.
 *  \param[in, out] y Vector.
 *  \param[in] source_row Index of row that should be added.
 *  \param[in] fac Factor by which row is multiplied before adding.
 *  \param[in] target_row Index of row to which to add source row.
 *
 *  \return void
 */
static void add_row(double X[NUMDIMS][NUMDIMS], double y[NUMDIMS], int source_row, double fac, int target_row)
{
  y[target_row] += fac * y[source_row];

  for(int i = 0; i < NUMDIMS; i++)
    {
      X[target_row][i] += fac * X[source_row][i];
    }
}

/*! \brief Solve a matrix problem X*grad = y.
 *
 *   Note that we know here that X is symmetric, and that we can pivot on the
 *   diagonal elements.
 *
 *  \param[in, out] x Matrix.
 *  \param[in, out] y Vector.
 *  \param[out] grad Gradient.
 *
 */
static void solve_matrix_problem(double X[NUMDIMS][NUMDIMS], double y[NUMDIMS], double grad[NUMDIMS])
{
#ifdef TWODIMS /* AREPO: NUMDIMS == 2 */
  int perm[NUMDIMS];

  if(fabs(X[0][0]) > fabs(X[1][1]))
    {
      perm[0] = 0;
      perm[1] = 1;
    }
  else
    {
      perm[0] = 1;
      perm[1] = 0;
    }

  add_row(X, y, perm[0], -X[perm[1]][perm[0]] / X[perm[0]][perm[0]], perm[1]);

  grad[perm[1]] = y[perm[1]] / X[perm[1]][perm[1]];
  grad[perm[0]] = (y[perm[0]] - X[perm[0]][perm[1]] * grad[perm[1]]) / X[perm[0]][perm[0]];

#else /* #ifdef TWODIMS */

  int perm[NUMDIMS];

  if(fabs(X[2][2]) > fabs(X[1][1]) && fabs(X[2][2]) > fabs(X[0][0]))
    {
      perm[0] = 2;
      perm[1] = 0;
      perm[2] = 1;
    }
  else if(fabs(X[1][1]) > fabs(X[0][0]))
    {
      perm[0] = 1;
      perm[1] = 0;
      perm[2] = 2;
    }
  else
    {
      perm[0] = 0;
      perm[1] = 1;
      perm[2] = 2;
    }

  add_row(X, y, perm[0], -X[perm[1]][perm[0]] / X[perm[0]][perm[0]], perm[1]);
  add_row(X, y, perm[0], -X[perm[2]][perm[0]] / X[perm[0]][perm[0]], perm[2]);

  if(fabs(X[perm[1]][perm[1]]) < fabs(X[perm[2]][perm[2]]))
    {
      int p   = perm[1];
      perm[1] = perm[2];
      perm[2] = p;
    }

  add_row(X, y, perm[1], -X[perm[2]][perm[1]] / X[perm[1]][perm[1]], perm[2]);

  grad[perm[2]] = y[perm[2]] / X[perm[2]][perm[2]];
  grad[perm[1]] = (y[perm[1]] - X[perm[1]][perm[2]] * grad[perm[2]]) / X[perm[1]][perm[1]];
  grad[perm[0]] = (y[perm[0]] - X[perm[0]][perm[1]] * grad[perm[1]] - X[perm[0]][perm[2]] * grad[perm[2]]) / X[perm[0]][perm[0]];

#endif /* #ifdef TWODIMS #else */
}

/*! \brief Loop through all active cells and calculate gradients.
 *
 *  \return void
 */
void voronoi::calculate_gradients(void)
{
  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  TIMER_START(CPU_GRADIENTS);

  D->mpi_printf("VORONOI: Calculating Gradients...\n");

  minvalues = (double *)Mem.mymalloc("gradmin", Tp->NumGas * N_Grad * sizeof(double));
  maxvalues = (double *)Mem.mymalloc("gradmax", Tp->NumGas * N_Grad * sizeof(double));

  struct matrix_vec_data
  {
    double X[NUMDIMS][NUMDIMS]; /* input matrix */
    double y[NUMDIMS];          /* input vector */
    double grad[NUMDIMS];       /* output */
  } * mdata;

  mdata = (struct matrix_vec_data *)Mem.mymalloc("mdata", N_Grad * sizeof(struct matrix_vec_data));

  double *Value = (double *)Mem.mymalloc("Value", N_Grad * sizeof(double));

  for(int idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      int i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;

      for(int k = 0; k < N_Grad; k++)
        {
          minvalues[i * N_Grad + k] = +MAX_REAL_NUMBER;
          maxvalues[i * N_Grad + k] = -MAX_REAL_NUMBER;

          if((grad_elements[k].type == GRADIENT_TYPE_VELX) || (grad_elements[k].type == GRADIENT_TYPE_VELY) ||
             (grad_elements[k].type == GRADIENT_TYPE_VELZ))
            {
              Value[k] = *(MyFloat *)(((char *)(&P[i])) + grad_elements[k].offset) / All.cf_atime;
            }
          else
            Value[k] = *(MyFloat *)(((char *)(&SphP[i])) + grad_elements[k].offset);
        }

      MyDouble *Center = SphP[i].Center;

      /* reset matrix and vector to 0 */
      memset(mdata, 0, N_Grad * sizeof(struct matrix_vec_data));

      int q = SphP[i].first_connection;

      while(q >= 0)
        {
          int dp       = DC[q].dp_index;
          int vf       = DC[q].vf_index;
          int particle = Mesh.DP[dp].index;

          if(particle < 0)
            {
              /* cell has been removed */
              q = DC[q].next;
              continue;
            }

          if(Mesh.VF[vf].area > 1e-10 * SphP[i].SurfaceArea)
            {
              MyDouble *CenterOther, Mirror[3];

              if(particle >= Tp->NumGas && Mesh.DP[dp].task == D->ThisTask)
                particle -= Tp->NumGas;

              if(Mesh.DP[dp].task == D->ThisTask)
                {
#ifndef VORONOI_STATIC_MESH
                  if(P[particle].get_Ti_Current() != All.Ti_Current)
                    Terminate("surprise! we don't expect this here anymore");
#endif /* #ifndef VORONOI_STATIC_MESH */

                  if(P[particle].ID.get() == P[i].ID.get())
                    {
                      /* mirrored cell, we have to mirror the Center */

                      /* calculate normal vector of the interface */
                      double pos[3];
                      Tp->intpos_to_pos(P[i].IntPos, pos);

                      double nx = Mesh.DP[dp].x - pos[0];
                      double ny = Mesh.DP[dp].y - pos[1];
                      double nz = Mesh.DP[dp].z - pos[2];

                      /* perpendicular on the surface */
                      double nn = sqrt(nx * nx + ny * ny + nz * nz);
                      nx /= nn;
                      ny /= nn;
                      nz /= nn;
                      double fx = (Center[0] - Mesh.VF[vf].cx);
                      double fy = (Center[1] - Mesh.VF[vf].cy);
                      double fz = (Center[2] - Mesh.VF[vf].cz);
                      double ff = (fx * nx + fy * ny + fz * nz);

                      double px = Center[0] - ff * nx;
                      double py = Center[1] - ff * ny;
                      double pz = Center[2] - ff * nz;

                      Mirror[0]   = 2. * px - Center[0];
                      Mirror[1]   = 2. * py - Center[1];
                      Mirror[2]   = 2. * pz - Center[2];
                      CenterOther = Mirror;
                    }
                  else
                    CenterOther = SphP[particle].Center;
                }
              else
                CenterOther = PrimExch[particle].Center;

              double norm[3];
              norm[0] = boundaryX(CenterOther[0] - Center[0]);
              norm[1] = boundaryY(CenterOther[1] - Center[1]);
              norm[2] = boundaryZ(CenterOther[2] - Center[2]);

              double dist    = sqrt(norm[0] * norm[0] + norm[1] * norm[1] + norm[2] * norm[2]);
              double distinv = 1.0 / dist;
              norm[0] *= distinv;
              norm[1] *= distinv;
              norm[2] *= distinv;

              double weight = Mesh.VF[vf].area;

              for(int k = 0; k < N_Grad; k++)
                {
                  double ValueOther;

                  if(Mesh.DP[dp].task == D->ThisTask)
                    {
                      if((grad_elements[k].type == GRADIENT_TYPE_VELX) || (grad_elements[k].type == GRADIENT_TYPE_VELY) ||
                         (grad_elements[k].type == GRADIENT_TYPE_VELZ))
                        {
                          ValueOther = *(MyFloat *)(((char *)(&P[particle])) + grad_elements[k].offset);
                        }
                      else
                        ValueOther = *(MyFloat *)(((char *)(&SphP[particle])) + grad_elements[k].offset);
                    }
                  else
                    {
                      ValueOther = *(MyFloat *)(((char *)(&PrimExch[particle])) + grad_elements[k].offset_exch);
                    }

                  if((grad_elements[k].type == GRADIENT_TYPE_VELX) || (grad_elements[k].type == GRADIENT_TYPE_VELY) ||
                     (grad_elements[k].type == GRADIENT_TYPE_VELZ))
                    {
                      ValueOther /= All.cf_atime;

                      if(grad_elements[k].type == GRADIENT_TYPE_VELX)
                        ValueOther += norm[0] * dist * All.cf_atime * All.cf_H;
                      else if(grad_elements[k].type == GRADIENT_TYPE_VELY)
                        ValueOther += norm[1] * dist * All.cf_atime * All.cf_H;
                      else if(grad_elements[k].type == GRADIENT_TYPE_VELZ)
                        ValueOther += norm[2] * dist * All.cf_atime * All.cf_H;
                    }

                  double fac = weight * (ValueOther - Value[k]) / dist;

                  for(int ia = 0; ia < NUMDIMS; ia++)
                    {
                      mdata[k].y[ia] += fac * norm[ia];

                      for(int ib = 0; ib < NUMDIMS; ib++)
                        mdata[k].X[ia][ib] += weight * norm[ia] * norm[ib];
                    }

                  if(ValueOther < minvalues[i * N_Grad + k])
                    minvalues[i * N_Grad + k] = ValueOther;

                  if(ValueOther > maxvalues[i * N_Grad + k])
                    maxvalues[i * N_Grad + k] = ValueOther;
                }
            }

          if(q == SphP[i].last_connection)
            break;

          q = DC[q].next;
        }

      for(int k = 0; k < N_Grad; k++)
        {
          solve_matrix_problem(mdata[k].X, mdata[k].y, mdata[k].grad);

          MySingle *data = (MySingle *)(((char *)(&(SphP[i].Grad))) + grad_elements[k].offset_grad);
          for(int j = 0; j < NUMDIMS; j++)
            data[j] = mdata[k].grad[j];
          for(int j = NUMDIMS; j < 3; j++)
            data[j] = 0.;

        }
    }

  Mem.myfree(Value);
  Mem.myfree(mdata);

#ifdef MHD
  for(int idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      int i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;

      SphP[i].CurlB[0] = SphP[i].Grad.dB[2][1] - SphP[i].Grad.dB[1][2];
      SphP[i].CurlB[1] = SphP[i].Grad.dB[0][2] - SphP[i].Grad.dB[2][0];
      SphP[i].CurlB[2] = SphP[i].Grad.dB[1][0] - SphP[i].Grad.dB[0][1];
    }
#endif /* #ifdef MHD */

  limit_gradients();

#if defined(REGULARIZE_MESH_CM_DRIFT_USE_SOUNDSPEED) || defined(OUTPUT_CURLVEL)
  /* compute magnitude of curl (GADGET-4: also for OUTPUT_CURLVEL, where AREPO computes it when it writes the snapshot) */
  for(int idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      int i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;
      double curlx = SphP[i].Grad.dvel[2][1] - SphP[i].Grad.dvel[1][2];
      double curly = SphP[i].Grad.dvel[0][2] - SphP[i].Grad.dvel[2][0];
      double curlz = SphP[i].Grad.dvel[1][0] - SphP[i].Grad.dvel[0][1];

      SphP[i].CurlVel = sqrt(curlx * curlx + curly * curly + curlz * curlz);
    }
#endif /* #if defined(REGULARIZE_MESH_CM_DRIFT_USE_SOUNDSPEED) || defined(OUTPUT_CURLVEL) */

  Mem.myfree(maxvalues);
  Mem.myfree(minvalues);

#if defined(OUTPUT_DIVVEL) || defined(MHD)
  compute_divergences();
#endif /* #if defined(OUTPUT_DIVVEL) || defined(MHD) */

  TIMER_STOP(CPU_GRADIENTS);
}

#if defined(OUTPUT_DIVVEL) || defined(MHD)
/*! \brief Computes divergences applying the Gauss' law.
 *
 *  Loops through all active cells and computes the fluxes through all
 *  its interfaces.
 *
 *  \return 0
 */
void voronoi::compute_divergences()
{
  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  D->mpi_printf("VORONOI: Computing divergences... \n");

  exchange_primitive_variables_and_gradients();

  for(int idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      int i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;

#if defined(OUTPUT_DIVVEL)
      SphP[i].DivVel = 0;
#endif /* #if defined(OUTPUT_DIVVEL) */
#ifdef MHD
      SphP[i].DivB = 0;
#endif /* #ifdef MHD */

      MyDouble *CenterOther, Mirror[3];
#if defined(OUTPUT_DIVVEL)
      MyFloat *VelOther;
#endif /* #if defined(OUTPUT_DIVVEL) */
#ifdef MHD
      MyFloat *BOther, B[3];
      struct grad_data *GradOther;
#endif /* #ifdef MHD */

      int q = SphP[i].first_connection;
      while(q >= 0)
        {
          int dp       = DC[q].dp_index;
          int vf       = DC[q].vf_index;
          int particle = Mesh.DP[dp].index;

          if(particle < 0)
            {
              /* cell has been removed */
              q = DC[q].next;
              continue;
            }

          if(Mesh.VF[vf].area > 1e-10 * SphP[i].SurfaceArea)
            {
#ifdef MHD
              double dx = boundaryX(Mesh.VF[vf].cx - SphP[i].Center[0]);
              double dy = boundaryY(Mesh.VF[vf].cy - SphP[i].Center[1]);
              double dz = boundaryZ(Mesh.VF[vf].cz - SphP[i].Center[2]);

              for(int j = 0; j < 3; j++)
                B[j] = SphP[i].B[j] + SphP[i].Grad.dB[j][0] * dx + SphP[i].Grad.dB[j][1] * dy + SphP[i].Grad.dB[j][2] * dz;
#endif /* #ifdef MHD */

              if(particle >= Tp->NumGas && Mesh.DP[dp].task == D->ThisTask)
                particle -= Tp->NumGas;

              if(Mesh.DP[dp].task == D->ThisTask)
                {
                  if(P[particle].ID.get() == P[i].ID.get())
                    {
                      /* mirrored cell, we have to mirror the Center */
                      /* calculate normal vector of the interface */
                      double pos[3];
                      Tp->intpos_to_pos(P[i].IntPos, pos);

                      double nx = Mesh.DP[dp].x - pos[0];
                      double ny = Mesh.DP[dp].y - pos[1];
                      double nz = Mesh.DP[dp].z - pos[2];
                      /* perpendicular on the surface */
                      double nn = sqrt(nx * nx + ny * ny + nz * nz);
                      nx /= nn;
                      ny /= nn;
                      nz /= nn;
                      double fx   = (SphP[i].Center[0] - Mesh.VF[vf].cx);
                      double fy   = (SphP[i].Center[1] - Mesh.VF[vf].cy);
                      double fz   = (SphP[i].Center[2] - Mesh.VF[vf].cz);
                      double ff   = (fx * nx + fy * ny + fz * nz);
                      double px   = SphP[i].Center[0] - ff * nx;
                      double py   = SphP[i].Center[1] - ff * ny;
                      double pz   = SphP[i].Center[2] - ff * nz;
                      Mirror[0]   = 2. * px - SphP[i].Center[0];
                      Mirror[1]   = 2. * py - SphP[i].Center[1];
                      Mirror[2]   = 2. * pz - SphP[i].Center[2];
                      CenterOther = Mirror;
                    }
                  else
                    CenterOther = SphP[particle].Center;

#if defined(OUTPUT_DIVVEL)
                  VelOther = P[particle].Vel;
#endif /* #if defined(OUTPUT_DIVVEL) */
#ifdef MHD
                  GradOther = &SphP[particle].Grad;
                  BOther    = SphP[particle].B;
#endif /* #ifdef MHD */
                }
              else
                {
                  CenterOther = PrimExch[particle].Center;
#if defined(OUTPUT_DIVVEL)
                  VelOther = PrimExch[particle].VelGas;
#endif /* #if defined(OUTPUT_DIVVEL) */
#ifdef MHD
                  GradOther = &GradExch[particle];
                  BOther    = PrimExch[particle].B;
#endif /* #ifdef MHD */
                }

#ifdef MHD
              dx = boundaryX(Mesh.VF[vf].cx - CenterOther[0]);
              dy = boundaryY(Mesh.VF[vf].cy - CenterOther[1]);
              dz = boundaryZ(Mesh.VF[vf].cz - CenterOther[2]);

              for(int j = 0; j < 3; j++)
                B[j] = 0.5 * (B[j] + BOther[j] + GradOther->dB[j][0] * dx + GradOther->dB[j][1] * dy + GradOther->dB[j][2] * dz);
#endif /* #ifdef MHD */

              double norm[3];
              norm[0] = boundaryX(CenterOther[0] - SphP[i].Center[0]);
              norm[1] = boundaryY(CenterOther[1] - SphP[i].Center[1]);
              norm[2] = boundaryZ(CenterOther[2] - SphP[i].Center[2]);

              double dist = sqrt(norm[0] * norm[0] + norm[1] * norm[1] + norm[2] * norm[2]);
              norm[0] /= dist;
              norm[1] /= dist;
              norm[2] /= dist;

#if defined(OUTPUT_DIVVEL)
              double Vel[3];
              for(int j = 0; j < 3; j++)
                Vel[j] = 0.5 * (P[i].Vel[j] + VelOther[j]);
              double nVel = Vel[0] * norm[0] + Vel[1] * norm[1] + Vel[2] * norm[2];
              SphP[i].DivVel += Mesh.VF[vf].area * nVel;
#endif /* #if defined(OUTPUT_DIVVEL) */
#ifdef MHD
              double nB = B[0] * norm[0] + B[1] * norm[1] + B[2] * norm[2];
              SphP[i].DivB += Mesh.VF[vf].area * nB;
#endif /* #ifdef MHD */
            }

          if(q == SphP[i].last_connection)
            break;

          q = DC[q].next;
        }

#if defined(OUTPUT_DIVVEL)
      SphP[i].DivVel /= SphP[i].Volume;
#endif /* #if defined(OUTPUT_DIVVEL) */
#ifdef MHD
      SphP[i].DivB /= SphP[i].Volume;
#endif /* #ifdef MHD */
    }
}
#endif /* #if defined(OUTPUT_DIVVEL) || defined(MHD) */

/*! \brief Loops through mesh and limits associated gradients.
 *
 *  \return void
 */
void voronoi::limit_gradients(void)
{
  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  D->mpi_printf("VORONOI: Limiting gradients...\n");

  point *DP = Mesh.DP;
  face *VF  = Mesh.VF;

  for(int i = 0; i < Mesh.Nvf; i++)
    {
      if(DP[VF[i].p1].index < 0 || DP[VF[i].p2].index < 0)
        continue;
      for(int j = 0; j < 2; j++)
        {
          point *p;
          if(j == 0)
            {
              p = &DP[VF[i].p1];
            }
          else
            {
              p = &DP[VF[i].p2];
            }

          if(p->task == D->ThisTask && p->index >= 0 && p->index < Tp->NumGas)
            {
              int q = p->index;
              if(Tp->TimeBinSynchronized[P[q].getTimeBinHydro()])
                {
                  double d[3];
                  d[0] = VF[i].cx - SphP[q].Center[0];
                  d[1] = VF[i].cy - SphP[q].Center[1];
                  d[2] = VF[i].cz - SphP[q].Center[2];
                  d[0] = nearest_x(d[0]);
                  d[1] = nearest_y(d[1]);
                  d[2] = nearest_z(d[2]);
                  double value;
                  MySingle *data;
                  if(VF[i].area > 1.0e-10 * SphP[q].SurfaceArea)
                    {
                      for(int k = 0; k < N_Grad; k++)
                        {
                          if((grad_elements[k].type == GRADIENT_TYPE_VELX) || (grad_elements[k].type == GRADIENT_TYPE_VELY) ||
                             (grad_elements[k].type == GRADIENT_TYPE_VELZ))
                            {
                              value = *(MyFloat *)(((char *)(&P[q])) + grad_elements[k].offset);
                              value /= All.cf_atime;
                            }
                          else
                            value = *(MyFloat *)(((char *)(&SphP[q])) + grad_elements[k].offset);

                          data = (MySingle *)(((char *)(&(SphP[q].Grad))) + grad_elements[k].offset_grad);

                          if(grad_elements[k].type != GRADIENT_TYPE_RTF)
                            limit_gradient(d, value, minvalues[q * N_Grad + k], maxvalues[q * N_Grad + k], data);
                        }
                    }
                }
            }
        }
    }

  for(int i = 0; i < Mesh.Nvf; i++)
    {
      if(DP[VF[i].p1].index < 0 || DP[VF[i].p2].index < 0)
        continue;
      for(int j = 0; j < 2; j++)
        {
          point *p;

          if(j == 0)
            {
              p = &DP[VF[i].p1];
            }
          else
            {
              p = &DP[VF[i].p2];
            }

          if(p->task == D->ThisTask && p->index >= 0 && p->index < Tp->NumGas)
            {
              int q = p->index;
              if(Tp->TimeBinSynchronized[P[q].getTimeBinHydro()])
                {
                  double d[3];
                  d[0] = VF[i].cx - SphP[q].Center[0];
                  d[1] = VF[i].cy - SphP[q].Center[1];
                  d[2] = VF[i].cz - SphP[q].Center[2];
                  d[0] = nearest_x(d[0]);
                  d[1] = nearest_y(d[1]);
                  d[2] = nearest_z(d[2]);

                  if(VF[i].area > 1.0e-10 * SphP[q].SurfaceArea)
                    {
                      /* let's now limit the overall size of the velocity gradient */
                      MySingle *grad_vx = (MySingle *)(((char *)(&(SphP[q].Grad))) + GVelx->offset_grad);
                      MySingle *grad_vy = (MySingle *)(((char *)(&(SphP[q].Grad))) + GVely->offset_grad);
                      MySingle *grad_vz = (MySingle *)(((char *)(&(SphP[q].Grad))) + GVelz->offset_grad);
                      limit_vel_gradient(d, grad_vx, grad_vy, grad_vz, get_sound_speed(q));
                    }
                }
            }
        }
    }
}

/*! \brief Limits velocity gradient.
 *
 *  Limit velocity change to the sound speed.
 *
 *  \param[in] d Direction vector.
 *  \param[in, out] grad_vx X-velocity gradient.
 *  \param[in, out] grad_vy Y-velocity gradient.
 *  \param[in, out] grad_vz Z-velocity gradient.
 *  \param[in] csnd sound speed.
 *
 *  \return void
 */
void voronoi::limit_vel_gradient(double *d, MySingle *grad_vx, MySingle *grad_vy, MySingle *grad_vz, double csnd)
{
#define VEL_GRADIENT_LIMIT_FAC 1.0
  if(All.ComovingIntegrationOn)
    {
      grad_vx[0] -= All.cf_atime * All.cf_H;
      grad_vy[1] -= All.cf_atime * All.cf_H;
      grad_vz[2] -= All.cf_atime * All.cf_H;
    }

  double dvx = fabs(grad_vx[0] * d[0] + grad_vx[1] * d[1] + grad_vx[2] * d[2]);
  double dvy = fabs(grad_vy[0] * d[0] + grad_vy[1] * d[1] + grad_vy[2] * d[2]);
  double dvz = fabs(grad_vz[0] * d[0] + grad_vz[1] * d[1] + grad_vz[2] * d[2]);
  if(dvx > VEL_GRADIENT_LIMIT_FAC * csnd)
    {
      double fac = VEL_GRADIENT_LIMIT_FAC * csnd / dvx;
      for(int i = 0; i < 3; i++)
        {
          grad_vx[i] *= fac;
        }
    }

  if(dvy > VEL_GRADIENT_LIMIT_FAC * csnd)
    {
      double fac = VEL_GRADIENT_LIMIT_FAC * csnd / dvy;
      for(int i = 0; i < 3; i++)
        {
          grad_vy[i] *= fac;
        }
    }
  if(dvz > VEL_GRADIENT_LIMIT_FAC * csnd)
    {
      double fac = VEL_GRADIENT_LIMIT_FAC * csnd / dvz;
      for(int i = 0; i < 3; i++)
        {
          grad_vz[i] *= fac;
        }
    }

  if(All.ComovingIntegrationOn)
    {
      grad_vx[0] += All.cf_atime * All.cf_H;
      grad_vy[1] += All.cf_atime * All.cf_H;
      grad_vz[2] += All.cf_atime * All.cf_H;
    }
}

/*! \brief Limits gradients.
 *
 *  Slope limiter.
 *
 *  \param[in] d Direction vector.
 *  \param[in] phi Value.
 *  \param[in] min_phi Lower bound for value+gradient*dx.
 *  \param[in] max_phi Upper bound for value+gradient*dx.
 *  \param[in, out] dphi Gradient.
 *
 *  \return void
 */
void voronoi::limit_gradient(double *d, double phi, double min_phi, double max_phi, MySingle *dphi)
{
  double dp = dphi[0] * d[0] + dphi[1] * d[1] + dphi[2] * d[2];

  if(dp > 0)
    {
      if(phi + dp > max_phi)
        {
          double fac;

          if(max_phi > phi)
            fac = (max_phi - phi) / dp;
          else
            fac = 0;
          if(fac < 0 || fac > 1)
            Terminate("fac=%g\ndp=%g max_phi=%g phi=%g", fac, dp, max_phi, phi);
          dphi[0] *= fac;
          dphi[1] *= fac;
          dphi[2] *= fac;
        }
    }
  else if(dp < 0)
    {
      if(phi + dp < min_phi)
        {
          double fac;

          if(min_phi < phi)
            fac = (min_phi - phi) / dp;
          else
            fac = 0;
          if(fac < 0 || fac > 1)
            Terminate("fac=%g\ndp=%g max_phi=%g phi=%g", fac, dp, max_phi, phi);
          dphi[0] *= fac;
          dphi[1] *= fac;
          dphi[2] *= fac;
        }
    }
}

/*! \brief Distance in x direction.
 *
 *  Taking into account periodicity of simulation box, if given.
 *
 *  \param[in] dx Distance in x direction, not taking into account periodic
 *             boundaries.
 *
 *  \return Distance in x direction.
 */
double voronoi::boundaryX(double dx)
{
  if(dx < -boxHalf_X)
    dx += boxSize_X;
  if(dx > boxHalf_X)
    dx -= boxSize_X;
  return dx;
}

/*! \brief Distance in y direction.
 *
 *  Taking into account periodicity of simulation box, if given.
 *
 *  \param[in] dy Distance in y direction, not taking into account periodic
 *             boundaries.
 *
 *  \return Distance in y direction.
 */
double voronoi::boundaryY(double dy)
{
  if(dy < -boxHalf_Y)
    dy += boxSize_Y;
  if(dy > boxHalf_Y)
    dy -= boxSize_Y;
  return dy;
}

/*! \brief Distance in z direction.
 *
 *  Taking into account periodicity of simulation box, if given.
 *
 *  \param[in] dz Distance in z direction, not taking into account periodic
 *             boundaries.
 *
 *  \return Distance in z direction.
 */
double voronoi::boundaryZ(double dz)
{
  if(dz < -boxHalf_Z)
    dz += boxSize_Z;
  if(dz > boxHalf_Z)
    dz -= boxSize_Z;
  return dz;
}

#endif /* #if defined(VORONOI) && !defined(ONEDIMS) */
