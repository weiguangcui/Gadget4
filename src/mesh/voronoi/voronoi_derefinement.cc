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
 * \file        src/mesh/voronoi/voronoi_derefinement.c
 * \date        05/2018
 * \brief       Contains routines for de-refinement.
 * \details     contains functions:
 *                static void derefine_add_ngb(int edge, int i, int j, double
 *                  area, int t, int nr)
 *                int do_derefinements(void)
 *                static void derefine_apply_probe_list(void)
 *                static void derefine_apply_flux_list(void)
 *                static int derefine_flux_list_data_compare(const void *a,
 *                  const void *b)
 *                static int derefine_probe_list_data_compare_task(const
 *                  void *a, const void *b)
 *                static int derefine_compare_seq_DP_ID(const void *a,
 *                  const void *b)
 *                static void derefine_exchange_flag(void)
 *
 *
 * \par Port to GADGET-4
 *
 * Ported to GADGET-4 from AREPO (public version, commit 351aa81), file src/mesh/voronoi/voronoi_derefinement.c.
 * The functions are members of class voronoi (mesh/mesh.h); the data structures of the file stay file-static.
 * - A dissolved cell keeps its place in the particle arrays with mass and ID set to zero, as in AREPO; it is removed at
 *   the next domain decomposition (domain_rearrange_particle_sequence() in domain/domain.cc under VORONOI).
 * - The temporary arrays trilist and volume are movable blocks: FluxList, allocated before them, may have to grow
 *   while they exist (AREPO allocates them as fixed blocks; growing FluxList would then stop the run).
 * - AREPO's global communication tables are local arrays here.
 * - Left out: the branches of AREPO's VERBOSE and OPTIMIZE_MESH_MEMORY_FOR_REFINEMENT options. Those of MHD are ported
 *   (M11b).
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 22.05.2018 Prepared file for public release -- Rainer Weinberger
 */

#include "gadgetconfig.h"

#if defined(VORONOI) && defined(REFINEMENT_MERGE_CELLS) && !defined(ONEDIMS)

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
#define DEREF_SA_FAC 1.0e-4

/*! \brief Data for derefinement: flag for de-refinement and index of cell.
 */
static struct derefine_particle_data
{
  int Flag;
  int dp_index;
} * deref_SphP;

/*! \brief Data structure for communicating de-refinement flags.
 */
static struct flagexch
{
  int Flag;
  MyIDType ID;
} * FlagExch;

/*! \brief Data structure to flag Delaunay data.
 */
static struct flag_delaunay_data
{
  int Flag;
} * flag_DP;

/*! \brief Structure defining auxiliary Delaunay data (for sorting).
 */
static struct seq_delaunay_data
{
  MyFloat rnd;
  int rank, index;
  MyIDType ID;
} * seq_DP;

/*! \brief Structure defining probe list element.
 */
static struct probe_list_data
{
  int task, index;
  int sendpart;
  int flag;
} * ProbeList;

/*! \brief Structure defining flux list element.
 */
static struct flux_list_data
{
  int task, index;
  double dM, dP[3];
#ifdef MHD
  double dB[3];
#endif /* #ifdef MHD */

#ifndef ISOTHERM_EQS
  double dEnergy;
#endif /* #ifndef ISOTHERM_EQS */

#ifdef MAXSCALARS
  double dConservedScalars[MAXSCALARS];
#endif /* #ifdef MAXSCALARS */
} * FluxList;

static int Nflux, MaxNflux;

static int *first_ngb, *last_ngb, first_free_ngb;

/*! \brief Structure defining neighbour data.
 */
static struct ngb_data
{
#ifdef OPTIMIZE_MEMORY_USAGE
  MyFloat area;
#else  /* #ifdef OPTIMIZE_MEMORY_USAGE */
  double area;
#endif /* #ifdef OPTIMIZE_MEMORY_USAGE #else */
  int index;
  int edge;
  int next_ngb;
  int t, nr; /* delaunay tetra and edge number that generated this face */
} * ngb;

static int n_tri, max_n_tri;
static triangle *trilist;

/* AREPO's global variable FlagDoNotRefine is a member of class voronoi (mesh/mesh.h) */

/*! \brief Compares the task of two flux list elements (AREPO: derefine_flux_list_data_compare()). */
static bool derefine_flux_list_data_compare(const flux_list_data &a, const flux_list_data &b) { return a.task < b.task; }

/*! \brief Compares the task of two probe list elements (AREPO: derefine_probe_list_data_compare_task()). */
static bool derefine_probe_list_data_compare_task(const probe_list_data &a, const probe_list_data &b) { return a.task < b.task; }

/*! \brief Compares two elements of the auxiliary Delaunay data (AREPO: derefine_compare_seq_DP_ID()).
 *
 *  Comparison criteria (most important first): rnd, ID, index, rank.
 */
static bool derefine_compare_seq_DP_ID(const seq_delaunay_data &a, const seq_delaunay_data &b)
{
  if(a.rnd != b.rnd)
    return a.rnd < b.rnd;
  if(a.ID != b.ID)
    return a.ID < b.ID;
  if(a.index != b.index)
    return a.index < b.index;
  return a.rank < b.rank;
}

/*! \brief Adds cell in list ngb.
 *
 *  \param[in] edge Element 'edge' in ngb.
 *  \param[in] i Index in first_ngb and last_ngb lists.
 *  \param[in] j Element 'index' in ngb.
 *  \param[in] area Element 'area' in ngb.
 *  \param[in] t Element 't' in ngb.
 *  \param[in] nr Element 'nr' in ngb.
 *
 *  \return void
 */
void voronoi::derefine_add_ngb(int edge, int i, int j, double area, int t, int nr)
{
  if(i >= 0 && j >= 0)
    {
      if(i >= Mesh.Ndp || j >= Mesh.Ndp)
        {
          Terminate("i>= Ndp || j>= Ndp");
        }

      if(first_ngb[i] >= 0)
        {
          ngb[last_ngb[i]].next_ngb = first_free_ngb;
          last_ngb[i]               = first_free_ngb;
        }
      else
        {
          first_ngb[i] = last_ngb[i] = first_free_ngb;
        }

      ngb[first_free_ngb].area     = area;
      ngb[first_free_ngb].edge     = edge;
      ngb[first_free_ngb].t        = t;
      ngb[first_free_ngb].nr       = nr;
      ngb[first_free_ngb].index    = j;
      ngb[first_free_ngb].next_ngb = -1;
      first_free_ngb++;
    }
}

/*! \brief Loop over all active cells and derefine the ones that need to be
 *         derefined.
 *
 *  \return Number of derefined cells.
 */
int voronoi::do_derefinements(void)
{
  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  int idx, i, j, k, count, countall;

  TIMER_START(CPU_DEREFINE);

  deref_SphP = (struct derefine_particle_data *)Mem.mymalloc_movable(&deref_SphP, "deref_SphP", Tp->NumGas * sizeof(struct derefine_particle_data));

  FlagExch = (struct flagexch *)Mem.mymalloc_movable(&FlagExch, "FlagExch", Mesh_nimport * sizeof(struct flagexch));

  /* first, check whether we have cells to derefine */
  for(idx = 0, count = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;
#ifdef REFINEMENT_SPLIT_CELLS
      FlagDoNotRefine[i] = 0;
#endif /* #ifdef REFINEMENT_SPLIT_CELLS */

      if(i >= Tp->NumGas)
        Terminate("index of gas cell greater than Tp->NumGas");

      deref_SphP[i].Flag     = 0;
      deref_SphP[i].dp_index = -1;

      if(derefine_should_this_cell_be_merged(i, deref_SphP[i].Flag))
        {
          deref_SphP[i].Flag = 1;
          count++;
        }
    }

  MPI_Allreduce(&count, &countall, 1, MPI_INT, MPI_SUM, D->Communicator);

  D->mpi_printf("DEREFINE: Number of cells that want to be de-refined: %d\n", countall);

  if(countall)
    {
      int max_assumed_ntri = 0;

      /* tell the ghost cells whether they want to be refined or not */
      derefine_exchange_flag();

      /* let's create an explicit list of the neighbors of each cell */

      first_ngb = (int *)Mem.mymalloc("first_ngb", Mesh.Ndp * sizeof(int));
      ngb       = (struct ngb_data *)Mem.mymalloc("ngb", 2 * Mesh.Nvf * sizeof(struct ngb_data));

      last_ngb = (int *)Mem.mymalloc("last_ngb", Mesh.Ndp * sizeof(int));

      for(i = 0; i < Mesh.Ndp; i++)
        first_ngb[i] = last_ngb[i] = -1;

      for(i = 0, first_free_ngb = 0; i < Mesh.Nvf; i++)
        {
          derefine_add_ngb(i, Mesh.VF[i].p1, Mesh.VF[i].p2, Mesh.VF[i].area, Mesh.VF[i].t, Mesh.VF[i].nr);
          derefine_add_ngb(i, Mesh.VF[i].p2, Mesh.VF[i].p1, Mesh.VF[i].area, Mesh.VF[i].t, Mesh.VF[i].nr);
        }

      Mem.myfree(last_ngb);

      /* we now make a list of the delaunay points that we can sort in a globally unique way */
      flag_DP = (struct flag_delaunay_data *)Mem.mymalloc_movable(&flag_DP, "flag_DP", Mesh.Ndp * sizeof(struct flag_delaunay_data));
      seq_DP  = (struct seq_delaunay_data *)Mem.mymalloc("seq_DP", Mesh.Ndp * sizeof(struct seq_delaunay_data));

      for(i = 0; i < Mesh.Ndp; i++)
        {
          seq_DP[i].rank  = i;
          seq_DP[i].index = Mesh.DP[i].index;

          if(Mesh.DP[i].task == D->ThisTask)
            {
              int li = Mesh.DP[i].index;
              if(li < 0)
                {
                  flag_DP[i].Flag = 0;
                  seq_DP[i].ID    = 0;
                  seq_DP[i].rnd   = 0;
                }
              else
                {
                  if(li < Tp->NumGas)
                    if(deref_SphP[li].dp_index < 0)
                      deref_SphP[li].dp_index = i; /* only guaranteed to be set for active cells */

                  if(li >= Tp->NumGas)
                    li -= Tp->NumGas;

                  flag_DP[i].Flag = deref_SphP[li].Flag;
                  seq_DP[i].ID    = P[li].ID.get();
                  seq_DP[i].rnd   = get_random_number();
                }
            }
          else
            {
              flag_DP[i].Flag = FlagExch[Mesh.DP[i].index].Flag;
              seq_DP[i].ID    = FlagExch[Mesh.DP[i].index].ID;
              seq_DP[i].rnd   = get_random_number();
            }
        }

      /* sort according to ID */
      mycxxsort(seq_DP, seq_DP + Mesh.Ndp, derefine_compare_seq_DP_ID);

      /* now let's go through in sorted order. For each cell that is supposed to be refined, check whether any of the
       * neighbors is already refined. If yes, don't allow it to be refined.
       * Also, if there is a neighbour with the same ID, don't refine it, because this must be a mirrored particle
       */

      for(i = 0; i < Mesh.Ndp; i++)
        {
          if(seq_DP[i].ID != 0)
            {
              j = seq_DP[i].rank;

              if(flag_DP[j].Flag == 1) /* this cell is still eligible for derefinement */
                {
                  /* go through its neighbours and check whether one of them is already up for derefinement */

                  int n = 0;
                  k     = first_ngb[j];
                  while(k >= 0)
                    {
                      /* we only need to consider neighboring cells if they are active */
                      int q = ngb[k].index;

                      if(q >= 0)
                        {
                          int timebin;

                          if(Mesh.DP[q].task == D->ThisTask)
                            {
                              if(Mesh.DP[q].index < Tp->NumGas)
                                timebin = P[Mesh.DP[q].index].getTimeBinHydro();
                              else
                                timebin = P[Mesh.DP[q].index - Tp->NumGas].getTimeBinHydro();
                            }
                          else
                            {
                              timebin = PrimExch[Mesh.DP[q].index].TimeBinHydro;
                            }

                          if(Tp->TimeBinSynchronized[timebin])
                            {
                              if(flag_DP[q].Flag == 2 || flag_DP[q].Flag == 3)
                                n++;

                              if(Mesh.DP[q].ID == seq_DP[i].ID) /* same ID, so we have a mirrored particle */
                                n++;
                            }
                        }

                      k = ngb[k].next_ngb;
                    }

                  if(n == 0) /* ok, none have been found. This means this cell is allowed to be refined */
                    flag_DP[j].Flag = 2;
                  else
                    flag_DP[j].Flag = 3;
                }
            }
        }

      Mem.myfree(seq_DP);

      /* copy of the refinement flags to the cell structure */
      for(i = 0; i < Mesh.Ndp; i++)
        if(Mesh.DP[i].task == D->ThisTask && Mesh.DP[i].index >= 0 && Mesh.DP[i].index < Tp->NumGas)
          deref_SphP[Mesh.DP[i].index].Flag = flag_DP[i].Flag;

      Mem.myfree_movable(flag_DP);

      /* now let's count again how many cells we would like to derefine */

      for(idx = 0, count = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
        {
          i = Tp->TimeBinsHydro.ActiveParticleList[idx];
          if(i < 0)
            continue;

          if(deref_SphP[i].Flag == 2)
            count++;
        }

      int in[2], out[2];
      in[0] = count;

      /* now we carry out an auxiliary check to make sure that we really
         avoid de-refining two neighboring cells.  If such a pair is
         found, both cells will not be derefined. */

      MaxNflux  = Mesh.Indi.AllocFacNflux;
      Nflux     = 0;
      ProbeList = (struct probe_list_data *)Mem.mymalloc_movable(&ProbeList, "ProbeList", MaxNflux * sizeof(struct probe_list_data));

      count = 0;

      for(idx = 0, count = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
        {
          i = Tp->TimeBinsHydro.ActiveParticleList[idx];
          if(i < 0)
            continue;

          if(deref_SphP[i].Flag == 2)
            {
              j = deref_SphP[i].dp_index; /* this is the delaunay point of this cell */
              if(j < 0)
                Terminate("j < 0");

              k = first_ngb[j];

              int flag = 0;

              while(k >= 0)
                {
                  if(ngb[k].area > DEREF_SA_FAC * SphP[i].SurfaceArea)
                    {
                      int q = ngb[k].index;

                      if(Mesh.DP[q].task == D->ThisTask)
                        {
                          int p = Mesh.DP[q].index;

                          if(p < 0)
                            Terminate("p < 0");

                          if(p >= Tp->NumGas) /* this is a local ghost point */
                            p -= Tp->NumGas;

                          if(Tp->TimeBinSynchronized[P[p].getTimeBinHydro()])
                            if(deref_SphP[p].Flag == 2)
                              flag++;
                        }
                      else
                        {
                          /* here we have a foreign ghost point */
                          if(Nflux >= MaxNflux)
                            {
                              Mesh.Indi.AllocFacNflux *= ALLOC_INCREASE_FACTOR;
                              MaxNflux = Mesh.Indi.AllocFacNflux;
                              ProbeList = (struct probe_list_data *)Mem.myrealloc_movable(ProbeList, MaxNflux * sizeof(struct probe_list_data));

                              if(Nflux >= MaxNflux)
                                Terminate("Nflux >= MaxNflux");
                            }

                          ProbeList[Nflux].task     = Mesh.DP[q].task;
                          ProbeList[Nflux].index    = Mesh.DP[q].originalindex;
                          ProbeList[Nflux].sendpart = i;
                          ProbeList[Nflux].flag     = 0;

                          Nflux++;
                        }
                    }
                  k = ngb[k].next_ngb;
                }

              if(flag)
                {
                  /* ups. It looks like a neigboring point is also about to be dissolved. We hence do not
                     dissolve the current point
                   */
                  deref_SphP[i].Flag = 0;
                  count++;
                }
            }
        }

      /* now let's probe on other tasks */

      derefine_apply_probe_list();

      for(i = 0; i < Nflux; i++)
        {
          if(ProbeList[i].flag)
            if(deref_SphP[ProbeList[i].sendpart].Flag == 2)
              {
                deref_SphP[ProbeList[i].sendpart].Flag = 0;
                count++;
              }
        }

      Mem.myfree_movable(ProbeList);

      in[1] = count;
      MPI_Reduce(in, out, 2, MPI_INT, MPI_SUM, 0, D->Communicator);
      D->mpi_printf("DEREFINE: Number of cells that we could de-refine: %d, number of cells we exclude from this set:  %d\n", out[0],
                 out[1]);

      /* we now distribute the conserved quantities of the cell among the neighbours */

      MaxNflux = Mesh.Indi.AllocFacNflux;
      Nflux    = 0;
      FluxList = (struct flux_list_data *)Mem.mymalloc_movable(&FluxList, "FluxList", MaxNflux * sizeof(struct flux_list_data));

      for(idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
        {
          i = Tp->TimeBinsHydro.ActiveParticleList[idx];
          if(i < 0)
            continue;

          if(deref_SphP[i].Flag == 2)
            {
              j = deref_SphP[i].dp_index; /* this is the delaunay point of this cell */
              if(j < 0)
                Terminate("j < 0");

              max_n_tri = 300000;
              n_tri     = 0;

              trilist = (triangle *)Mem.mymalloc_movable(&trilist, "trilist", max_n_tri * sizeof(triangle)); /* GADGET-4: movable */

              /* get a list of all the triangles that make up the Voronoi cell of j */
              k = first_ngb[j];
              while(k >= 0)
                {
                  n_tri = derefine_refine_get_triangles(&Mesh, ngb[k].t, ngb[k].nr, &Mesh.DP[j], trilist, n_tri, max_n_tri);

                  k = ngb[k].next_ngb;
                }

              /* assign the first point as owner to all tetras */
              k     = first_ngb[j];
              int q = ngb[k].index;
              int t;
              for(t = 0; t < n_tri; t++)
                trilist[t].owner = q;

              double vol = 0;
              for(k = 0; k < n_tri; k++)
                vol += get_tri_volume(k, trilist);

              /* now consider all the other points and split the triangles if needed */
              k = first_ngb[j];
              k = ngb[k].next_ngb;
              while(k >= 0)
                {
                  int q = ngb[k].index;
                  n_tri = derefine_add_point_and_split_tri(q, trilist, n_tri, max_n_tri, vol);
                  k     = ngb[k].next_ngb;
                }

              if(n_tri > max_assumed_ntri)
                max_assumed_ntri = n_tri;

              double *volume = (double *)Mem.mymalloc_movable(&volume, "volume", Mesh.Ndp * sizeof(double)); /* GADGET-4: movable */

              /* clear the volume entries of the neighbors */
              k = first_ngb[j];
              while(k >= 0)
                {
                  int q     = ngb[k].index;
                  volume[q] = 0;
                  k         = ngb[k].next_ngb;
                }

              /* now assign the volume of the triangles to the neighbors */
              for(k = 0; k < n_tri; k++)
                {
                  if(trilist[k].owner < 0 || trilist[k].owner >= Mesh.Ndp)
                    Terminate("strange owner");

                  volume[trilist[k].owner] += get_tri_volume(k, trilist);
                }

              /* first, let's establish the surface area sum for this cell */
              double voltot = 0;
              k             = first_ngb[j];
              while(k >= 0)
                {
                  if(ngb[k].area > DEREF_SA_FAC * SphP[i].SurfaceArea)
                    {
                      int q = ngb[k].index;
                      voltot += volume[q];
                    }
                  k = ngb[k].next_ngb;
                }

              /* now, distribute conserved quantities proportional to the gained volume */
              double facsum = 0;
              k             = first_ngb[j];
              while(k >= 0)
                {
                  if(ngb[k].area > DEREF_SA_FAC * SphP[i].SurfaceArea)
                    {
                      int q = ngb[k].index;

                      double fac = volume[q] / voltot;

                      if(fac < 0)
                        {
                          warn("strange: fac=%g\n", fac);
                          fac = 0;
                          // Terminate("strange");
                        }
                      facsum += fac;

                      if(Mesh.DP[q].task == D->ThisTask)
                        {
                          int p = Mesh.DP[q].index;

                          if(p < 0)
                            Terminate("p < 0");

                          if(p >= Tp->NumGas) /* this is a local ghost point */
                            p -= Tp->NumGas;
                          P[p].setMass(P[p].getMass() + fac * P[i].getMass());
                          SphP[p].Momentum[0] += fac * SphP[i].Momentum[0];
                          SphP[p].Momentum[1] += fac * SphP[i].Momentum[1];
                          SphP[p].Momentum[2] += fac * SphP[i].Momentum[2];

#ifdef MHD
                          SphP[p].BConserved[0] += fac * SphP[i].BConserved[0];
                          SphP[p].BConserved[1] += fac * SphP[i].BConserved[1];
                          SphP[p].BConserved[2] += fac * SphP[i].BConserved[2];
#endif /* #ifdef MHD */

#ifndef ISOTHERM_EQS
                          SphP[p].Energy += fac * SphP[i].Energy;
#endif /* #ifndef ISOTHERM_EQS */

#ifdef MAXSCALARS
                          for(int s = 0; s < N_Scalar; s++)
                            *(MyFloat *)(((char *)(&SphP[p])) + scalar_elements[s].offset_mass) +=
                                fac * (*(MyFloat *)(((char *)(&SphP[i])) + scalar_elements[s].offset_mass));
#endif /* #ifdef MAXSCALARS */

#ifdef REFINEMENT_SPLIT_CELLS
                          FlagDoNotRefine[p] = 1;
#endif /* #ifdef REFINEMENT_SPLIT_CELLS */
                        }
                      else
                        {
                          /* here we have a foreign ghost point */
                          if(Mesh.DP[q].originalindex < 0)
                            {
                              Terminate("---> task=%d  q=%d j=%d Ndp=%d\n", D->ThisTask, q, j, Mesh.Ndp);
                            }

                          if(Nflux >= MaxNflux)
                            {
                              Mesh.Indi.AllocFacNflux *= ALLOC_INCREASE_FACTOR;
                              MaxNflux = Mesh.Indi.AllocFacNflux;
                              FluxList = (struct flux_list_data *)Mem.myrealloc_movable(FluxList, MaxNflux * sizeof(struct flux_list_data));

                              if(Nflux >= MaxNflux)
                                Terminate("Nflux >= MaxNflux");
                            }

                          FluxList[Nflux].task  = Mesh.DP[q].task;
                          FluxList[Nflux].index = Mesh.DP[q].originalindex;
                          FluxList[Nflux].dM    = fac * P[i].getMass();
                          FluxList[Nflux].dP[0] = fac * SphP[i].Momentum[0];
                          FluxList[Nflux].dP[1] = fac * SphP[i].Momentum[1];
                          FluxList[Nflux].dP[2] = fac * SphP[i].Momentum[2];
#ifdef MHD
                          FluxList[Nflux].dB[0] = fac * SphP[i].BConserved[0];
                          FluxList[Nflux].dB[1] = fac * SphP[i].BConserved[1];
                          FluxList[Nflux].dB[2] = fac * SphP[i].BConserved[2];
#endif /* #ifdef MHD */

#ifndef ISOTHERM_EQS
                          FluxList[Nflux].dEnergy = fac * SphP[i].Energy;
#endif /* #ifndef ISOTHERM_EQS */

#ifdef MAXSCALARS
                          for(int s = 0; s < N_Scalar; s++)
                            FluxList[Nflux].dConservedScalars[s] =
                                fac * (*(MyFloat *)(((char *)(&SphP[i])) + scalar_elements[s].offset_mass));
#endif /* #ifdef MAXSCALARS */
                          Nflux++;
                        }
                    }

                  k = ngb[k].next_ngb;
                }

              if(fabs(facsum - 1) > 1.0e-3)
                {
                  Terminate("facsum=%g\n", facsum);
                }

              Mem.myfree_movable(volume);
              Mem.myfree_movable(trilist);

              /* we set the dissolved cell to zero mass and zero ID. It will be eliminated from the list
               * of cells in the next domain decomposition
               */
              P[i].setMass(0);
              P[i].ID.set(0);
              P[i].Vel[0] = 0;
              P[i].Vel[1] = 0;
              P[i].Vel[2] = 0;

              SphP[i].VelVertex[0] = 0;
              SphP[i].VelVertex[1] = 0;
              SphP[i].VelVertex[2] = 0;

              Tp->TimeBinsHydro.timebin_remove_particle(idx, P[i].getTimeBinHydro());

              voronoi_remove_connection(i);
            }
        }

      /* now let's apply the flux-list */
      derefine_apply_flux_list();
      Mem.myfree_movable(FluxList);

      Mem.myfree(ngb);
      Mem.myfree(first_ngb);

    }

  Mem.myfree_movable(FlagExch);
  Mem.myfree_movable(deref_SphP);

  /* remove removed cells from list of active gravity cells */
  Tp->timebin_cleanup_list_of_active_particles();

  TIMER_STOP(CPU_DEREFINE);

  return countall;
}

/*! \brief Communicates probe list data if needed.
 *
 *  \return void
 */
void voronoi::derefine_apply_probe_list(void)
{
  particle_data *P        = Tp->P;

  /* GADGET-4: AREPO uses its global communication tables here */
  int *Send_count  = (int *)Mem.mymalloc("Send_count", sizeof(int) * D->NTask);
  int *Send_offset = (int *)Mem.mymalloc("Send_offset", sizeof(int) * D->NTask);
  int *Recv_count  = (int *)Mem.mymalloc("Recv_count", sizeof(int) * D->NTask);
  int *Recv_offset = (int *)Mem.mymalloc("Recv_offset", sizeof(int) * D->NTask);

  int i, j, p, nimport, ngrp, recvTask;

  /* now exchange the probe-list and apply it where needed */

  mycxxsort(ProbeList, ProbeList + Nflux, derefine_probe_list_data_compare_task);

  for(j = 0; j < D->NTask; j++)
    Send_count[j] = 0;

  for(i = 0; i < Nflux; i++)
    Send_count[ProbeList[i].task]++;

  if(Send_count[D->ThisTask] > 0)
    Terminate("Send_count[D->ThisTask]");

  myMPI_Alltoall(Send_count, 1, MPI_INT, Recv_count, 1, MPI_INT, D->Communicator);

  for(j = 0, nimport = 0, Recv_offset[0] = 0, Send_offset[0] = 0; j < D->NTask; j++)
    {
      nimport += Recv_count[j];

      if(j > 0)
        {
          Send_offset[j] = Send_offset[j - 1] + Send_count[j - 1];
          Recv_offset[j] = Recv_offset[j - 1] + Recv_count[j - 1];
        }
    }

  struct probe_list_data *ProbeListGet = (struct probe_list_data *)Mem.mymalloc("ProbeListGet", nimport * sizeof(struct probe_list_data));

  /* exchange particle data */
  for(ngrp = 1; ngrp < (1 << D->PTask); ngrp++)
    {
      recvTask = D->ThisTask ^ ngrp;

      if(recvTask < D->NTask)
        {
          if(Send_count[recvTask] > 0 || Recv_count[recvTask] > 0)
            {
              /* get the particles */
              myMPI_Sendrecv(&ProbeList[Send_offset[recvTask]], Send_count[recvTask] * sizeof(struct probe_list_data), MPI_BYTE,
                           recvTask, TAG_DENS_A, &ProbeListGet[Recv_offset[recvTask]],
                           Recv_count[recvTask] * sizeof(struct probe_list_data), MPI_BYTE, recvTask, TAG_DENS_A, D->Communicator,
                           MPI_STATUS_IGNORE);
            }
        }
    }

  /* apply the probes */

  for(i = 0; i < nimport; i++)
    {
      p = ProbeListGet[i].index;

      if(Tp->TimeBinSynchronized[P[p].getTimeBinHydro()])
        if(deref_SphP[p].Flag == 2)
          ProbeListGet[i].flag = 1;
    }

  /* send results back */

  for(ngrp = 1; ngrp < (1 << D->PTask); ngrp++)
    {
      recvTask = D->ThisTask ^ ngrp;

      if(recvTask < D->NTask)
        {
          if(Send_count[recvTask] > 0 || Recv_count[recvTask] > 0)
            {
              /* get the particles */
              myMPI_Sendrecv(&ProbeListGet[Recv_offset[recvTask]], Recv_count[recvTask] * sizeof(struct probe_list_data), MPI_BYTE,
                           recvTask, TAG_DENS_A, &ProbeList[Send_offset[recvTask]],
                           Send_count[recvTask] * sizeof(struct probe_list_data), MPI_BYTE, recvTask, TAG_DENS_A, D->Communicator,
                           MPI_STATUS_IGNORE);
            }
        }
    }

  Mem.myfree(ProbeListGet);
  Mem.myfree(Recv_offset);
  Mem.myfree(Recv_count);
  Mem.myfree(Send_offset);
  Mem.myfree(Send_count);
}

/*! \brief Communicate flux list data if needed.
 *
 *  \return void
 */
void voronoi::derefine_apply_flux_list(void)
{
  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  /* GADGET-4: AREPO uses its global communication tables here */
  int *Send_count  = (int *)Mem.mymalloc("Send_count", sizeof(int) * D->NTask);
  int *Send_offset = (int *)Mem.mymalloc("Send_offset", sizeof(int) * D->NTask);
  int *Recv_count  = (int *)Mem.mymalloc("Recv_count", sizeof(int) * D->NTask);
  int *Recv_offset = (int *)Mem.mymalloc("Recv_offset", sizeof(int) * D->NTask);

  int i, j, p, nimport, ngrp, recvTask;

  /* now exchange the flux-list and apply it when needed */

  mycxxsort(FluxList, FluxList + Nflux, derefine_flux_list_data_compare);

  for(j = 0; j < D->NTask; j++)
    Send_count[j] = 0;

  for(i = 0; i < Nflux; i++)
    Send_count[FluxList[i].task]++;

  if(Send_count[D->ThisTask] > 0)
    Terminate("Send_count[D->ThisTask]");

  myMPI_Alltoall(Send_count, 1, MPI_INT, Recv_count, 1, MPI_INT, D->Communicator);

  for(j = 0, nimport = 0, Recv_offset[0] = 0, Send_offset[0] = 0; j < D->NTask; j++)
    {
      nimport += Recv_count[j];

      if(j > 0)
        {
          Send_offset[j] = Send_offset[j - 1] + Send_count[j - 1];
          Recv_offset[j] = Recv_offset[j - 1] + Recv_count[j - 1];
        }
    }

  struct flux_list_data *FluxListGet = (struct flux_list_data *)Mem.mymalloc("FluxListGet", nimport * sizeof(struct flux_list_data));

  /* exchange particle data */
  for(ngrp = 1; ngrp < (1 << D->PTask); ngrp++)
    {
      recvTask = D->ThisTask ^ ngrp;

      if(recvTask < D->NTask)
        {
          if(Send_count[recvTask] > 0 || Recv_count[recvTask] > 0)
            {
              /* get the particles */
              myMPI_Sendrecv(&FluxList[Send_offset[recvTask]], Send_count[recvTask] * sizeof(struct flux_list_data), MPI_BYTE, recvTask,
                           TAG_DENS_A, &FluxListGet[Recv_offset[recvTask]], Recv_count[recvTask] * sizeof(struct flux_list_data),
                           MPI_BYTE, recvTask, TAG_DENS_A, D->Communicator, MPI_STATUS_IGNORE);
            }
        }
    }

  /* apply the fluxes */

  for(i = 0; i < nimport; i++)
    {
      p = FluxListGet[i].index;

      if(P[p].ID.get() == 0)
        Terminate("On task=%d flux to ID=%llu, but this is already deleted (index p=%d)\n", D->ThisTask,
                  (unsigned long long)P[p].ID.get(), p);

      P[p].setMass(P[p].getMass() + FluxListGet[i].dM);
      SphP[p].Momentum[0] += FluxListGet[i].dP[0];
      SphP[p].Momentum[1] += FluxListGet[i].dP[1];
      SphP[p].Momentum[2] += FluxListGet[i].dP[2];
#ifdef MHD
      SphP[p].BConserved[0] += FluxListGet[i].dB[0];
      SphP[p].BConserved[1] += FluxListGet[i].dB[1];
      SphP[p].BConserved[2] += FluxListGet[i].dB[2];
#endif /* #ifdef MHD */

#ifndef ISOTHERM_EQS
      SphP[p].Energy += FluxListGet[i].dEnergy;
#endif /* #ifndef ISOTHERM_EQS */

#ifdef MAXSCALARS
      int k;
      for(k = 0; k < N_Scalar; k++)
        *(MyFloat *)(((char *)(&SphP[p])) + scalar_elements[k].offset_mass) += FluxListGet[i].dConservedScalars[k];
#endif /* #ifdef MAXSCALARS */

#ifdef REFINEMENT_SPLIT_CELLS
      FlagDoNotRefine[p] = 1;
#endif /* #ifdef REFINEMENT_SPLIT_CELLS */
    }

  Mem.myfree(FluxListGet);
  Mem.myfree(Recv_offset);
  Mem.myfree(Recv_count);
  Mem.myfree(Send_offset);
  Mem.myfree(Send_count);
}

/*! \brief Sets exchange flag in de-refinement algorithm.
 *
 *  Loops through gas cells in mesh, sets set export flag and communicates this
 *  information to the appropriate tasks.
 *
 *  \return void
 */
void voronoi::derefine_exchange_flag(void)
{
  particle_data *P        = Tp->P;

  int listp;
  int i, j, p, task, off;
  int ngrp, recvTask, place;

  struct exchange_data
  {
    int Flag;
    MyIDType ID;
  } * tmpExch, *tmpRecv;

  tmpExch = (struct exchange_data *)Mem.mymalloc_movable(&tmpExch, "tmpExch", Mesh_nexport * sizeof(struct exchange_data));

  /* prepare data for export */
  for(j = 0; j < D->NTask; j++)
    Mesh_Send_count[j] = 0;

  for(i = 0; i < NumGasInMesh; i++)
    {
      p = List_InMesh[i];

      listp = List_P[p].firstexport;
      while(listp >= 0)
        {
          if((task = ListExports[listp].origin) != D->ThisTask)
            {
              place = ListExports[listp].index;
              off   = Mesh_Send_offset[task] + Mesh_Send_count[task]++;

              tmpExch[off].Flag = 0;
              tmpExch[off].ID   = P[place].ID.get();

              if(P[place].getType() == 0)
                if(Tp->TimeBinSynchronized[P[place].getTimeBinHydro()])
                  if(!(P[place].getMass() == 0 && P[place].ID.get() == 0))
                    tmpExch[off].Flag = deref_SphP[place].Flag;
            }
          listp = ListExports[listp].nextexport;
        }
    }

  /* exchange data */
  for(ngrp = 1; ngrp < (1 << D->PTask); ngrp++)
    {
      recvTask = D->ThisTask ^ ngrp;

      if(recvTask < D->NTask)
        {
          if(Mesh_Send_count[recvTask] > 0 || Mesh_Recv_count[recvTask] > 0)
            {
              tmpRecv = (struct exchange_data *)Mem.mymalloc("tmpRecv", Mesh_Recv_count[recvTask] * sizeof(struct exchange_data));

              /* get the values */
              myMPI_Sendrecv(&tmpExch[Mesh_Send_offset[recvTask]], Mesh_Send_count[recvTask] * sizeof(struct exchange_data), MPI_BYTE,
                           recvTask, TAG_DENS_A, tmpRecv, Mesh_Recv_count[recvTask] * sizeof(struct exchange_data), MPI_BYTE, recvTask,
                           TAG_DENS_A, D->Communicator, MPI_STATUS_IGNORE);

              for(i = 0; i < Mesh_Recv_count[recvTask]; i++)
                {
                  if(Mesh_Recv_offset[recvTask] + i >= Mesh_nimport)
                    Terminate("number of imported mesh points grater than Mesh_nimport");
                  FlagExch[Mesh_Recv_offset[recvTask] + i].Flag = tmpRecv[i].Flag;
                  FlagExch[Mesh_Recv_offset[recvTask] + i].ID   = tmpRecv[i].ID;
                }

              Mem.myfree(tmpRecv);
            }
        }
    }

  Mem.myfree_movable(tmpExch);
}

#endif /* #if defined(VORONOI) && defined(REFINEMENT_MERGE_CELLS) && !defined(ONEDIMS) */
