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
 * \file        src/mesh/voronoi/voronoi.c
 * \date        05/2018
 * \brief       Main file for Voronoi-mesh construction.
 * \details     contains functions:
 *                void create_mesh(void)
 *                int voronoi_get_local_particles(void)
 *                void free_mesh_structures_not_needed_for_derefinement_
 *                  refinement(void)
 *                void free_all_remaining_mesh_structures(void)
 *                void free_mesh(void)
 *                int compute_max_delaunay_radius(void)
 *                void compute_voronoi_faces_and_volumes(void)
 *                int area_list_data_compare(const void *a, const void *b)
 *                void apply_area_list(void)
 *                void derefine_refine_compute_volumes(double *vol)
 *                double nearest_x(double d)
 *                double nearest_y(double d)
 *                double nearest_z(double d)
 *                double get_cell_radius(int i)
 *                void dump_points(tessellation * T)
 *                int face_get_normals(tessellation * T, int i, struct
 *                  geometry *geom)
 *                double distance_to_border(int cell)
 *
 *
 * \par Port to GADGET-4
 *
 * Ported to GADGET-4 from AREPO (public version, commit 351aa81), file src/mesh/voronoi/voronoi.c.
 * The functions are members of class voronoi (mesh/mesh.h), as are AREPO's global variables of this file.
 * dump_points() and distance_to_border() are left out. nearest_x(), nearest_y() and nearest_z() are inline functions
 * in mesh/mesh.h (M12), so that the loops of limit_gradients() can inline them, as AREPO's macros NEAREST_X etc. are.
 * Changes:
 * - create_mesh() calls mesh_prepare() (mesh/mesh.cc) at its first call, which does what AREPO does once
 *   in begrun() and init(), and it keeps track of whether a mesh exists (MeshExists).
 * - The arrays Mesh_Send_count, Mesh_Send_offset, Mesh_Recv_count, Mesh_Recv_offset and Ngb_Marker are
 *   allocated in create_mesh() and freed in free_mesh(); AREPO keeps them for the whole run.
 * - The connectivity list (voronoi_dynamic_update.c) is set up by create_mesh() if it does not exist, which is
 *   the case at start-up and, without VORONOI_REPAIR_CONNECTIVITY, after every domain decomposition
 *   (documentation/moving_mesh_design.md, section 6.3); with the option, the domain decomposition repairs it (M13), and it is
 *   set up anew only after a FoF/SUBFIND output and after the group finding on the light-cone. The list is stored in restart
 *   files. In 1D, where no routine reads the list, it is not built.
 * - With DEBUG_VORONOI_CONNECTIVITY, create_mesh() checks the list (mesh/voronoi/voronoi_check_connectivity.cc); with the
 *   value 2 it also builds the mesh once without the list and compares the two meshes.
 * - Positions of mesh-generating points are converted from GADGET-4's integer coordinates.
 * - Left out: the branches of AREPO's CREATE_FULL_MESH, DOUBLE_STENCIL and VERBOSE options and of the reflective
 *   boundaries (those of OPTIMIZE_MEMORY_USAGE are ported, M11).
 *
 * \par Major modifications and contributions:
 *
 * - DD.MM.YYYY Description
 * - 21.05.2018 Prepared file for public release -- Rainer Weinberger
 */

#include "gadgetconfig.h"

#if defined(VORONOI)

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

/* AREPO's global variables of this file are members of class voronoi (mesh/mesh.h) */

/*! \brief Creates the Voronoi mesh.
 *
 *  Routine which is called in run.
 *  If first creates a first, giant tetrahedron and than successively insert
 *  particles (first local, then ghost particles) compute their circumcircles
 *  and count the undecided tetrahedra. This procedure is repeated until all
 *  tetrahedra are decided. Then, the maximum Delauny radius is computed as
 *  well as the faces and volumes of the Voronoi-cells.
 *
 *  \return void
 */
void voronoi::create_mesh(void)
{
  int tlast;
  int idx, i, iter = 0, n, skip;
  double tstart, tend;
  long long ntot;

  if(Tp->TotNumGas == 0)
    return;

  /* GADGET-4: things AREPO does once in begrun() and init() */
  if(MeshPrepared == 0)
    mesh_prepare();

#if defined(VORONOI_REPAIR_CONNECTIVITY)
  if(DCMarked)
    Terminate("create_mesh() called between the mark and the repair of the list of connections");
#endif

#if defined(DEBUG_VORONOI_CONNECTIVITY)
  if(DC)
    voronoi_check_connectivity_structure("create_mesh"); /* (returns at once for the reference mesh of the value 2) */

#if defined(DEBUG_VORONOI_CONNECTIVITY) && (DEBUG_VORONOI_CONNECTIVITY >= 2)
  /* the first mesh after the neighbour tree has been allocated anew while the list exists (after a domain decomposition, which
   * repaired the list) is compared with a mesh built from scratch at the same synchronization point; the reference mesh is
   * built and freed here, by a recursive call of this function */
  if(DCCheckPending && !MeshFromScratch && !MeshExists)
    {
      DCCheckPending = 0;
      voronoi_check_connectivity_reference();
    }
#endif
#endif

  if(MeshExists)
    Terminate("create_mesh() called, but the mesh of the previous synchronization point was not freed");

  MeshExists = 1;

  TIMER_START(CPU_MESH);

  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  D->mpi_printf("VORONOI: create delaunay mesh\n");

#ifndef ONEDIMS
  /* GADGET-4: the connectivity list is set up anew at start-up, after a restart and after every domain decomposition
   * (AREPO: once in init(); it repairs the list after a domain decomposition and stores it in the restart files) */
  if(DC == NULL)
    voronoi_init_connectivity(&Mesh);
#endif

  /* GADGET-4: AREPO allocates these arrays once (allocate.c, ngbtree.c); here they live as long as the mesh. */
  Mesh_Send_count  = (int *)Mem.mymalloc_movable(&Mesh_Send_count, "Mesh_Send_count", sizeof(int) * D->NTask);
  Mesh_Send_offset = (int *)Mem.mymalloc_movable(&Mesh_Send_offset, "Mesh_Send_offset", sizeof(int) * D->NTask);
  Mesh_Recv_count  = (int *)Mem.mymalloc_movable(&Mesh_Recv_count, "Mesh_Recv_count", sizeof(int) * D->NTask);
  Mesh_Recv_offset = (int *)Mem.mymalloc_movable(&Mesh_Recv_offset, "Mesh_Recv_offset", sizeof(int) * D->NTask);
  Ngb_Marker       = (int *)Mem.mymalloc_movable_clear(&Ngb_Marker, "Ngb_Marker", sizeof(int) * (Tp->NumGas + 1));

  Ngb_MarkerValue++;

  for(idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;

      if(P[i].get_Ti_Current() != All.Ti_Current)
        {
          Terminate("surprise! we don't expect this here anymore");
        }

      SphP[i].Hsml = 1.01 * SphP[i].MaxDelaunayRadius;
    }

  initialize_and_create_first_tetra(&Mesh);

  CountInSphereTests = CountInSphereTestsExact = 0;
  CountConvexEdgeTest = CountConvexEdgeTestExact = 0;
  CountFlips = Count_1_to_3_Flips2d = Count_2_to_4_Flips2d = 0;
  Count_1_to_4_Flips                                       = 0;
  Count_2_to_3_Flips                                       = 0;
  Count_3_to_2_Flips                                       = 0;
  Count_4_to_4_Flips                                       = 0;
  Count_EdgeSplits                                         = 0;
  Count_FaceSplits                                         = 0;
  Count_InTetra = Count_InTetraExact = 0;
  Largest_N_DP_Buffer                = 0;

  MaxNinlist  = Mesh.Indi.AllocFacNinlist;
  ListExports = (struct list_export_data *)Mem.mymalloc_movable(&ListExports, "ListExports", MaxNinlist * sizeof(struct list_export_data));

  NumGasInMesh = 0;
  List_InMesh  = (int *)Mem.mymalloc_movable(&List_InMesh, "List_InMesh", Tp->NumGas * sizeof(int));

  List_P = (struct list_P_data *)Mem.mymalloc_movable(&List_P, "List_P", Tp->NumGas * sizeof(struct list_P_data));

  Mesh.DTC = (tetra_center *)Mem.mymalloc_movable(&Mesh.DTC, "DTC", Mesh.MaxNdt * sizeof(tetra_center));
  Mesh.DTF = (char *)Mem.mymalloc_movable(&Mesh.DTF, "DTF", Mesh.MaxNdt * sizeof(char));
  for(i = 0; i < Mesh.Ndt; i++)
    Mesh.DTF[i] = 0;

  Ninlist = 0;

  tlast = 0;

  do
    {
      skip = Mesh.Ndp;

      TIMER_STOPSTART(CPU_MESH, CPU_MESH_FIND_DP);

      tstart = Logs.second();

      if(iter == 0)
        {
          MPI_Allreduce(&Nvc, &Largest_Nvc, 1, MPI_INT, MPI_MAX, D->Communicator);

#if defined(DEBUG_VORONOI_CONNECTIVITY) && (DEBUG_VORONOI_CONNECTIVITY >= 2)
          if(Largest_Nvc > 0 && !MeshFromScratch) /* (the reference mesh is built without the list) */
#else
          if(Largest_Nvc > 0)
#endif
            n = voronoi_get_connected_particles(&Mesh);
          else
            n = voronoi_get_local_particles();
        }
      else
        {
          n = voronoi_ghost_search(&Mesh);
        }

      sumup_large_ints(1, &n, &ntot, D->Communicator);

      tend = Logs.second();

      if(iter == 0)
        D->mpi_printf("VORONOI: iter=%d: %llu local points, points/sec/task = %g, took %g secs\n", iter, ntot,
                   ntot / (Logs.timediff(tstart, tend) + 1.0e-30) / D->NTask, Logs.timediff(tstart, tend));
      else
        {
          if(ntot)
            D->mpi_printf("VORONOI: iter=%d: %llu additional points, points/sec/task = %g, took %g secs\n", iter, ntot,
                       ntot / (Logs.timediff(tstart, tend) + 1.0e-30) / D->NTask, Logs.timediff(tstart, tend));
          else
            D->mpi_printf("VORONOI: iter=%d: %llu additional points, took %g secs\n", iter, ntot, Logs.timediff(tstart, tend));
        }

      TIMER_STOPSTART(CPU_MESH_FIND_DP, CPU_MESH_INSERT);

      for(i = 0; i < n; i++)
        {
#ifndef OPTIMIZE_MEMORY_USAGE
          set_integers_for_point(&Mesh, skip + i);
#endif /* #ifndef OPTIMIZE_MEMORY_USAGE */
          tlast = insert_point(&Mesh, skip + i, tlast);
        }

      TIMER_STOPSTART(CPU_MESH_INSERT, CPU_MESH_CELLCHECK);

      compute_circumcircles(&Mesh);

      if(iter > 0)
        {
          n = count_undecided_tetras(&Mesh);

          sumup_large_ints(1, &n, &ntot, D->Communicator);

          if(ntot)
            {
              D->mpi_printf("VORONOI: still undecided %llu tetrahedras\n", ntot);

              for(idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
                {
                  i = Tp->TimeBinsHydro.ActiveParticleList[idx];
                  if(i < 0)
                    continue;
                  SphP[i].Hsml *= HSML_INCREASE_FACTOR;
                }
            }
        }
      else
        {
          ntot = 1;
        }

      TIMER_STOPSTART(CPU_MESH_CELLCHECK, CPU_MESH);

      if(iter > MAX_VORONOI_ITERATIONS)
        Terminate("too many iterations\n");

      iter++;
    }
  while(ntot > 0);

  compute_max_delaunay_radius();

  TIMER_STOPSTART(CPU_MESH, CPU_LOGS);

  TIMER_STOPSTART(CPU_LOGS, CPU_MESH_GEOMETRY);

  for(idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;

      SphP[i].Volume      = 0;
      SphP[i].SurfaceArea = 0;
#if defined(REGULARIZE_MESH_FACE_ANGLE) || defined(OUTPUT_MESH_FACE_ANGLE)
      SphP[i].MaxFaceAngle = 0;
#endif /* #if defined(REGULARIZE_MESH_FACE_ANGLE) || defined(OUTPUT_MESH_FACE_ANGLE) */
#ifdef OUTPUT_SURFACE_AREA
      SphP[i].CountFaces = 0;
#endif /* #ifdef OUTPUT_SURFACE_AREA */
    }

  compute_voronoi_faces_and_volumes();

  double vol, voltot;

  vol = 0;
  for(idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;

      vol += SphP[i].Volume;

#ifdef ADAPTIVE_HYDRO_SOFTENING
      P[i].setSofteningClass(Tp->get_softeningtype_for_hydro_particle(i)); /* AREPO: get_softeningtype_for_hydro_cell() */
#endif /* #ifdef ADAPTIVE_HYDRO_SOFTENING */
    }

  MPI_Reduce(&vol, &voltot, 1, MPI_DOUBLE, MPI_SUM, 0, D->Communicator);

  D->mpi_printf("VORONOI: Total volume of active cells = %g\n", voltot);

  TIMER_STOP(CPU_MESH_GEOMETRY);

#if defined(DEBUG_VORONOI_CONNECTIVITY) && (DEBUG_VORONOI_CONNECTIVITY >= 2)
  /* faces, volumes and centres of the reference mesh are recorded, those of the next mesh compared with them */
  if(MeshFromScratch)
    voronoi_check_connectivity_record(0);
  else if(DCCheckCompare)
    voronoi_check_connectivity_record(1);
#endif

#ifndef ONEDIMS
  /* GADGET-4: none of the 1D routines reads the connectivity list, so that it is not built in 1D */
  voronoi_update_connectivity(&Mesh); /* (with DEBUG_VORONOI_CONNECTIVITY=2, it returns at once for the reference mesh) */
#endif

  Mem.myfree_movable(Mesh.DTF);

  if(All.HighestActiveTimeBin == All.HighestOccupiedTimeBin) /* only do this for full steps */
    {
      /* check whether we can reduce allocation factors */
      while(Mesh.Ndp < ALLOC_DECREASE_FACTOR * Mesh.Indi.AllocFacNdp && Mesh.Indi.AllocFacNdp > MIN_ALLOC_NUMBER)
        Mesh.Indi.AllocFacNdp /= ALLOC_INCREASE_FACTOR;

      while(Mesh.Ndt < ALLOC_DECREASE_FACTOR * Mesh.Indi.AllocFacNdt && Mesh.Indi.AllocFacNdt > MIN_ALLOC_NUMBER)
        Mesh.Indi.AllocFacNdt /= ALLOC_INCREASE_FACTOR;

      while(Mesh.Nvf < ALLOC_DECREASE_FACTOR * Mesh.Indi.AllocFacNvf && Mesh.Indi.AllocFacNvf > MIN_ALLOC_NUMBER)
        Mesh.Indi.AllocFacNvf /= ALLOC_INCREASE_FACTOR;

      while(Ninlist < ALLOC_DECREASE_FACTOR * Mesh.Indi.AllocFacNinlist && Mesh.Indi.AllocFacNinlist > MIN_ALLOC_NUMBER)
        Mesh.Indi.AllocFacNinlist /= ALLOC_INCREASE_FACTOR;

      while(Largest_N_DP_Buffer < ALLOC_DECREASE_FACTOR * Mesh.Indi.AllocFacN_DP_Buffer &&
            Mesh.Indi.AllocFacN_DP_Buffer > MIN_ALLOC_NUMBER)
        Mesh.Indi.AllocFacN_DP_Buffer /= ALLOC_INCREASE_FACTOR;
    }

}

/*! \brief Routine that fetches local gas cells.
 *
 *  Runs through all active particles and inserts active gas cells into mesh
 *  structure. Increases length of Mesh.DP and ListExports arrays if needed.
 *
 *  \return Number of points.
 */
int voronoi::voronoi_get_local_particles(void)
{
  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  int p, idx, count = 0;

  /* first, let's add all the primary active points */
  for(idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      p = Tp->TimeBinsHydro.ActiveParticleList[idx];

      if(p < 0)
        continue;

      if(P[p].getType() == 0)
        {
          Ngb_Marker[p] = Ngb_MarkerValue;

          if((P[p].getMass() == 0) && (P[p].ID.get() == 0)) /* skip cells that have been swallowed or eliminated */
            {
              List_P[p].firstexport   = -1;
              List_P[p].currentexport = -1;
              continue;
            }

          if(Ninlist >= MaxNinlist)
            {
              Mesh.Indi.AllocFacNinlist *= ALLOC_INCREASE_FACTOR;
              MaxNinlist = Mesh.Indi.AllocFacNinlist;
              ListExports = (struct list_export_data *)Mem.myrealloc_movable(ListExports, MaxNinlist * sizeof(struct list_export_data));

              if(Ninlist >= MaxNinlist)
                Terminate("Ninlist >= MaxNinlist");
            }

          List_InMesh[NumGasInMesh++] = p;

          List_P[p].currentexport = List_P[p].firstexport = Ninlist++;
          ListExports[List_P[p].currentexport].image_bits = 1;
          ListExports[List_P[p].currentexport].nextexport = -1;
          ListExports[List_P[p].currentexport].origin     = D->ThisTask;
          ListExports[List_P[p].currentexport].index      = p;

          if(Mesh.Ndp >= Mesh.MaxNdp)
            {
              Mesh.Indi.AllocFacNdp *= ALLOC_INCREASE_FACTOR;
              Mesh.MaxNdp = Mesh.Indi.AllocFacNdp;
              Mesh.DP -= 5;
              Mesh.DP = (point *)Mem.myrealloc_movable(Mesh.DP, (Mesh.MaxNdp + 5) * sizeof(point));
              Mesh.DP += 5;

              if(Mesh.Ndp >= Mesh.MaxNdp)
                Terminate("Ndp >= MaxNdp");
            }

          SphP[p].ActiveArea = 0;

          point *dp = &Mesh.DP[Mesh.Ndp];

          double pos[3];
          Tp->intpos_to_pos(P[p].IntPos, pos); /* GADGET-4: the mesh works with floating point coordinates */

          dp->x             = pos[0];
          dp->y             = pos[1];
          dp->z             = pos[2];
          dp->ID            = P[p].ID.get();
          dp->task          = D->ThisTask;
          dp->index         = p;
          dp->originalindex = -1;
          dp->timebin       = P[p].getTimeBinHydro();
          dp->image_flags   = 1;

          Mesh.Ndp++;
          count++;
        }
    }

  return count;
}

/*! \brief Frees arrays associated with Voronoi-mesh.
 *
 *  \return void
 */
void voronoi::free_mesh(void)
{
  if(Tp->TotNumGas == 0)
    return;

  if(MeshExists == 0)
    Terminate("free_mesh() called, but there is no mesh");

  MeshExists = 0;

  Mem.myfree_movable(GradExch);
  Mem.myfree_movable(PrimExch);

  Mem.myfree_movable(Mesh.DTC); /* here we can free the centers of the Delaunay triangles again */
  Mesh.DTC = NULL;
  Mem.myfree_movable(List_P);
  Mem.myfree_movable(List_InMesh);
  Mem.myfree_movable(ListExports);
  Mem.myfree_movable(Mesh.DT);
  Mem.myfree_movable(Mesh.DP - 5);
  Mem.myfree_movable(Mesh.VF);

  /* GADGET-4: arrays that AREPO keeps for the whole run */
  Mem.myfree_movable(Ngb_Marker);
  Mem.myfree_movable(Mesh_Recv_offset);
  Mem.myfree_movable(Mesh_Recv_count);
  Mem.myfree_movable(Mesh_Send_offset);
  Mem.myfree_movable(Mesh_Send_count);
}

/*! \brief Get the maximum Delaunay radius for all active cells.
 *
 *  Defined as the maximum distance between tetrahedron center and its
 *  neighboring points. Stores this radius in the respective field in the
 *  SphP structure.
 *
 *  \return 0 (unused).
 */
int voronoi::compute_max_delaunay_radius(void)
{
  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  int idx, i, j, count = 0;
  point *p;
  double dx, dy, dz, r;

#ifdef ONEDIMS
  return 0;
#endif /* #ifdef ONEDIMS */

  for(idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;

      SphP[i].MaxDelaunayRadius = 0;
    }

  point *DP         = Mesh.DP;
  tetra *DT         = Mesh.DT;
  tetra_center *DTC = Mesh.DTC;

  for(i = 0; i < Mesh.Ndt; i++)
    {
      if(DT[i].t[0] < 0) /* deleted ? */
        continue;

      dx = DP[DT[i].p[0]].x - DTC[i].cx;
      dy = DP[DT[i].p[0]].y - DTC[i].cy;
      dz = DP[DT[i].p[0]].z - DTC[i].cz;

      r = 2 * sqrt(dx * dx + dy * dy + dz * dz);

      for(j = 0; j < (DIMS + 1); j++)
        {
          p = &DP[DT[i].p[j]];

          if(p->task == D->ThisTask && p->index < Tp->NumGas && p->index >= 0)
            if(Tp->TimeBinSynchronized[P[p->index].getTimeBinHydro()])
              if(r > SphP[p->index].MaxDelaunayRadius)
                SphP[p->index].MaxDelaunayRadius = r;
        }
    }

  return count;
}

#ifndef ONEDIMS
/*! \brief Computes interface areas volume of cells.
 *
 *  Loops over Delaunay tetrahedra to calculate interface area and volume
 *  contributions to the individual cells. Calculates as well the center of
 *  mass.
 *
 *  \return void
 */
void voronoi::compute_voronoi_faces_and_volumes(void)
{
  sph_particle_data *SphP = Tp->SphP;

  int idx, i, bit, nr;

  for(idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;

      SphP[i].Volume    = 0;
      SphP[i].Center[0] = 0;
      SphP[i].Center[1] = 0;
      SphP[i].Center[2] = 0;
#if defined(REFINEMENT_SPLIT_CELLS)
      SphP[i].MinimumEdgeDistance = MAX_FLOAT_NUMBER;
#endif /* #if defined(REFINEMENT_SPLIT_CELLS) */
    }

  Edge_visited = (unsigned char *)Mem.mymalloc_movable(&Edge_visited, "Edge_visited", Mesh.Ndt * sizeof(unsigned char));

  for(i = 0; i < Mesh.Ndt; i++)
    Edge_visited[i] = 0;

  MaxNarea = Mesh.Indi.AllocFacNflux;
  Narea    = 0;
  AreaList = (struct area_list_data *)Mem.mymalloc_movable(&AreaList, "AreaList", MaxNarea * sizeof(struct area_list_data));

  for(i = 0; i < Mesh.Ndt; i++)
    {
      if(Mesh.DT[i].t[0] < 0) /* deleted ? */
        continue;

      bit = 1;
      nr  = 0;

      while(Edge_visited[i] != EDGE_ALL)
        {
          if((Edge_visited[i] & bit) == 0)
            process_edge_faces_and_volumes(&Mesh, i, nr);

          bit <<= 1;
          nr++;
        }
    }

  for(idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;

      if(SphP[i].Volume)
        {
          SphP[i].Center[0] /= SphP[i].Volume;
          SphP[i].Center[1] /= SphP[i].Volume;
          SphP[i].Center[2] /= SphP[i].Volume;
        }
    }

  apply_area_list();
  Mem.myfree(AreaList);

  Mem.myfree(Edge_visited);
}

/*! \brief Sorts all interface areas and adds them to respective mesh
 *         generating points (ActiveArea).
 *
 *  \return void
 */
void voronoi::apply_area_list(void)
{
  sph_particle_data *SphP = Tp->SphP;

  int i, j, p, nimport, ngrp, recvTask;

  /* now exchange the area-list and apply where needed */

  mycxxsort(AreaList, AreaList + Narea, [](const area_list_data &a, const area_list_data &b) { return a.task < b.task; });

  /* GADGET-4: AREPO uses its global communication tables here */
  int *Send_count  = (int *)Mem.mymalloc("Send_count", sizeof(int) * D->NTask);
  int *Send_offset = (int *)Mem.mymalloc("Send_offset", sizeof(int) * D->NTask);
  int *Recv_count  = (int *)Mem.mymalloc("Recv_count", sizeof(int) * D->NTask);
  int *Recv_offset = (int *)Mem.mymalloc("Recv_offset", sizeof(int) * D->NTask);

  for(j = 0; j < D->NTask; j++)
    Send_count[j] = 0;

  for(i = 0; i < Narea; i++)
    Send_count[AreaList[i].task]++;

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

  struct area_list_data *AreaListGet = (struct area_list_data *)Mem.mymalloc("AreaListGet", nimport * sizeof(struct area_list_data));

  /* exchange particle data */
  for(ngrp = 1; ngrp < (1 << D->PTask); ngrp++)
    {
      recvTask = D->ThisTask ^ ngrp;

      if(recvTask < D->NTask)
        {
          if(Send_count[recvTask] > 0 || Recv_count[recvTask] > 0)
            {
              /* get the particles */
              myMPI_Sendrecv(&AreaList[Send_offset[recvTask]], Send_count[recvTask] * sizeof(struct area_list_data), MPI_BYTE,
                             recvTask, TAG_DENS_A, &AreaListGet[Recv_offset[recvTask]],
                             Recv_count[recvTask] * sizeof(struct area_list_data), MPI_BYTE, recvTask, TAG_DENS_A, D->Communicator,
                             MPI_STATUS_IGNORE);
            }
        }
    }

  /* apply the area */
  for(i = 0; i < nimport; i++)
    {
      p = AreaListGet[i].index;
      SphP[p].ActiveArea += AreaListGet[i].darea;
    }

  Mem.myfree(AreaListGet);
  Mem.myfree(Recv_offset);
  Mem.myfree(Recv_count);
  Mem.myfree(Send_offset);
  Mem.myfree(Send_count);
}

/*! \brief Calculates volumes of all cells that are created in refinement.
 *
 *  \param[out] vol Volumes of cells.
 *
 *  \return void
 */
void voronoi::derefine_refine_compute_volumes(double *vol)
{
  int i, bit, nr;

  for(i = 0; i < DeRefMesh.Ndp; i++)
    vol[i] = 0;

  Edge_visited = (unsigned char *)Mem.mymalloc_movable(&Edge_visited, "Edge_visited", DeRefMesh.Ndt * sizeof(unsigned char));

  for(i = 0; i < DeRefMesh.Ndt; i++)
    Edge_visited[i] = 0;

  for(i = 0; i < DeRefMesh.Ndt; i++)
    {
      if(DeRefMesh.DT[i].t[0] < 0) /* deleted ? */
        continue;

      bit = 1;
      nr  = 0;

      while(Edge_visited[i] != EDGE_ALL)
        {
          if((Edge_visited[i] & bit) == 0)
            derefine_refine_process_edge(&DeRefMesh, vol, i, nr);

          bit <<= 1;
          nr++;
        }
    }

  Mem.myfree(Edge_visited);
}

#endif /* #ifndef ONEDIMS */

/* nearest_x(), nearest_y() and nearest_z() are inline member functions in mesh/mesh.h (M12) */

/*! \brief Gets "radius" of a cell.
 *
 *  Defined as the radius of a sphere with the same volume as the Voronoi cell.
 *
 *  \param[in] i Index of cell in P and SphP arrays.
 *
 *  \return radius of cell i.
 */
double voronoi::get_cell_radius(int i)
{
  sph_particle_data *SphP = Tp->SphP;

  double cellrad;

#ifdef TWODIMS
  cellrad = sqrt(SphP[i].Volume / M_PI);
#else /* #ifdef TWODIMS */
#ifdef ONEDIMS
#ifdef ONEDIMS_SPHERICAL
  cellrad = SphP[i].ShellHalfWidth; /* AREPO: 0.5 * (Mesh.VF[i + 1].cx - Mesh.VF[i].cx), stored when the faces are computed */
#else  /* #ifdef ONEDIMS_SPHERICAL */
  cellrad = 0.5 * SphP[i].Volume;
#endif /* #ifdef ONEDIMS_SPHERICAL #else */
#else  /* #ifdef ONEDIMS */
  cellrad = pow(SphP[i].Volume * 3.0 / (4.0 * M_PI), 1.0 / 3);
#endif /* #ifdef ONEDIMS #else */
#endif /* #ifdef TWODIMS */
  return cellrad;
}

/*! \brief Calculates the normals to given interfaces.
 *
 *  \param[in] T Pointer to tesslation data.
 *  \param[in] i Index of Voronoi-face in tesslation T.
 *  \param[out] geom Pointer to structure to which normal data is written.
 *
 *  \return 0 if success, -1 if interface can be ignored.
 */
int voronoi::face_get_normals(tessellation *T, int i, struct geometry *geom)
{
  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  int li, ri;
  double surface, surface_l, surface_r;
  int present_left, present_right;
  double mm;

  face *VF  = T->VF;
  point *DP = T->DP;

  li = DP[VF[i].p1].index;
  ri = DP[VF[i].p2].index;

  if(li < 0 || ri < 0)
    return -1;

  if(li >= Tp->NumGas && DP[VF[i].p1].task == D->ThisTask)
    li -= Tp->NumGas;

  if(ri >= Tp->NumGas && DP[VF[i].p2].task == D->ThisTask)
    ri -= Tp->NumGas;

  if(DP[VF[i].p1].task == D->ThisTask)
    surface_l = SphP[li].SurfaceArea;
  else
    surface_l = PrimExch[li].SurfaceArea;

  if(DP[VF[i].p2].task == D->ThisTask)
    surface_r = SphP[ri].SurfaceArea;
  else
    surface_r = PrimExch[ri].SurfaceArea;

  if(surface_r > surface_l)
    surface = 1.0e-5 * surface_r;
  else
    surface = 1.0e-5 * surface_l;

  present_left = present_right = 0;

  /* if the area of this face is negligible compared to the surface
     of the larger cell, skip it */
  if(DP[VF[i].p1].task == D->ThisTask && DP[VF[i].p1].index < Tp->NumGas)
    if(Tp->TimeBinSynchronized[P[DP[VF[i].p1].index].getTimeBinHydro()])
      if(VF[i].area > surface)
        present_left = 1;

  if(DP[VF[i].p2].task == D->ThisTask && DP[VF[i].p2].index < Tp->NumGas)
    if(Tp->TimeBinSynchronized[P[DP[VF[i].p2].index].getTimeBinHydro()])
      if(VF[i].area > surface)
        present_right = 1;

  if(present_left == 0 && present_right == 0)
    {
#ifndef VORONOI_STATIC_MESH
      VF[i].area = 0;
#endif /* #ifndef VORONOI_STATIC_MESH */
      return -1;
    }

  /* center of face */
  geom->cx = VF[i].cx;
  geom->cy = VF[i].cy;
  geom->cz = VF[i].cz;

  /* normal vector pointing to "right" state */
  geom->nx = DP[VF[i].p2].x - DP[VF[i].p1].x;
  geom->ny = DP[VF[i].p2].y - DP[VF[i].p1].y;
  geom->nz = DP[VF[i].p2].z - DP[VF[i].p1].z;

  geom->nn = sqrt(geom->nx * geom->nx + geom->ny * geom->ny + geom->nz * geom->nz);
  geom->nx /= geom->nn;
  geom->ny /= geom->nn;
  geom->nz /= geom->nn;

  /* need an ortonormal basis */
  if(geom->nx != 0 || geom->ny != 0)
    {
      geom->mx = -geom->ny;
      geom->my = geom->nx;
      geom->mz = 0;
    }
  else
    {
      geom->mx = 1;
      geom->my = 0;
      geom->mz = 0;
    }

  mm = sqrt(geom->mx * geom->mx + geom->my * geom->my + geom->mz * geom->mz);
  geom->mx /= mm;
  geom->my /= mm;
  geom->mz /= mm;

  geom->px = geom->ny * geom->mz - geom->nz * geom->my;
  geom->py = geom->nz * geom->mx - geom->nx * geom->mz;
  geom->pz = geom->nx * geom->my - geom->ny * geom->mx;

  return 0;
}

#endif /* #if defined(VORONOI) */
