/*******************************************************************************
 * \copyright   This file is part of the GADGET4 N-body/SPH code developed
 * \copyright   by Volker Springel. Copyright (C) 2014-2020 by Volker Springel
 * \copyright   (vspringel@mpa-garching.mpg.de) and all contributing authors.
 *******************************************************************************/

/*! \file voronoi_check_connectivity.cc
 *
 *  \brief checks of the list of connections of the moving mesh and of its repair (DEBUG_VORONOI_CONNECTIVITY)
 *
 *  New in the moving-mesh port (milestone M13); AREPO has no counterpart. The list of connections (DC, see
 *  voronoi_dynamic_update.cc) is only a seed of the mesh: a wrong but valid neighbour index, or a missing one, gives the same
 *  mesh, because the ghost search finds the missing points. The checks are therefore exact checks of the list itself:
 *  - voronoi_check_connectivity_structure(): every chain of a local cell ends at its last entry, no entry belongs to two chains,
 *    the chains hold Nvc entries, the free list holds the others, local neighbours have valid indices, and every entry belongs
 *    to the ID of its cell (zero tolerance; called before and after each repair and at every create_mesh());
 *  - voronoi_check_connectivity_hash(): a hash of the pairs (ID of the cell, ID of the neighbour) of all entries before the
 *    repair, over the entries that should be kept, must equal the hash of all entries after the repair, and the numbers of kept
 *    and dropped entries must agree. This finds entries that the repair routes to a wrong cell or translates to a wrong
 *    neighbour, which the comparison of meshes cannot see.
 *  With the value 2, in addition, the first mesh after each domain decomposition that repaired the list is compared with a
 *  mesh built from scratch (without the list) at the same synchronization point:
 *  - voronoi_check_connectivity_reference() saves the gas particles, the cells and the mesh structure, builds the reference mesh
 *    by a recursive call of create_mesh() and frees it, and restores what was saved;
 *  - voronoi_check_connectivity_record() records the faces of the active local cells, keyed by (ID of the cell, ID of the
 *    neighbour, periodic image of the neighbour), of the reference mesh, and compares those of the next mesh with them. Faces
 *    with an area of at most 1e-10 of the surface area of the cell are not compared (the threshold of the gradients,
 *    voronoi_gradients_lsf.cc); any other face present in one mesh only stops the code. Differences of face areas, volumes and
 *    centres are reported as maxima (user decision of 2026-12-15); faces below the threshold in both meshes, whose centres are
 *    not defined, are left out of them and counted as excluded.
 *  The reference mesh drifts particles to the present time a second time, which would record light-cone crossings twice; the
 *  value 2 can therefore not be combined with LIGHTCONE.
 */

#include "gadgetconfig.h"

#if defined(VORONOI) && defined(DEBUG_VORONOI_CONNECTIVITY)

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

#define DCCHECK_VALID 1     /* the index is that of a cell on the task */
#define DCCHECK_GAS 2       /* the cell is gas */
#define DCCHECK_DISSOLVED 4 /* the cell has been dissolved by the derefinement (zero mass and ID) */

#define DCCHECK_IMAGE_MASK ((1 << 27) - 1)

#define DCCHECK_FACE_THRESHOLD 1.0e-10 /* faces smaller than this fraction of the surface area of the cell are not compared */

/*! \brief State of the neighbour of an entry, sent back by the task that holds it. */
struct dc_check_state
{
  MyIDType ID;
  int flags;
};

/*! \brief Mixes the IDs of a cell and of its neighbour into a 64-bit hash (splitmix64 finalizer). */
static inline unsigned long long dc_check_mix64(unsigned long long owner, unsigned long long nbr)
{
  unsigned long long z = owner * 0x9E3779B97F4A7C15ULL;
  z                    = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z                    = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  z                    = (z ^ (z >> 31)) + nbr + 0x632BE59BD9B4E019ULL;
  z                    = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z                    = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

/*! \brief The state of local cell k (valid index, gas, dissolved) and its ID. */
static inline int dc_check_flags(simparticles *Tp, int k, MyIDType *id)
{
  *id = 0;

  if(k < 0 || k >= Tp->NumGas)
    return 0;

  *id = Tp->P[k].ID.get();

  int flags = DCCHECK_VALID;

  if(Tp->P[k].getType() == 0)
    flags |= DCCHECK_GAS;

  if(Tp->P[k].getMass() == 0 && Tp->P[k].ID.get() == 0)
    flags |= DCCHECK_DISSOLVED;

  return flags;
}

/*! \brief Exchanges blocks of records between all tasks (hypercube pattern, the own block is copied). */
static void dc_check_exchange(const void *sendbuf, const int *send_count, const int *send_offset, void *recvbuf, const int *recv_count,
                              const int *recv_offset, size_t size, domain<simparticles> *D)
{
  const char *sbuf = (const char *)sendbuf;
  char *rbuf       = (char *)recvbuf;

  if(send_count[D->ThisTask] > 0)
    memcpy(rbuf + recv_offset[D->ThisTask] * size, sbuf + send_offset[D->ThisTask] * size, send_count[D->ThisTask] * size);

  for(int ngrp = 1; ngrp < (1 << D->PTask); ngrp++)
    {
      int recvTask = D->ThisTask ^ ngrp;

      if(recvTask < D->NTask)
        if(send_count[recvTask] > 0 || recv_count[recvTask] > 0)
          myMPI_Sendrecv((void *)(sbuf + send_offset[recvTask] * size), send_count[recvTask] * size, MPI_BYTE, recvTask, TAG_DENS_B,
                         rbuf + recv_offset[recvTask] * size, recv_count[recvTask] * size, MPI_BYTE, recvTask, TAG_DENS_B,
                         D->Communicator, MPI_STATUS_IGNORE);
    }
}

/*! \brief Checks the structure of the list of connections (zero tolerance).
 *
 *  \param[in] where Name of the place of the call, for the messages; the result is reported for the calls of the repair.
 *
 *  \return void
 */
void voronoi::voronoi_check_connectivity_structure(const char *where)
{
#if defined(DEBUG_VORONOI_CONNECTIVITY) && (DEBUG_VORONOI_CONNECTIVITY >= 2)
  if(MeshFromScratch) /* (the reference mesh does not use the list) */
    return;
#endif

  if(DC == NULL)
    Terminate("%s: there is no list of connections", where);

  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;

  char *mark = (char *)Mem.mymalloc_movable_clear(&mark, "DCcheck_mark", MaxNvc * sizeof(char));

  long long nchain = 0, nduplicate = 0;

  for(int i = 0; i < Tp->NumGas; i++)
    {
      int first = SphP[i].first_connection, last = SphP[i].last_connection;

      if((first < 0) != (last < 0))
        Terminate("%s: cell %d (ID=%lld): first_connection=%d last_connection=%d", where, i, (long long)P[i].ID.get(), first, last);

      int q = first, len = 0;

      while(q >= 0)
        {
          if(q >= MaxNvc)
            Terminate("%s: cell %d: entry %d out of range (MaxNvc=%d)", where, i, q, MaxNvc);

          if(mark[q])
            Terminate("%s: cell %d: entry %d is visited twice (a loop, or an entry in two chains)", where, i, q);

          mark[q] = 1;
          nchain++;

          if(DC[q].task < 0 || DC[q].task >= D->NTask)
            Terminate("%s: cell %d: entry %d has the invalid task %d", where, i, q, DC[q].task);

          if(DC[q].task == D->ThisTask && (DC[q].index < 0 || DC[q].index >= Tp->NumGas))
            Terminate("%s: cell %d: entry %d has the invalid local index %d (NumGas=%d)", where, i, q, DC[q].index, Tp->NumGas);

          if(DC[q].ID != P[i].ID.get())
            Terminate("%s: cell %d (ID=%lld): entry %d belongs to ID=%lld", where, i, (long long)P[i].ID.get(), q,
                      (long long)DC[q].ID);

          /* duplicates (the same neighbour twice in a chain) are counted, not refused: in a small periodic box a cell can border
           * two images of the same neighbour */
          for(int qq = first; qq != q; qq = DC[qq].next)
            if(DC[qq].task == DC[q].task && DC[qq].index == DC[q].index)
              {
                nduplicate++;
                break;
              }

          if(q == last)
            break;

          if(++len >= MaxNvc)
            Terminate("%s: the chain of cell %d does not end", where, i);

          q = DC[q].next;

          if(q < 0)
            Terminate("%s: the chain of cell %d ends before its last entry", where, i);
        }
    }

  if(nchain != Nvc)
    Terminate("%s: the chains hold %lld entries, but Nvc=%d", where, nchain, Nvc);

  long long nfree = 0;

  for(int q = FirstUnusedConnection; q >= 0; q = DC[q].next)
    {
      if(q >= MaxNvc)
        Terminate("%s: free entry %d out of range (MaxNvc=%d)", where, q, MaxNvc);

      if(mark[q])
        Terminate("%s: entry %d is in a chain and in the free list, or twice in the free list", where, q);

      if(DC[q].task != -1)
        Terminate("%s: free entry %d has task %d", where, q, DC[q].task);

      mark[q] = 2;

      if(++nfree > MaxNvc)
        Terminate("%s: the free list does not end", where);
    }

  if(nfree != MaxNvc - Nvc)
    Terminate("%s: the free list holds %lld entries, but MaxNvc-Nvc=%d", where, nfree, MaxNvc - Nvc);

  if((FirstUnusedConnection < 0) != (Nvc == MaxNvc))
    Terminate("%s: FirstUnusedConnection=%d Nvc=%d MaxNvc=%d", where, FirstUnusedConnection, Nvc, MaxNvc);

  Mem.myfree_movable(mark);

  long long loc[2] = {nchain, nduplicate}, glob[2];
  MPI_Allreduce(loc, glob, 2, MPI_LONG_LONG, MPI_SUM, D->Communicator);

  if(strcmp(where, "create_mesh") != 0)
    D->mpi_printf("VORONOI: connectivity check: structure ok %s: %lld entries, %lld duplicate neighbours in chains\n", where, glob[0],
                  glob[1]);
}

/*! \brief Completeness hash of the list of connections before (mode 0) and after (mode 1) the repair.
 *
 *  Before the repair, the entries whose cell and neighbour both survive the decomposition (gas, and not dissolved if
 *  REFINEMENT_MERGE_CELLS removes dissolved cells) are hashed and counted, the others counted as to be dropped. After the
 *  repair, every entry must point to a live gas cell; the hash and the counts must agree with those before.
 *
 *  \param[in] mode 0 before, 1 after the repair.
 *
 *  \return void
 */
void voronoi::voronoi_check_connectivity_hash(int mode)
{
  const int ntask = D->NTask, thistask = D->ThisTask;
  int nexport = 0, nimport = 0;

  int *Send_count  = (int *)Mem.mymalloc_movable(&Send_count, "DCcheck_Send_count", sizeof(int) * ntask);
  int *Send_offset = (int *)Mem.mymalloc_movable(&Send_offset, "DCcheck_Send_offset", sizeof(int) * ntask);
  int *Recv_count  = (int *)Mem.mymalloc_movable(&Recv_count, "DCcheck_Recv_count", sizeof(int) * ntask);
  int *Recv_offset = (int *)Mem.mymalloc_movable(&Recv_offset, "DCcheck_Recv_offset", sizeof(int) * ntask);

  for(int j = 0; j < ntask; j++)
    Send_count[j] = 0;

  /* the chains are known to be well formed (voronoi_check_connectivity_structure() has run before) */
  for(int i = 0; i < Tp->NumGas; i++)
    for(int q = Tp->SphP[i].first_connection; q >= 0; q = DC[q].next)
      {
        if(DC[q].task != thistask)
          Send_count[DC[q].task]++;

        if(q == Tp->SphP[i].last_connection)
          break;
      }

  myMPI_Alltoall(Send_count, 1, MPI_INT, Recv_count, 1, MPI_INT, D->Communicator);

  Send_offset[0] = Recv_offset[0] = 0;
  for(int j = 0; j < ntask; j++)
    {
      nexport += Send_count[j];
      nimport += Recv_count[j];
      if(j > 0)
        {
          Send_offset[j] = Send_offset[j - 1] + Send_count[j - 1];
          Recv_offset[j] = Recv_offset[j - 1] + Recv_count[j - 1];
        }
    }

  int *send_index = (int *)Mem.mymalloc_movable(&send_index, "DCcheck_send_index", nexport * sizeof(int));
  int *recv_index = (int *)Mem.mymalloc_movable(&recv_index, "DCcheck_recv_index", nimport * sizeof(int));

  for(int j = 0; j < ntask; j++)
    Send_count[j] = 0;

  for(int i = 0; i < Tp->NumGas; i++)
    for(int q = Tp->SphP[i].first_connection; q >= 0; q = DC[q].next)
      {
        if(DC[q].task != thistask)
          send_index[Send_offset[DC[q].task] + Send_count[DC[q].task]++] = DC[q].index;

        if(q == Tp->SphP[i].last_connection)
          break;
      }

  dc_check_exchange(send_index, Send_count, Send_offset, recv_index, Recv_count, Recv_offset, sizeof(int), D);

  dc_check_state *send_state =
      (dc_check_state *)Mem.mymalloc_movable(&send_state, "DCcheck_send_state", nimport * sizeof(dc_check_state));
  dc_check_state *recv_state =
      (dc_check_state *)Mem.mymalloc_movable(&recv_state, "DCcheck_recv_state", nexport * sizeof(dc_check_state));

  for(int n = 0; n < nimport; n++)
    send_state[n].flags = dc_check_flags(Tp, recv_index[n], &send_state[n].ID);

  dc_check_exchange(send_state, Recv_count, Recv_offset, recv_state, Send_count, Send_offset, sizeof(dc_check_state), D);

  for(int j = 0; j < ntask; j++)
    Send_count[j] = 0;

  unsigned long long hash = 0;
  long long count = 0, drop = 0;

  for(int i = 0; i < Tp->NumGas; i++)
    {
      MyIDType owner_id;
      int owner_flags = dc_check_flags(Tp, i, &owner_id);

      for(int q = Tp->SphP[i].first_connection; q >= 0; q = DC[q].next)
        {
          dc_check_state st;

          if(DC[q].task == thistask)
            st.flags = dc_check_flags(Tp, DC[q].index, &st.ID);
          else
            st = recv_state[Send_offset[DC[q].task] + Send_count[DC[q].task]++];

          if(!(st.flags & DCCHECK_VALID))
            Terminate("connectivity check (%s): entry %d of cell %d (ID=%lld) points to task %d, index %d, which is no cell there",
                      mode == 0 ? "before the repair" : "after the repair", q, i, (long long)owner_id, DC[q].task, DC[q].index);

          if(mode == 0)
            {
              int owner_survives = (owner_flags & DCCHECK_GAS);
              int nbr_survives   = (st.flags & DCCHECK_GAS);
#if defined(REFINEMENT_MERGE_CELLS)
              /* dissolved cells are removed by domain_rearrange_particle_sequence() */
              if(owner_flags & DCCHECK_DISSOLVED)
                owner_survives = 0;
              if(st.flags & DCCHECK_DISSOLVED)
                nbr_survives = 0;
#endif
              if(owner_survives && nbr_survives)
                {
                  hash += dc_check_mix64(owner_id, st.ID);
                  count++;
                }
              else
                drop++;
            }
          else
            {
              if(!(owner_flags & DCCHECK_GAS) || (owner_flags & DCCHECK_DISSOLVED) || !(st.flags & DCCHECK_GAS) ||
                 (st.flags & DCCHECK_DISSOLVED))
                Terminate(
                    "connectivity check after the repair: entry %d of cell %d (ID=%lld, flags %d) points to ID=%lld (flags %d) "
                    "on task "
                    "%d, which is not a live gas cell",
                    q, i, (long long)owner_id, owner_flags, (long long)st.ID, st.flags, DC[q].task);

              hash += dc_check_mix64(owner_id, st.ID);
              count++;
            }

          if(q == Tp->SphP[i].last_connection)
            break;
        }
    }

  Mem.myfree_movable(recv_state);
  Mem.myfree_movable(send_state);
  Mem.myfree_movable(recv_index);
  Mem.myfree_movable(send_index);
  Mem.myfree_movable(Recv_offset);
  Mem.myfree_movable(Recv_count);
  Mem.myfree_movable(Send_offset);
  Mem.myfree_movable(Send_count);

  unsigned long long hash_tot;
  long long loc[2] = {count, drop}, glob[2];

  MPI_Allreduce(&hash, &hash_tot, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, D->Communicator); /* (sum modulo 2^64) */
  MPI_Allreduce(loc, glob, 2, MPI_LONG_LONG, MPI_SUM, D->Communicator);

  if(mode == 0)
    {
      DCCheckHashPre  = hash_tot;
      DCCheckCountPre = glob[0];
      DCCheckDropPre  = glob[1];
    }
  else
    {
      if(hash_tot != DCCheckHashPre || glob[0] != DCCheckCountPre || CountDCDropped != DCCheckDropPre)
        Terminate(
            "connectivity check failed: before the repair %lld entries to keep (hash %llx) and %lld to drop, after it %lld entries "
            "(hash %llx) and %lld dropped",
            DCCheckCountPre, DCCheckHashPre, DCCheckDropPre, glob[0], hash_tot, CountDCDropped);

      D->mpi_printf("VORONOI: connectivity check: entries %lld kept %lld dropped %lld hash ok\n", DCCheckCountPre + DCCheckDropPre,
                    glob[0], CountDCDropped);
    }
}

#if defined(DEBUG_VORONOI_CONNECTIVITY) && (DEBUG_VORONOI_CONNECTIVITY >= 2)

/*! \brief Order of the face records: ID of the cell, ID of the neighbour, periodic image of the neighbour. */
static bool dc_check_compare_face(const voronoi::dc_check_face &a, const voronoi::dc_check_face &b)
{
  if(a.owner != b.owner)
    return a.owner < b.owner;
  if(a.nbr != b.nbr)
    return a.nbr < b.nbr;
  return a.image < b.image;
}

/*! \brief Builds the reference mesh from scratch, records it and frees it, and restores the state before.
 *
 *  Called by create_mesh() before it builds the mesh that is compared. Restored are the gas particles and cells (which the
 *  mesh construction changes: drifts, smoothing lengths, volumes, ...), the whole mesh structure with its allocation factors,
 *  the state of the random number generator (used by the point location for ties), and the other members that create_mesh()
 *  changes and keeps. The drifts of the nodes of the neighbour tree are not undone:
 *  they bring a node to the present time, which the next mesh would do in the same way. All saved data are movable blocks.
 *
 *  \return void
 */
void voronoi::voronoi_check_connectivity_reference(void)
{
  double t0 = Logs.second();

  int ngas = Tp->NumGas;

  particle_data *Psave = (particle_data *)Mem.mymalloc_movable(&Psave, "DCcheck_Psave", ngas * sizeof(particle_data));
  sph_particle_data *SphPsave =
      (sph_particle_data *)Mem.mymalloc_movable(&SphPsave, "DCcheck_SphPsave", ngas * sizeof(sph_particle_data));

  for(int i = 0; i < ngas; i++)
    Psave[i] = Tp->P[i];
  memcpy(SphPsave, Tp->SphP, ngas * sizeof(sph_particle_data));

  tessellation mesh_save   = Mesh;
  int largest_nvc          = Largest_Nvc;
  int largest_n_dp_buffer  = Largest_N_DP_Buffer;
  int ngb_markervalue      = Ngb_MarkerValue;
  int max_n_dp_buffer      = MaxN_DP_Buffer;
  int n_dp_buffer          = N_DP_Buffer;
  int nadditionalpoints    = NadditionalPoints;
  int ninlist = Ninlist, maxninlist = MaxNinlist, numgasinmesh = NumGasInMesh;

  /* the point location of the mesh construction breaks ties with random numbers (voronoi_3d.cc, voronoi_2d.cc, as AREPO): the
   * state of the generator is restored after the reference mesh, so that the mesh that is compared draws the same numbers */
  size_t rng_size = gsl_rng_size(random_generator);
  char *rng_save  = (char *)Mem.mymalloc_movable(&rng_save, "DCcheck_rng_save", rng_size);
  memcpy(rng_save, gsl_rng_state(random_generator), rng_size);

  MeshFromScratch = 1;

  create_mesh(); /* records the reference (voronoi_check_connectivity_record(0)) */

  mesh_setup_exchange(); /* (free_mesh() frees the arrays allocated here) */
  free_mesh();

  MeshFromScratch = 0;

  Mesh                = mesh_save;
  Largest_Nvc         = largest_nvc;
  Largest_N_DP_Buffer = largest_n_dp_buffer;
  Ngb_MarkerValue     = ngb_markervalue;
  MaxN_DP_Buffer      = max_n_dp_buffer;
  N_DP_Buffer         = n_dp_buffer;
  NadditionalPoints   = nadditionalpoints;
  Ninlist             = ninlist;
  MaxNinlist          = maxninlist;
  NumGasInMesh        = numgasinmesh;

  for(int i = 0; i < ngas; i++)
    Tp->P[i] = Psave[i];
  memcpy(Tp->SphP, SphPsave, ngas * sizeof(sph_particle_data));

  memcpy(gsl_rng_state(random_generator), rng_save, rng_size);

  Mem.myfree_movable(rng_save);
  Mem.myfree_movable(SphPsave);
  Mem.myfree_movable(Psave);

  DCCheckCompare = 1;

  double t1 = Logs.second();

  D->mpi_printf("VORONOI: connectivity check: reference mesh from scratch built (took %g sec)\n", Logs.timediff(t0, t1));
}

/*! \brief Records the faces of the active local cells (mode 0: reference mesh), or compares them with the reference (mode 1).
 *
 *  Called by create_mesh() after the faces and volumes have been computed.
 *
 *  \param[in] mode 0 for the reference mesh, 1 for the mesh that is compared with it.
 *
 *  \return void
 */
void voronoi::voronoi_check_connectivity_record(int mode)
{
  particle_data *P        = Tp->P;
  sph_particle_data *SphP = Tp->SphP;
  point *DP               = Mesh.DP;
  face *VF                = Mesh.VF;

  /* the local index of the cell of point s, if it is the point of an active, live local cell itself (not an image) */
  auto owner_cell = [&](int s) -> int {
    if(s < 0 || DP[s].task != D->ThisTask)
      return -1;
    int i = DP[s].index;
    if(i < 0 || i >= Tp->NumGas)
      return -1;
    if(P[i].getType() != 0 || (P[i].getMass() == 0 && P[i].ID.get() == 0))
      return -1;
    if(!Tp->TimeBinSynchronized[P[i].getTimeBinHydro()])
      return -1;
    return i;
  };

  int nfaces = 0;
  long long ninfinity = 0;

  for(int k = 0; k < Mesh.Nvf; k++)
    for(int side = 0; side < 2; side++)
      {
        int s = (side == 0) ? VF[k].p1 : VF[k].p2;
        int o = (side == 0) ? VF[k].p2 : VF[k].p1;

        if(owner_cell(s) < 0)
          continue;

        if(o < 0)
          ninfinity++;
        else
          nfaces++;
      }

  dc_check_face *faces;

  if(mode == 0)
    faces = DCCheckFaces = (dc_check_face *)Mem.mymalloc_movable(&DCCheckFaces, "DCcheck_faces_ref", nfaces * sizeof(dc_check_face));
  else
    faces = (dc_check_face *)Mem.mymalloc_movable(&faces, "DCcheck_faces", nfaces * sizeof(dc_check_face));

  int n = 0;

  for(int k = 0; k < Mesh.Nvf; k++)
    for(int side = 0; side < 2; side++)
      {
        int s = (side == 0) ? VF[k].p1 : VF[k].p2;
        int o = (side == 0) ? VF[k].p2 : VF[k].p1;
        int i = owner_cell(s);

        if(i < 0 || o < 0)
          continue;

        faces[n].owner = P[i].ID.get();
        faces[n].nbr   = DP[o].ID;
        faces[n].image = DP[o].image_flags & DCCHECK_IMAGE_MASK;
        faces[n].index = i;
        faces[n].area  = VF[k].area;
        faces[n].cx    = VF[k].cx;
        faces[n].cy    = VF[k].cy;
        faces[n].cz    = VF[k].cz;
        n++;
      }

  mycxxsort(faces, faces + nfaces, dc_check_compare_face);

  if(mode == 0)
    {
      DCCheckNfaces = nfaces;

      DCCheckCell = (double *)Mem.mymalloc_movable_clear(&DCCheckCell, "DCcheck_cells_ref", 5 * Tp->NumGas * sizeof(double));

      for(int idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
        {
          int i = Tp->TimeBinsHydro.ActiveParticleList[idx];
          if(i < 0)
            continue;

          DCCheckCell[5 * i + 0] = SphP[i].Volume;
          DCCheckCell[5 * i + 1] = SphP[i].SurfaceArea;
          for(int j = 0; j < 3; j++)
            DCCheckCell[5 * i + 2 + j] = SphP[i].Center[j];
        }

      long long loc[2] = {nfaces, ninfinity}, glob[2];
      MPI_Allreduce(loc, glob, 2, MPI_LONG_LONG, MPI_SUM, D->Communicator);

      D->mpi_printf("VORONOI: connectivity check: reference mesh from scratch has %lld faces of active cells (%lld with the infinity "
                    "points)\n",
                    glob[0], glob[1]);
      return;
    }

  /* comparison */
  long long nmatch = 0, nmissing = 0, nextra = 0, nexcluded = 0, ncells = 0;
  double max_excl = 0, max_da = 0, max_dc = 0, max_dv = 0, max_dcell = 0;
  int nreport = 0;

  dc_check_face *ref = DCCheckFaces;
  int nref           = DCCheckNfaces;

  for(int a = 0, b = 0; a < nref || b < nfaces;)
    {
      int c;

      if(a >= nref)
        c = 1;
      else if(b >= nfaces)
        c = -1;
      else if(dc_check_compare_face(ref[a], faces[b]))
        c = -1;
      else if(dc_check_compare_face(faces[b], ref[a]))
        c = 1;
      else
        c = 0;

      dc_check_face *f = (c <= 0) ? &ref[a] : &faces[b];
      double surface   = DCCheckCell[5 * f->index + 1];

      if(surface <= 0)
        Terminate("connectivity check: cell %d (ID=%lld) has no surface area in the reference mesh", f->index, (long long)f->owner);

      if(c == 0)
        {
          if(ref[a].area <= DCCHECK_FACE_THRESHOLD * surface && faces[b].area <= DCCHECK_FACE_THRESHOLD * surface)
            {
              /* a face of (almost) zero area in both meshes (degenerate points): its centre is not defined */
              nexcluded++;
              max_excl = std::max<double>(max_excl, std::max<double>(ref[a].area, faces[b].area) / surface);
            }
          else
            {
              double r  = get_cell_radius(f->index);
              double dx = ref[a].cx - faces[b].cx, dy = ref[a].cy - faces[b].cy, dz = ref[a].cz - faces[b].cz;

              max_da = std::max<double>(max_da, fabs(ref[a].area - faces[b].area) / surface);
              max_dc = std::max<double>(max_dc, sqrt(dx * dx + dy * dy + dz * dz) / r);

              nmatch++;
            }
          a++;
          b++;
        }
      else
        {
          if(f->area <= DCCHECK_FACE_THRESHOLD * surface)
            {
              nexcluded++;
              max_excl = std::max<double>(max_excl, f->area / surface);
            }
          else
            {
              if(c < 0)
                nmissing++;
              else
                nextra++;

              if(nreport++ < 10)
                printf("VORONOI: connectivity check on task %d: face of cell ID=%lld with neighbour ID=%lld (image %d), area/S=%g, "
                       "only "
                       "in the %s mesh\n",
                       D->ThisTask, (long long)f->owner, (long long)f->nbr, f->image, f->area / surface,
                       c < 0 ? "reference" : "new");
            }

          if(c < 0)
            a++;
          else
            b++;
        }
    }

  for(int idx = 0; idx < Tp->TimeBinsHydro.NActiveParticles; idx++)
    {
      int i = Tp->TimeBinsHydro.ActiveParticleList[idx];
      if(i < 0)
        continue;

      if(P[i].getType() != 0 || (P[i].getMass() == 0 && P[i].ID.get() == 0))
        continue;

      double vol = DCCheckCell[5 * i + 0];

      if(vol <= 0)
        Terminate("connectivity check: cell %d (ID=%lld) has no volume in the reference mesh", i, (long long)P[i].ID.get());

      double r  = get_cell_radius(i);
      double dx = SphP[i].Center[0] - DCCheckCell[5 * i + 2];
      double dy = SphP[i].Center[1] - DCCheckCell[5 * i + 3];
      double dz = SphP[i].Center[2] - DCCheckCell[5 * i + 4];

      max_dv    = std::max<double>(max_dv, fabs(SphP[i].Volume - vol) / vol);
      max_dcell = std::max<double>(max_dcell, sqrt(dx * dx + dy * dy + dz * dz) / r);
      ncells++;
    }

  Mem.myfree_movable(faces);
  Mem.myfree_movable(DCCheckCell);
  Mem.myfree_movable(DCCheckFaces);
  DCCheckNfaces  = 0;
  DCCheckCompare = 0;

  long long loc[6] = {ncells, nmatch, nmissing, nextra, nexcluded, ninfinity}, glob[6];
  double locmax[5] = {max_excl, max_da, max_dv, max_dc, max_dcell}, globmax[5];

  MPI_Allreduce(loc, glob, 6, MPI_LONG_LONG, MPI_SUM, D->Communicator);
  MPI_Allreduce(locmax, globmax, 5, MPI_DOUBLE, MPI_MAX, D->Communicator);

  D->mpi_printf(
      "VORONOI: connectivity check: cells %lld faces %lld missing %lld extra %lld excluded %lld excluded-area-max %g max|dA|/S %g "
      "max|dV|/V %g max|dc|/r %g max|dCenter|/r %g (faces with the infinity points: %lld)\n",
      glob[0], glob[1], glob[2], glob[3], glob[4], globmax[0], globmax[1], globmax[2], globmax[3], globmax[4], glob[5]);

  if(glob[2] + glob[3] > 0)
    Terminate("connectivity check: the mesh built with the repaired list differs from the mesh built from scratch");
}

#endif /* #if defined(DEBUG_VORONOI_CONNECTIVITY) && (DEBUG_VORONOI_CONNECTIVITY >= 2) */

#endif /* #if defined(VORONOI) && defined(DEBUG_VORONOI_CONNECTIVITY) */
