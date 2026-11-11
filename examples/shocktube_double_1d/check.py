""" check.py of shocktube_double_1d

Checks the periodic double shock tube (see create.py and README.md) against the exact solution of shocktube_1d.

Each half of the box holds one Riemann problem of shocktube_1d until t = 5.7. The cells of a half are mapped onto
the coordinates of shocktube_1d (right half: x' = x - 20; left half: x' = 20 - x and v' = -v, i.e. its mirror image)
and checked with the three functions of AREPO's examples/shocktube_1d/check.py, which are copied below unchanged
(apart from AREPO's np.float -> float for NumPy 2), including their tolerances. Each half has 128 cells, as
shocktube_1d.

In addition, the totals of mass, momentum and energy are checked: the box is periodic and there is no gravity, so
they must be conserved to round-off. The total momentum is zero by symmetry; it is measured relative to the sum of
the absolute momenta of the cells.

usage: python3 check.py <simulation directory> [True|False (plots)]
"""

import sys
import os
import numpy as np
import h5py

from Riemann import *  ## exact Riemann solver of AREPO's examples/shocktube_1d

makeplots = True
if len(sys.argv) > 2:
    makeplots = sys.argv[2] == "True"

if makeplots:
    import matplotlib.pyplot as plt
    plt.rcParams['text.usetex'] = True

## tolerance for the conservation of mass, momentum and energy (round-off of a sum over 256 cells and ~10^3 steps)
ConservationTolerance = 1e-12

## ------------------------------------------------------------------------------------------------------------------
## the following functions are copied from AREPO's examples/shocktube_1d/check.py (commit 351aa81)
## ------------------------------------------------------------------------------------------------------------------

def CheckL1Error(Pos, W, W_L, W_R, gamma, position_0, time):
    """
    Compare the hydrodynamical quantities of the simulation with the exact 
    solution of the Riemann problem, calculate the L1 error and check whether
    avarge L1 error is acceptable
    
    \param[in] Pos: shape (n,) array with 1d positions
    \param[in] W: shape (n,3) array with density, velocity and pressure of each cell
    \param[in] W_L: shape (3,) array with left initial condition state (density, velocity and pressure)
    \param[in] W_R: shape (3,) array with right initial condition state (density, velocity and pressure)
    \param[in] gamma: adiabatic index of gas
    \param[in] position_0: initial position of discontinuity
    \param[in] time: time of snapshot data
    
    \return status: zero if everything is within tolerances, otherwise 1
    """
    xx, W_exact, PosOfCharacteristics = RiemannProblem(Pos, position_0, W_L, W_R, gamma, time)
    
    norm = np.abs(W_exact)
    norm[:,1] = 1 ## use absolute error in velocity component
    
    ## calculate L1 norm
    delta = np.abs(W_exact - W) / norm
    L1 = np.average(delta, axis=0)
    
    ## tolarance value; found empirically, fist order convergence!
    L1MaxAllowed = 2.0 / float(Pos.shape[0])
    
    if np.any(L1 > L1MaxAllowed):
        print("CheckL1Error: ERROR: L1 error too large: %g %g %g; tolerance %g"% (L1[0], L1[1], L1[2], L1MaxAllowed) )
        return 1
    else:
        print("CheckL1Error: L1 error fine: %g %g %g; tolerance %g"% (L1[0], L1[1], L1[2], L1MaxAllowed) )
        return 0


def CheckTotalVariation(Pos, W, W_L, W_R, gamma, position_0, time):
    """
    Compare the total variation in simulation quantities with the total 
    variation in the analytic solution of the Riemann problem
    
    \param[in] Pos: shape (n,) array with 1d positions
    \param[in] W: shape (n,3) array with density, velocity and pressure of each cell
    \param[in] W_L: shape (3,) array with left initial condition state (density, velocity and pressure)
    \param[in] W_R: shape (3,) array with right initial condition state (density, velocity and pressure)
    \param[in] gamma: adiabatic index of gas
    \param[in] position_0: initial position of discontinuity
    \param[in] time: time of snapshot data
    
    \return status: zero if everything is within tolerances, otherwise 1
    """
    xx, W_exact, PosOfCharacteristics = RiemannProblem(Pos, position_0, W_L, W_R, gamma, time)
    
    TotalVariationSim = np.zeros(3)
    TotalVariationExact = np.zeros(3)
    
    i_sorted = np.argsort(Pos) ## sorted by position
    dW = W[i_sorted[1:],:] - W[i_sorted[:-1],:] ## difference of neighbouring cells
    dW_exact = W_exact[i_sorted[1:],:] - W_exact[i_sorted[:-1],:]

    for i in np.arange(3):  
        i1_pos,  = np.where(dW[:,i] >= 0)
        i1_neg,  = np.where(dW[:,i] < 0) 
        TotalVariationSim[i] = np.sum(dW[i1_pos, i], axis=0) - np.sum(dW[i1_neg, i])
        TotalVariationExact[i] = np.sum(dW_exact[i1_pos, i], axis=0) - np.sum(dW_exact[i1_neg, i])
        
    MaxRatioAllowed = 1.01
    if np.any( TotalVariationSim / TotalVariationExact > MaxRatioAllowed):
        print("CheckTotalVariation: ERROR: TotalVariation Sim/Exact: %g %g %g, tolerance: %g" % (TotalVariationSim[0] / TotalVariationExact[0], TotalVariationSim[1] / TotalVariationExact[1], TotalVariationSim[2] / TotalVariationExact[2], MaxRatioAllowed) )
        return 1, TotalVariationSim / TotalVariationExact
    else:
        print("CheckTotalVariation: TotalVariation Sim/Exact fine: %g %g %g, tolerance: %g" % (TotalVariationSim[0] / TotalVariationExact[0], TotalVariationSim[1] / TotalVariationExact[1], TotalVariationSim[2] / TotalVariationExact[2], MaxRatioAllowed) )
        return 0, TotalVariationSim / TotalVariationExact


def CheckWidthOfDiscontinuities(Pos, W, W_L, W_R, gamma, position_0, time):
    """
    Measure the width of the fluid discontinuities in simulation quantities 
    to assess the numerical diffusivity of the scheme
    
    \param[in] Pos: shape (n,) array with 1d positions
    \param[in] W: shape (n,3) array with density, velocity and pressure of each cell
    \param[in] W_L: shape (3,) array with left initial condition state (density, velocity and pressure)
    \param[in] W_R: shape (3,) array with right initial condition state (density, velocity and pressure)
    \param[in] gamma: adiabatic index of gas
    \param[in] position_0: initial position of discontinuity
    \param[in] time: time of snapshot data
    
    \return status: zero if everything is within tolerances, otherwise 1
    """
    xx, W_exact, PosOfCharacteristics = RiemannProblem(Pos, position_0, W_L, W_R, gamma, time)
    
    jump_per_cell_list = np.zeros(5)
    for i, pos_char in enumerate(PosOfCharacteristics):
        ReturnFlag = 0
        ## PosOfCharacteristics will give different values in index 0 and 1 (3 and 4) 
        ## if it is a rarefaction; in this case, don't check, otherwise do check
        if i == 1 or i == 4:
            continue
        if i == 0 or i == 3:
            if PosOfCharacteristics[i] != PosOfCharacteristics[i+1]:
                continue

        ## get hydrodynamic states left and right of jump
        xx = np.array( [10.0+pos_char-1e-3, 10.0+pos_char+1e-3] )
        xx, W_exact, dummy = RiemannProblem(xx, 10.0, W_L, W_R, gamma, time)

        ## get threshold values to measure how many cells are within this interval
        jump = W_exact[1,:] - W_exact[0,:]
        percentiles = np.array([W_exact[0,:] + 0.05 * jump, W_exact[0,:] + 0.95 * jump])
        percentile_05 = np.min( percentiles, axis=0 )
        percentile_95 = np.max( percentiles, axis=0 )
        i_sorted = np.argsort( np.abs(Pos-pos_char-position_0) )
        
        i_low = np.full(3, i_sorted[0], dtype=np.int32)
        i_high = np.full(3, i_sorted[0], dtype=np.int32)
        max_jump_per_cell  = np.zeros(3, dtype=np.float64)
        
        ## check by how many cells 5th to 95th percentile of jump are sampled
        for j in np.arange(3):
            while W[i_low[j],j] > percentile_05[j] and W[i_low[j],j] < percentile_95[j]:
                i_low[j] -= 1
            while W[i_low[j],j] > percentile_05[j] and W[i_low[j],j] < percentile_95[j]:
                i_high[j] += 1
        
            # max fractional change between two cells
            jump_cells = np.arange(np.min((i_low[j], i_high[j])), np.max((i_low[j], i_high[j]))+2)
            dW = W[jump_cells, j]-W[jump_cells-1, j]
            max_jump_per_cell[j] = np.max( dW / jump[j])
        
        ## sufficient for exact Riemann solver
        MaxNumerOfCells = 4
        
        
        if(i == 2):
            print("CheckWidthOfDiscontinuities: density jump at contact discontinuity resolved by %d cells (5th to 95th precentile), tolerance: %d" \
                  % (i_high[0]-i_low[0], MaxNumerOfCells) )
            print("Contact density jump %g percent per cell"%(max_jump_per_cell[0]*100))
        else:
            print("CheckWidthOfDiscontinuities: density, velocity and pressure jump at shock resolved by %d, %d and %d cells (5th to 95th precentile), tolerance: %d" \
                  % (i_high[0]-i_low[0], i_high[1]-i_low[1], i_high[2]-i_low[2], MaxNumerOfCells) )
            print("Shock jump %g %g %g percent per cell"%(max_jump_per_cell[0]*100, max_jump_per_cell[1]*100, max_jump_per_cell[2]*100))
        if np.any(i_high-i_low > MaxNumerOfCells):
            print("CheckWidthOfDiscontinuities: ERROR: discontinuity too wide!")
            ReturnFlag += 1
        jump_per_cell_list[i] = max_jump_per_cell[0] #only record density jump
    return ReturnFlag, jump_per_cell_list

## ------------------------------------------------------------------------------------------------------------------
## end of the functions copied from AREPO
## ------------------------------------------------------------------------------------------------------------------


def PlotSimulationData(Pos, W, W_L, W_R, gamma, time, simulation_directory, i_file):
    """ density, velocity and pressure of the whole box, with the exact solution """
    xx = np.linspace(0.0, Boxsize, 2000)
    W_exact = ExactSolution(xx, W_L, W_R, gamma, time)
    fig, ax = plt.subplots(3, sharex=True, figsize=np.array([6.9, 5.0]))
    fig.subplots_adjust(left=0.13, bottom=0.1, right=0.98, top=0.98)
    labels = [r"density", r"velocity", r"pressure"]
    for k in range(3):
        ax[k].plot(xx, W_exact[:, k], color="k", lw=0.7, label="Exact solution")
        ax[k].plot(Pos, W[:, k], '+r', label="cells")
        ax[k].set_ylabel(labels[k])
    ax[0].legend(loc='upper right', frameon=False, fontsize=8)
    ax[2].set_xlabel(r"pos")
    ax[2].set_xlim([0, Boxsize])
    if not os.path.exists(simulation_directory + "/plots"):
        os.mkdir(simulation_directory + "/plots")
    fig.savefig(simulation_directory + "/plots/figure_%03d.pdf" % (i_file))
    plt.close(fig)


def ExactSolution(x, W_L, W_R, gamma, time):
    """ exact solution in the whole box (valid while the two wave systems are apart, t < 5.7) """
    W = np.zeros((len(x), 3))
    right = x >= 20.0
    if time > 0:
        xr, Wr, dummy = RiemannProblem(x[right] - 20.0, position_0, W_L, W_R, gamma, time)
        xl, Wl, dummy = RiemannProblem(20.0 - x[~right], position_0, W_L, W_R, gamma, time)
        Wl[:, 1] *= -1
        W[right], W[~right] = Wr, Wl
    else:
        W[:] = W_R
        W[(x > 10.0) & (x < 30.0)] = W_L
    return W


simulation_directory = str(sys.argv[1])
print("shocktube_double_1d: checking simulation output in directory " + simulation_directory)

## parameters of the problem (as in create.py)
gamma = 1.4
Boxsize = 40.0
W_L = np.array([1.0, 0.0, 1.0])    ## density, velocity, pressure (high state)
W_R = np.array([0.125, 0.0, 0.1])  ## low state
position_0 = 10.0                  ## discontinuity in the coordinates of shocktube_1d

ReturnFlag = 0
totals0 = None
i_file = -1
while True:
    i_file += 1
    filename = simulation_directory + "/output/snap_%03d.hdf5" % (i_file)
    try:
        data = h5py.File(filename, "r")
    except Exception:
        break
    print("analyzing " + filename)

    time = float(data["Header"].attrs["Time"])
    position = np.array(data["PartType0"]["Coordinates"], dtype=np.float64)[:, 0]
    density = np.array(data["PartType0"]["Density"], dtype=np.float64)
    vel = np.array(data["PartType0"]["Velocities"], dtype=np.float64)[:, 0]
    mass = np.array(data["PartType0"]["Masses"], dtype=np.float64)
    internalEnergy = np.array(data["PartType0"]["InternalEnergy"], dtype=np.float64)
    pressure = (gamma - 1.0) * internalEnergy * density

    ## conservation
    totals = np.array([mass.sum(), (mass * vel).sum(), (mass * (internalEnergy + 0.5 * vel**2)).sum()])
    if totals0 is None:
        totals0 = totals
    momscale = np.abs(mass * vel).sum()
    dmass = abs(totals[0] - totals0[0]) / totals0[0]
    dmom = abs(totals[1]) / momscale if momscale > 0 else abs(totals[1])
    dener = abs(totals[2] - totals0[2]) / totals0[2]
    flag = int(dmass > ConservationTolerance or dmom > ConservationTolerance or dener > ConservationTolerance)
    print("Conservation: relative change of mass %g, total momentum / sum |p| %g, relative change of energy %g; tolerance %g%s"
          % (dmass, dmom, dener, ConservationTolerance, " ERROR" if flag else ""))
    ReturnFlag += flag

    if makeplots:
        order = np.argsort(position)
        W = np.array([density, vel, pressure]).T
        PlotSimulationData(position[order], W[order], W_L, W_R, gamma, time, simulation_directory, i_file)

    if time == 0:
        continue

    ## the two halves, in the coordinates of shocktube_1d and ordered by position
    for half in ("right", "left"):
        if half == "right":
            sel = position >= 20.0
            x = position[sel] - 20.0
            v = vel[sel]
        else:
            sel = position < 20.0
            x = 20.0 - position[sel]
            v = -vel[sel]
        order = np.argsort(x)
        x = x[order]
        W = np.array([density[sel][order], v[order], pressure[sel][order]], dtype=np.float64).T
        print("%s half (%d cells), t=%g:" % (half, len(x), time))
        ReturnFlag += CheckL1Error(x, W, W_L, W_R, gamma, position_0, time)
        flag, tv = CheckTotalVariation(x, W, W_L, W_R, gamma, position_0, time)
        ReturnFlag += flag
        flag, jumps = CheckWidthOfDiscontinuities(x, W, W_L, W_R, gamma, position_0, time)
        ReturnFlag += flag

if i_file == 0:
    print("no snapshots found")
    ReturnFlag += 1

if ReturnFlag == 0:
    print("check.py: success!")
else:
    print("check.py: failed!")

sys.exit(ReturnFlag)
