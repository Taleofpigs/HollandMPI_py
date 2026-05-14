import numpy as np
import numba as nb
import math
# import .tcphHPI_functions_inver as tcphHPI_functions
from .tcphHPI_functions_inver import *

# Constants
Rd = 287  # gas constant for dry air (J/(K kg))
cp = 1004  # specific heat capacity of air at constant pressure (J/(K kg))
RH_constant = 90  # relative humidity constant (%)

def calculate_MPI_inver(Ts, T, Penv, p):
    """
    Compute Holland-style MPI as a minimum central pressure estimate.

    This routine solves for a self-consistent storm surface pressure Ps using a fixed-point
    iteration. For each Ps guess, it constructs an eyewall temperature profile that matches
    a target saturated equivalent potential temperature (thetaECstar), then uses hydrostatic
    integration of the warm-core virtual temperature anomaly (relative to the environment)
    to update Ps. After Ps converges, it optionally constructs an eye profile and recomputes
    the final pressure deficit.

    Parameters
    ----------
    Ts : float
        Sea surface temperature (K). Internally adjusted as Ts <- Ts - 1 K following Holland.
    T : (n,) array_like
        Environmental temperature profile (K) on pressure levels `p`.
    Penv : float
        Environmental sea-level pressure (hPa or Pa; auto-detected).
    p : (n,) array_like (have to have levels <=300hPa, for p_cpt finding)
        Pressure levels (hPa or Pa; auto-detected). Will be sorted ascending (low->high pressure)
        and subset to [p_cpt, 850 hPa], where p_cpt is the cold-point in 50–300 hPa.

    Returns
    -------
    MPI : float
        Estimated minimum central pressure (hPa). (Despite the name MPI, output is pressure.)
    IFL : int
        Status flag:
          0 = OK
          1 = Eyewall thetaE iteration did not converge (inner loop maxed out)
          2 = Surface pressure iteration did not converge (outer loop maxed out)
          3 = Missing Ts or Penv
          4 = Failed to find PT (no deltaTeyewall >= 0 found)
    PO : float
        Cold-point pressure level p_cpt (hPa) used as the top boundary.
    PT : float
        Pressure (hPa) where the eyewall warm anomaly crosses zero (reference level for integration).
        NaN if not found or failed.
    """
    # -------------------------
    # 0) Input checks & units
    # -------------------------
    if np.isnan(Ts).any() or np.isnan(Penv).any():
        MPI = np.nan
        IFL = 3 #Missing data
        PO = np.nan
        PT=np.nan
        return (MPI, IFL,PO,PT)  
    if np.nanmax(p) > 2000:  # likely Pa
        p = p / 100.0
        Penv = Penv / 100.0
    # p ascending order (e.g., 50 → 1000 hPa), and keep T aligned
    order = np.argsort(p)
    p = p[order]
    T = T[order]
    # -------------------------
    # 1) Define vertical domain
    # -------------------------
    utls_mask = (p <= 300) & (p >= 50)
    p_cpt = p[utls_mask][np.argmin(T[utls_mask])]
    valid_idx = (p >= p_cpt) & (p <= 850)
    p = p[valid_idx]
    T = T[valid_idx]
    # -------------------------
    # 2) Environment & constants
    # -------------------------
    Ts = Ts - 1 #assuming input is SST
    Ten = T.copy()# temperature profile
    # Create a RH profile with the same dimensions as Ten, all set to RH_constant
    RH = np.ones_like(Ten) * RH_constant
    # Calculate virtual temperature of the environmental sounding
    qenvstar = qstar1(Ten, p)
    qenv = q1(qenvstar, RH)
    Tvenv = Tv1(Ten, qenv)
    # -------------------------
    # 3) Initialize iteration state
    # -------------------------
    Teyewall = Ten.copy()
    Ps = Penv
    Ps1 = Ps + 999

    # -------------------------
    # 4) Outer loop: fixed-point iteration for Ps
    # -------------------------
    upper_border = 200
    for i in range(upper_border):
        if np.abs(Ps1 - Ps) > 1: # smaller? end all the iteration, start calcuate the final MPI
            # Update qstar and q at the surface
            qsstar = qstar1(Ts, Ps)
            qs = q1(qsstar, RH_constant)
            # Update TL, theta, thetaE at the surface
            TL = TL1(Ts, Ps, qs)
            theta = theta1(Ts, Ps)
            thetaEs = thetaE1(TL, Ps, qs, theta)
            # Assume thetaECstar to be equal to thetaEs
            thetaECstar = thetaEs
            qstar = qstar1(Teyewall, p)
            theta = theta1(Teyewall, p)
            thetaE = thetaE1(Teyewall, p, qstar, theta)
        ################### Eyewall iterative sub-loop ###################
            index = np.array([1])
            k = 0
            dtew=list()
            tew=list()
            for j in range(500):
                if index.size > 0:
                    if k == 0:
                        thetaECstarCF = thetaECstar
                        k += 1
                    else:
                        CF = 3  # Converge in about 2 iterations
                        thetaECstarCF = thetaE + (thetaECstar - thetaE) / CF
                        Teyewall = Teyewall1(Teyewall, p, thetaECstarCF, qstar)
                        deltaTeyewall = Teyewall - Ten
                        ####
                        dtew.append(deltaTeyewall)
                        tew.append(Teyewall)
                        ####
                        qstar = qstar1(Teyewall, p)
                        theta = theta1(Teyewall, p)
                        thetaE = thetaE1(Teyewall, p, qstar, theta)
                        absdeltheta = np.abs(thetaE - thetaECstar)
                        index = np.where(absdeltheta > 0.1)[0]
                elif index.size <=0:
                    break
            else:
                # print(j)
                MPI = np.nan
                IFL = 1 #Smaller convergence fail
                PO = p_cpt
                PT=np.nan
                return (MPI, IFL,PO,PT)
################### end eyewall iteration ######
            # Find PT
            ### potential : what if it is not montonic
            ii = np.where(deltaTeyewall >= 0)[0]
            if ii.size == 0:
                MPI = np.nan
                P0 = p_cpt 
                PT = np.nan
                IFL = 4 # strategy too simple for finding PT
                return (MPI,IFL,P0,PT) # will it break the for loop as well
            if ii[0] != 0:
                idx_ = ii[0] - 1
                Ppos = p[ii[0]]
                Pneg = p[idx_]
                Tpos = deltaTeyewall[ii[0]] # should be >= 0
                Tneg = deltaTeyewall[idx_]  # should be < 0 (ideally)
                PT = zero_cross_PT(Pneg, Tneg, Ppos, Tpos)
                TvPs = Tv1(Ts, qs)
                Tv = Tv1(Teyewall, qstar) # from etc 50 hPa to 1000 hPa
                Ps1 = Ps
                deltaPs = deltaPs1(Tv, Tvenv, TvPs, p, Ps, PT) # PT is a intersting level
            else:                     
                pmin = np.min(p[ii])
                PT = pmin
                # now we need to find profile equal zero
                # Calculate Tv at the surface no chnage
                TvPs = Tv1(Ts, qs)
                # Calculate Tv profile change 
                Tv = Tv1(Teyewall, qstar)
                # Calculate hydrostatic change in surface pressure change Tv and Tvenv
                Ps1 = Ps
                deltaPs = deltaPs1(Tv, Tvenv, TvPs, p, Ps, PT)
                # print(deltaPs)
            Ps = Penv + deltaPs
                # Calculate maximum potential intensity (MPI)


        elif np.abs(Ps1 - Ps) < 1:
            if np.abs(deltaPs) < 20:
                deltaPsmax = deltaPs
            else:
                # Find TPT
                if PT in p:
                    iPT = np.where(p == PT)[0]
                    TPT = float(Teyewall[iPT])

                    # Calculate Tadiab
                else:
                    idx = np.where((p[:-1] <= PT) & (p[1:] >= PT))[0]
                    if idx.size == 0:
                        raise ValueError("PT is outside the range of p (cannot bracket).")
                    i1 = idx[0]
                    P1, P2 = p[i1], p[i1 + 1]
                    def interp_logp(x):
                        w = (np.log(PT) - np.log(P1)) / (np.log(P2) - np.log(P1))
                        return x[i1] + w * (x[i1 + 1] - x[i1])
                    TPT = interp_logp(Teyewall)        
                    # Insert PT into p and all profiles used later
                    p = np.insert(p, i1 + 1, PT)
                    Teyewall = np.insert(Teyewall, i1 + 1, TPT)
                    Tv = np.insert(Tv, i1 + 1, interp_logp(Tv))
                    Ten = np.insert(Ten, i1 + 1, interp_logp(Ten))
                    Tvenv = np.insert(Tvenv, i1 + 1, interp_logp(Tvenv))
                    qstar = np.insert(qstar, i1 + 1, interp_logp(qstar))
                Tadiab = Tadiab1(TPT, PT, p)
                # Calculate mixing ratio M
                M = M1(Tv, TvPs, p) 
                
                ii = np.where(p < 300)[0]
                M[ii] = 0
                # Calculate Teye
                Teye = Teye1(M, Tadiab, Teyewall)
                # Calculate deltaTeye
                deltaTeye = Teye - Ten
                ################## Apply deltaTeye to equation (7) in Holland (1995)
                # print("Teye:", np.shape(Teye))
                # print("qstar:", np.shape(qstar), type(qstar))
                Tveye = Tv1(Teye, qstar)
                deltaPseye = deltaPs1(Tveye, Tvenv, TvPs, p, Ps, PT)
                deltaPsmax = deltaPseye
        
            MPI = Penv + deltaPsmax
            IFL = 0
            #return (MPI,IFL)
            PO = p_cpt
            return (MPI, IFL,PO,PT)
    else:
        MPI = np.nan
        IFL = 2 # Bigger convergence fail
        PO = p_cpt
        PT=np.nan
        return (MPI, IFL,PO,PT)