# This module stores functions used throught tcphHPI
# Start 01/07/2024

# import numpy to use in functions
import numba as nb
import numpy as np
# The dot . represents the current package or directory context.
# 

##----------------Unit Conversions------------------
# need to be transfered into kelvin
# Input temperature in degrees Celesius
# Output temperature in kelvin
@nb.njit()
def T_oCtok (Tc):
    return (Tc+273.15)

    
# -------------- Thermodynamic Calculations----------
## Water mixing ratio, (q), as described in equation (4)
# Input
# qstart : saturated water mixing ratio (vector)
# RH : relative humidity (vector)
@nb.njit()
def q1 (qstar, RH):
    q = (RH / 100.0) * qstar
    return q

## saturated water vapor mixing ratio, in equation (4)
# Input
# T (kelvin) : atmospheric temperature sounding (vector)
# p (hPa?) : pressure levels corresponding to T (vector)
# Output
# qstar (?) 
@nb.njit()
def qstar1 (T,p):
    qstar = (3.802 / p) * np.exp(17.67 * (T - 273.15)/(T - 29.65))
    return qstar

## moist adiabatic lapse rate in the eye of the tropical cyclone, in equation (8)
# Tadiab(p) = thetaT (p/1000) ^(Rd/cp)
# Input
# TPT : temperature at the detraining level (scalar)
# PT : pressure at the detraining level (scalar)
# p : pressure profile
# Output
# Tadiab
@nb.njit()
def Tadiab1(TPT, PT, p):
    # Define the constants
    Rd = 287 # gas constant for dry air (J/(K kg))
    cp = 1004 # specific heat of dry air at constant pressure (J/ (K kg))
    #
    theta = theta1(TPT, PT)
    Tadiab = theta * (p / 1000) ** (Rd / cp)
    return Tadiab

## temperature profile in the eye of the tropical cyclone, equation (11)
# Teye = (100 - M)/100 * Tadiab + M/100 * Teyewall
#Input
# M [with pressure]: mixing ratio from saturated air in the eyewall with subsiding air in the eye
# Tadiab [with pressure]: moist adiabatic lapse rate 
# Teyewall [with pressure] # temperature in the eyewall 
@nb.njit()
def Teye1 (M, Tadiab, Teyewall):
    Teye = ((100 - M) / 100) * Tadiab + (M / 100) * Teyewall
    return Teye

## temperature in the eyewall, equation (6)
# Input
#Tew [with pressure]: temperature profile as calculated from last iteration
#thetaECstar [with pressure]: saturated equivalent potential temperature in the eyewall
#qstar [with pressure]: saturated water mixing ratio
@nb.njit()
def Teyewall1 (Tew, p, thetaECstar, qstar):
    #constant
    Rd = 287;
    cp = 1004;
    # the numerator
    num = thetaECstar * ((p / 1000) ** (Rd / cp))
    # the denominator
    den = np.exp(1000 * qstar * (1 + 0.81 * qstar)* (3.376 / Tew - 0.00254))
    # the temperature profile at the eyewall
    Teyewall = num / den
    return Teyewall

## potential temperature, referred to as Poisson's equation
#Input
# T : atmospheric temperature sounding 
# p : corresponding pressure levels
@nb.njit()
def theta1 (T,p):
    #constant
    ps = 1000 # standard surface pressure (hPa or mb)
    Rd = 287;
    cp = 1004;
    #
    theta  = T * (ps / p) ** (Rd / cp)
    return theta
## equivalent potential temperature 
# cf. D. Bolton (1980)
#Input
# T : atmospheric sounding
# p : corresponding pressure level
# q : water mixing ratio
# theta : potential temperature 
@nb.njit()
def thetaE1 (T,p,q,theta):
    thetaE = theta * np.exp(1000 * q * (1 + 0.81 * q) * (3.376 / T - 0.00254))
    return thetaE
# T should be the temperature at lifting condensition level?

## temperature at lifting condensation level, equation (5)
#Input
# T [scalar]: temperature at the initial level (surface) 
# p [scalar]: pressure at the initial level (surface)
# q [scalar]: water vapor mixing ratio at the initial level (surface)
@nb.njit()
def TL1 (T,p,q):
    # vapor pressure
    e = p * q / (0.622 + q)
    TL = 2840 / (3.5 * np.log(T) - np.log(e) - 4.805) + 55
    return TL
## virtual temperature (Tv), equation (7)
#Input 
# Teyewall : temperatures in the eyewall
# q : water mixing ration
@nb.njit()
def Tv1 (Teyewall, q):
    Tv = Teyewall * (1 + 0.61 * q)
    return Tv
@nb.njit()
def zero_cross_PT(Pneg, Tneg, Ppos, Tpos):
    """
    Find PT where T crosses 0 between (Pneg,Tneg) and (Ppos,Tpos),
    using linear interpolation in ln(p).
    Tneg and Tpos must have opposite signs (or one can be 0).
    """
    # if one is exactly zero
    if Tpos == 0:
        return float(Ppos)
    if Tneg == 0:
        return float(Pneg)

    # safety: must bracket
    if Tneg * Tpos > 0:
        return np.nan

    x1, x2 = np.log(Pneg), np.log(Ppos)
    w = (0.0 - Tneg) / (Tpos - Tneg)   # fraction from neg -> pos
    xT = x1 + w * (x2 - x1)
    return float(np.exp(xT))
## the change in virtual temperature, equation (7)
@nb.njit()
def deltaPs1_inver(Tv, Tvenv, TvPs, p, Ps, PT):
    """
    Hydrostatic surface pressure perturbation from virtual-temperature anomaly:
    deltaPs ≈ (Ps/TvPs) * ∫_{PT}^{Ps} ΔTv d(ln p)
   # order of pressure is from 1hPa to 1000hPa, ascending
    Tv, Tvenv, p: 1D arrays on the same native pressure levels (hPa)
    PT: integration top (hPa) you computed (e.g. zero-crossing level)
    delTv_PT: ΔTv at PT (if PT is defined as zero-crossing, set 0.0)
    """
    n = len(Tv) # etc from 50 - 1000 hPa
    # Calculate the change in virtual temperature (from environmental sounding)
    delTv = Tv - Tvenv # etc from 50 - 1000 hPa
    # adding pressure PT
    idx = np.where((p[:-1] <= PT) & (p[1:] >= PT))[0]
    if idx.size == 0:
        raise ValueError("PT is outside the range of p (cannot bracket).")
    i1 = idx[0]
    P1, P2 = p[i1], p[i1 + 1]
    def interp_logp(x):
        w = (np.log(PT) - np.log(P1)) / (np.log(P2) - np.log(P1))
        return x[i1] + w * (x[i1 + 1] - x[i1])
    delTv_pt = interp_logp(delTv)
    p2 = np.insert(p, i1 + 1, PT)
    delTv2 = np.insert(delTv, i1 + 1, delTv_pt)
    
    # Calculate the hydrostatic change in surface pressure
    logp = np.log(p2)
    dlogp = logp[:-1] - logp[1:]
    p1 = (p2[:-1] + p2[1:]) / 2
    deltaTv = (delTv2[:-1] + delTv2[1:]) / 2
    
    delPs = deltaTv * dlogp  # still a vector
    
    # Identify the upper integral bound
    Z = np.sort(p1)[::-1]  # Sort in descending order of pressure levels
    ii = np.where(Z >= PT)[0]  # Find indices where pressure levels are >= PT
    ln = len(ii)
    
    delPs = delPs[np.argsort(p1)][::-1]  # Sort delPs in descending pressure order
    delPs = delPs[:ln]  # Only integrate between surface and PT
    
    deltaPs = (Ps / TvPs) * np.sum(delPs)
    
    return deltaPs

@nb.njit()
def deltaPs1(Tv, Tvenv, TvPs, p, Ps, PT):
    n = len(Tv)
    
    # Calculate the change in virtual temperature (from environmental sounding)
    delTv = Tv - Tvenv
    
    # Calculate the hydrostatic change in surface pressure
    logp = np.log(p)
    dlogp = logp[:-1] - logp[1:]
    p1 = (p[:-1] + p[1:]) / 2
    deltaTv = (delTv[:-1] + delTv[1:]) / 2
    
    delPs = deltaTv * dlogp  # still a vector
    
    # Identify the upper integral bound
    Z = np.sort(p1)[::-1]  # Sort in descending order of pressure levels
    ii = np.where(Z >= PT)[0]  # Find indices where pressure levels are >= PT
    ln = len(ii)
    
    delPs = delPs[np.argsort(p1)][::-1]  # Sort delPs in descending pressure order
    delPs = delPs[:ln]  # Only integrate between surface and PT
    
    deltaPs = (Ps / TvPs) * np.sum(delPs)
    
    return deltaPs
    
## Calculate mixing ratio between saturated air in the eyewall
# with subsiding air in the eye of a tropical cyclone

@nb.njit()
def M1(Tv, TvPs, p):
    # Define constants
    Rd = 287  # gas constant for dry air (J/(K kg))
    g = 9.81  # gravity at sea level (m/s^2)

    # Calculate the mean virtual temperature of each of the layers, Tvbar
    Tvbar = (Tv + TvPs) / 2

    # Calculate z, i.e., the height (km) of the relevant pressure level (p) above the 1000hPa level
    z = (Rd * Tvbar / (1000 * g)) * np.log(1000 / p)

    # Calculate the mixing ratio, M
    M = 100 - 3.5 * z - 0.5 * z ** 2

    return M

    