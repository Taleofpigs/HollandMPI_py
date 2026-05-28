%*******************************************************
%
% TADIAB1.M
%
% programmer:	Neil J. Holbrook
% date:		11 July 1995
%
% subject: This function is used to calculate the
% adiabatic temperature increase of a subsiding parcel
% (i.e., this is the moist adiabatic lapse rate)
%
% This formulation is used for describing the moist
% adiabatic lapse rate in the eye of the tropical
% cyclone.  cf. equation (8) in
%
% G. J. Holland (22 May 1995)
% "The maximum potential intensity of tropical cyclones"
% Revised for: Journal of the atmospheric sciences
%
% quote from Holland (22 May 1995)
% "There are conflicting views of the dynamics of a
% tropical cyclone eye, which vary from a stagnant
% pool of air that has subsided only a few km along
% a dry adiabat (Malkus, 1958; Willoughby, personal
% communication 1995), to a system that is rapidly
% ventilated by inward advection aloft and mixing
% across the eyewall (Miller, 1958).  The following
% adaptation of Miller's approach provides an eye
% sounding that is consistent with either concept.  The
% eye is characterised by subsiding air, which is
% assumed to have been detrained from the top of the
% eyewall clouds, where thetaEs = thetaEenv.  Given
% the potential temperature at this detraining level,
% thetaT, we calculate the adiabatic temperature 
% increase of a subsiding parcel by
%
%   Tadiab(p) = thetaT (p/1000) ^(Rd/cp)
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT parameter
% ----------------
% Tadiab	% moist adiabatic lapse rate
%
% INPUT parameters
% ----------------
% TPT		% temperature at the detraining level (scalar)
% PT		% pressure at the detraining level (scalar)
% p		% pressure profile (vector)
%
%*************************************************************
%
function [Tadiab] = Tadiab1(TPT,PT,p);
%
% define the constants
%
Rd = 287;	% gas constant for dry air (J/(K kg))
cp = 1004;	% specific heat of dry air at constant pressure (J/(K kg))
%
% calculate the potential temperature at the detraining
% level, (thetaT),
%
[thetaT] = theta1(TPT,PT);
%
% calculate the moist adiabatic lapse rate, (Tadiab),
%
Tadiab = thetaT .*(p ./1000) .^(Rd/cp);
%
%**************************************************************
