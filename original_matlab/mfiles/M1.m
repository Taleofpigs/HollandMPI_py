%*******************************************************
%
% M1.M
%
% programmer:	Neil J. Holbrook
% date:		11 July 1995
%
% subject: This function is used to calculate the mixing
% ratio used to describe mixing from the saturated air
% in the eyewall with the subsiding air in the eye of
% a tropical cyclone.  The relationship is given as
% equation (9) in
%
% G. J. Holland (22 May 1995)
% "The maximum potential intensity of tropical cyclones"
% Revised for: Journal of the atmospheric sciences
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% quote in Holland (22 May 1995)
% "Subsiding air in the eye also is subject to mixing
% from the saturated air in the eyewall.  To simulate
% this we use an adaptation of the relationship from
% Miller (1958) for the proportion of saturated air
% mixed into the eye.  Pure subsidence is maintained to
% the 300hPa level, then eyewall air (which lies along
% a moist adiabat) is mixed with the adiabatically warmed
% air from subsidence with a mixing ratio of:
%
%     M = 100 - 3.5 z - 0.5 z^2
%
% where (z) is the height (km) of the relevant pressure
% level, (p), above the 1000hPa level,
%
%     z = (Rd Tvbar / (1000 g)) log(1000/p)
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT parameter
% ----------------
% M	% mixing ratio between saturated air in the eyewall
%	% with subsiding air in the eye of a tropical cyclone
%	% (vector)
%
% INPUT parameters
% ----------------
% Tv	% virtual temperature profile (vector)
% TvPs	% virtual temperature at the surface (scalar)
% p	% pressure levels corresponding to Tv (vector)
%
%*************************************************************
%
function [M] = M1(Tv,TvPs,p);
%
% define the constants
%
Rd = 287;	% gas constant for dry air (J/(K kg))
g = 9.81;	% gravity at sea level (m/s^2)
%
% calculate the mean virtual temperature of each of the layers,
% (Tvbar),
% 
%Tvbar = mean(Tv);
Tvbar = (Tv + TvPs) ./2;
%
% calculate (z), i.e., the height (km) of the relevant
% pressure level, (p), above the 1000hPa level for the
% mixing ratio
%
z = (Rd .*Tvbar ./(1000*g)) .*log(1000 ./p);
%
% calculate the mixing ratio, (M),
%
M = 100 - 3.5 .*z - 0.5 .*z .^2;
%
%*************************************************************
