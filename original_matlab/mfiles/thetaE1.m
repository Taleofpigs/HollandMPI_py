%******************************************************
%
% THETAE1.M
%
% programmer:	Neil Holbrook
% date:		7 July 1995
%
% subject: This m-file is used to calculate the
% equivalent potential temperature (thetaE) following
% the empirical formulation derived by Bolton (1980).
%
% cf. D. Bolton (1980)
% "The computation of equivalent potential temperature"
% Monthly weather review
% Vol. 108, 1046-1053.
%
% (This is otherwise known as the moist entropy!?)
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Aside:
% -----
% cf. Appendix D
% J. R. Holton (1992)
% "An introduction to dynamic meteorology"
% (third edition)
% Academic Press, Inc. (511pp)
%
% Derives equivalent potential temperature of a
% saturated parcel as ...
%
% thetaE = theta_d*exp(Lc*qs/(cp*T))
%	which is approximately equal to
%	   theta*exp(Lc*qs/(cp*T))
%
% where	theta_d = potential temperature of dry air
%	theta = potential temperature
%	Lc = latent heat of condensation
%	qs = saturation mixing ratio
%	cp = specific heat of dry air at constant
%		pressure
%	T = temperature
%
% NB: The above equation may also be applied to an
% unsaturated parcel provided that the temperature
% used is the temperature that the parcel would have
% if brought to saturation by an adiabatic expansion.
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
function [thetaE] = thetaE1(T,p,q,theta)
%
% calculate the equivalent potential temperature, (thetaE),
%
thetaE = theta .*exp(1000 .*q .*(1+0.81 .*q) .*(3.376 ./T - 0.00254));
%
%***********************************************************
