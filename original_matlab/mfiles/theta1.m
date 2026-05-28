%******************************************************
%
% THETA1.M
%
% programmer:	Neil Holbrook
% date:		7 July 1995
%
% subject: This function is used to calculate the 
% potential temperature, (theta).
%
% cf. J. R. Holton (1980)
% "An introduction to dynamic meteorology"
% (third edition)
% Academic Press, Inc. (511pp).
%
% "The relationship
% used is referred to as Poisson's equation, and the
% temperature, (theta), is called the potential
% temperature; theta is simply the temperature that
% a parcel of dry air at pressure, (p), and 
% temperature, (T), would have if it were expanded
% or compressed adiabatically to a standard pressure,
% (ps), usually taken to be 100kPa (1000mb).  Thus,
% every air parcel has a unique value of potential
% temperature, and this value is conserved for dry
% adiabatic motion.  Since synoptic-scale motions
% are approximately adiabatic outside regions of
% active precipitation, theta is a quasi-conserved
% quantity for such motions."
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT parameter
% ----------------
% theta	% potential temperature
%
% INPUT parameters
% ----------------
% T	% atmospheric temperature sounding (vector)
% p	% corresponding pressure levels (vector)
%
%*******************************************************
%
function [theta] = theta1(T,p);
%
% define the constants
%
ps = 1000;	% standard surface pressure (hPa or mb)
Rd = 287;	% gas constant for dry air (J/(K kg))
cp = 1004;	% specific heat of dry air at 
%		% constant pressure (J/(K kg))
%
% calculate the potential temperature
%
theta = T .*(ps ./p) .^(Rd/cp);
%
%*******************************************************
