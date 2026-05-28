%*********************************************************
%
% TEYE1.M
%
% programmer:	Neil J. Holbrook
% date:		11 July 1995
%
% subject: This function is used to calculate the
% temperature profile in the eye of a tropical cyclone.
% cf. equation (11) in
%
% G. J. Holland (22 May 1995)
% "The maximum potential intensity of tropical cyclones"
% Revised for: Journal of the atmospheric sciences
%
%   Teye = (100 - M)/100 * Tadiab + M/100 * Teyewall
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT parameter
% ----------------
% Teye(p)	% temperature profile in the eye of the
%		% tropical cyclone as a function of
%		% pressure (vector)
%
% INPUT parameters
% ----------------
% M(p)		% mixing ratio from saturated air in the
%		% eyewall with subsiding air in the eye 
%		% as a function of pressure (i.e., z) (vector)
% Tadiab(p)	% moist adiabatic lapse rate as a function
%		% of pressure (vector)
% Teyewall(p)	% temperature in the eyewall as a function
%		% of pressure (vector)
%
%**************************************************************
%
function [Teye] = Teye1(M,Tadiab,Teyewall);
%
% calculate the temperature profile in the eye, (Teye),
%
Teye = ((100 - M) ./100) .*Tadiab + (M ./100) .*Teyewall;
%
%**************************************************************
