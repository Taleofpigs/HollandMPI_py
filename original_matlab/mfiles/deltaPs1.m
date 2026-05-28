%**********************************************************
%
% DELTAPS1.M
%
% programmer:	Neil J. Holbrook
% date:		11 July 1995
%
% subject: This function is used to calculate the
% hydrostatic change in surface pressure associated with
% warming aloft, cf.
%
% Hirschberg, P. A. and J. M. Fritsch (1993)
% "On understanding height tendency"
% Monthly weather review
% Vol. 121, 2646-2661.
% 
% cited in reference to equation (7) from
%
% G. J. Holland (22 May 1995)
% "The maximum potential intensity of tropical cyclones"
% Revised for: Journal of the atmospheric sciences.
%
% In terms of LaTex ...
%     deltaPs = (Ps/TvPs) \int_{Ps}^{PT} (Tv - T) dlog(p)
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT parameter
% ----------------
% deltaPs	% hydrostatic change in surface pressure
%		% associated with warming aloft
%
% INPUT parameters
% ----------------
% Tv		% virtual temperature (vector)
% Tvenv		% environmental virtual temperature (vector)
% TvPs		% virtual temperature at the surface (scalar)
% p		% pressures corresponding to vertical 
%		% levels at which T is sampled (vector)
% Ps		% updated surface pressure (scalar)
% PT		% pressure at the level of no temperature
%		% perturbation
%**************************************************************
%
function [deltaPs] = deltaPs1(Tv,Tvenv,TvPs,p,Ps,PT);
%
[n] = length(Tv);
%
% calculate the change in virtual temperature (from
% the environmental sounding virtual temperature)
%
delTv = Tv - Tvenv;
%
% calculate the hydrostatic change in surface pressure
%
logp = log(p);
dlogp = logp(1:n-1) - logp(2:n);
p1 = (p(1:n-1) + p(2:n))/2;
deltaTv = (delTv(1:n-1) + delTv(2:n))/2;
%
delPs = deltaTv .*dlogp;	% still a vector
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% identify the upper integral bound
%
[Z,I] = sort(p1);	% put in ascending order of pressure levels
Z = flipud(Z);		% put in descending order of pressure levels
ii = find(Z >= PT);	% all pressure levels below
%			% or at the level of PT
[ln] = length(ii);
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
delPs = delPs(I);	% sort delPs according to ascending pressure levels
delPs = flipud(delPs);	% Now in descending pressure order as before
delPs = delPs(1:ln);	% only integrate between surface and PT
%
deltaPs = (Ps ./TvPs) .*sum(delPs);
%
%**************************************************************
