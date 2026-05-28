%*************************************************************
%
% TL1.M
%
% programmer:	Neil J. Holbrook
% date:		11 July 1995
%
% subject: This m-file is used to calculate the
% temperature at the lifting condensation level, (TL),
% as described in equation (5) in
%
% G. J. Holland (22 May 1995)
% "The maximum potential intensity of tropical cyclones"
% Revised for: Journal of the atmospheric sciences
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT parameter
% ----------------
% TL		% temperature at the lifting condensation
%		% level (scalar)
%
% INPUT parameters
% ----------------
% T		% temperature at the initial level (surface)
%		% (scalar)
% p		% pressure at the initial level (surface) (scalar)
% q		% water vapor mixing ratio at the initial
%		% level (surface) (scalar)
%
%*************************************************************
%
function [TL] = TL1(T,p,q);
%
% calculate the temperature at the lifting condensation
% level, (TL),
%
e = p .*q ./(0.622 + q);
TL = 2840 ./(3.5 .*log(T) - log(e) - 4.805) + 55;
%
%*************************************************************
