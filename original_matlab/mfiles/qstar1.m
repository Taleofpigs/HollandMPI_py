%***********************************************************
%
% QSTAR1.M
%
% programmer:	Neil J. Holbrook
% date:		11 July 1995
%
% subject: This m-file is used to calculate the
% saturated water vapor mixing ratio, (qstar).  This
% follows equation (4) in
%
% G. J. Holland (22 May 1995)
% "The maximum potential intensity of tropical cyclones"
% Revised for: Journal of the atmospheric sciences
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT parameter
% ----------------
% qstar		% saturated water vapor mixing ratio (vector)
%
% INPUT parameters
% ----------------
% T		% atmospheric temperature sounding (vector)
% p		% pressure levels corresponding to T (vector)
%
%***********************************************************
%
function [qstar] = qstar1(T,p);
%
% calculate the saturated water vapor mixing ratio, (qstar),
%
qstar = (3.802 ./p) .*exp(17.67 .*(T - 273.15) ./(T-29.65));
%
%***********************************************************
