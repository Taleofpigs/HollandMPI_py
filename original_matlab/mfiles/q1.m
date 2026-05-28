%******************************************************
%
% Q1.M
%
% programmer:	Neil J. Holbrook
% date:		11 July 1995
%
% subject: This m-file is used to calculate the
% water vapor mixing ratio, (q), as described in 
% equation (4) of
%
% G. J. Holland (22 May 1995)
% "The maximum potential intensity of tropical cyclones"
% Revised for: Journal of the atmospheric sciences
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT parameter
% ----------------
% q		% water vapor mixing ratio (vector)
%
% INPUT parameters
% ----------------
% qstar		% saturated water vapor mixing ratio (vector)
% RH		% relative humidity (vector)
%
%***********************************************************
%
function [q] = q1(qstar,RH);
%
% calculate the water vapor mixing ratio, (q),
%
q = (RH ./100) .*qstar;
%
%***********************************************************
