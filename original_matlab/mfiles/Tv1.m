%**********************************************************
%
% TV1.M
%
% programmer:	Neil J. Holbrook
% date:		11 July 1995
%
% subject: This function is used to calculate the
% virtual temperature, (Tv), based on equation (7) in
%
% G. J. Holland (22 May 1995)
% "The maximum potential intensity of tropical cyclones"
% Revised for: Journal of the atmospheric sciences.
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% OUTPUT parameter
% ----------------
% Tv		% virtual temperature (vector)
%
% INPUT parameters
% ----------------
% Teyewall	% temperatures in the eyewall (i.e., the
%		% the first term in equation (6) described
%		% in Holland (22 May 1995)) (vector)
% q		% water vapor mixing ratio (vector)
%**************************************************************
%
function [Tv] = Tv1(Teyewall,q);
%
% calculate the virtual temperature
%
Tv = Teyewall .*(1 + 0.61 .*q);
%
%**************************************************************
