%*******************************************************
%
% Teyewall1.M
%
% programmer:	Neil J. Holbrook
% date:		11 July 1995
%
% subject: This function is used to calculate the
% temperature in the eyewall of a tropical cyclone
% based on equation (6) given in
%
% G. J. Holland (22 May 1995)
% "The maximum potential intensity of tropical cyclones"
% Revised for: Journal of the atmospheric sciences"
% 
% It is the first term in equation (6)
%
%*******************************************************
% OUTPUT parameter
% ----------------
% Teyewall	% vector containing the temperature values
%		% for a vertical profile in the eyewall
%
% INPUT parameters
% ----------------
%
% Tew(p)	% temperature profile in the eyewall as
%		% calculated from last iteration (vector)
% p		% pressure levels (vector)
% thetaECstar	% saturated equivalent potential
%		% temperature in the eyewall (vector)
% qstar		% saturated water vapor mixing ratio (vector)
% 
% Other parameters
% ----------------
% Rd	% gas constant for dry air (J/(K kg))
% cp	% specific heat of dry air at constant pressure (J/(K kg))
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
function [Teyewall] = Teyewall1(Tew,p,thetaECstar,qstar);
%
% define the constants
%
Rd = 287;
cp = 1004;
%
% calculate the numerator
%
num = thetaECstar .*((p ./1000) .^(Rd/cp));
%
% calculate the denominator
%
den = exp(1000 .*qstar .*(1+0.81 .*qstar) .*(3.376 ./Tew-0.00254));
%
% calculate the temperature profile at the eyewall
%
Teyewall = num ./den;
%
%****************************************************************
