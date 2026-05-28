%*******************************************************
%
% MPIgjh95.M
%
% programmer:	Neil J. Holbrook
% date:		28 August 1995
%
% subject: This m-file calculates the maximum potential
% intensity (MPI) using the relationships described in
%
% G. J. Holland (22 May 1995)
% "The maximum potential intensity of tropical cyclones"
% Revised for: Journal of the atmospheric sciences
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
% Holland (1995) quotes ...
%
% "The method explicitly includes an environment, an
% eyewall and an eye.  We make no assumptions on how
% air parcels converge towards, or away from the cyclone
% centre; our only interest is in the property of the
% surface air that has arrived underneath the eyewall,
% regardless of where it has come from.  The following
% assumptions are made:
%
% 1. The environment can be represented by a single
% sounding, (Tenv(p)), surface pressure, (Penv), and
% surface air temperature, (Ts);
%
% 2. The cyclone is essentially symmetric and intense
% systems include an eye with subsiding air surrounded
% by a vertical eyewall in which the saturated equivalent
% potential temperature is constant with height, and the
% effects of outer cloud regions can be neglected;
%
% 3. The surface pressure drop from the environment is
% defined hydrostatically by the temperature anomaly
% in the column above, with the level of zero
% pressure perturbation being defined by the level of
% convective equilibrium;
%
% 4. The temperature anomaly in the eyewall, or general
% cloudy region for weak systems, results from moist
% adiabatic lifting of surface air aloft, additional
% warming in the eye results from subsidence with
% entrainment from the saturated eyewall; and
%
% 5. In the eyewall, both the slope and entrainment of
% middle-level air can be neglected.
%
% Estimates are required for the surface relative
% humidity under the eyewall and the degree of entrainment
% of saturated eyewall air into the subsiding eye.
%
% We do not explicitly include the impact that spray
% and rainfall has on the surface energy budget
% (Fairall et al., 1994).

%
% METHOD
% ------
%
% 1. The surface pressure response to an initial
% redistribution of all available moist energy at the
% assumed surface relative humidity;
%
% 2. An iterative process to utilise all energy
% available from the feedback between the developing
% tropical cyclone and the ocean in the eyewall region;
% and
%
% 3. Inclusion of an eye with subsiding air and
% entrainment from the saturated eyewall for systems
% that become sufficiently intense (at least 20 hPa
% below ambient pressure)."
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PARAMETERS
%
% Main derived
% ------------
% MPI		% maximum potential intensity (hPa)
%
% Input parameters
% ----------------
% T		% atmospheric temperature sounding (vector)
% p		% pressure levels corresponding to T
% Ts		% surface air temperature from sounding (may 
%		% otherwise be initialised with sea surface 
%		% temperature) (i.e., SST - 1 degree)
% Penv		% environmental sea level pressure
% RH		% relative humidity (%)
% 
% Other basic parameters
% ----------------------
% Rd	% gas constant for dry air (J/(K kg))
% cp	% specific heat of dry air at constant pressure (J/(K kg))
% 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% T should be one of the variables in the following inputfile (vector)
inputname1 = input('Name of inputfile with the atmospheric temperature sounding (deg C)> ','s')
eval(['load ',inputname1])
%XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
%
% Calculate for all 12 months (Jan - Dec)
%
Ten = T + 273.15;		% rename the environmental temperature soundings
Pen = Penv;			% rename the environmental pressure at the surface
RHen = RH;			% rename the relative humidity
[n,nmths] = size(Ten);
p = p(1:n-1,1);			% 850 mb and higher in profile
%
for k = 1:nmths,		% commence the for k=1:nmths loop
 T = Ten(1:n-1,k);		% temperatures at 850 mb and higher in profile
 Ts = Ten(n,k);			% surface value (NEVER CHANGES)
 Penv = Pen(1,k);
 RH = RHen(1,k);
%
%XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
%
% define the constants and variables
%
Rd = 287;
cp = 1004;
%
ii = find(max(p));		% level closest to surface
RH1 = RH(ii);
%
% calculate the virtual temperature of the environmental
% sounding, (Tvenv),
%
[qenvstar] = qstar1(T,p)	% qstar of the environmental sounding
[qenv] = q1(qenvstar,RH)	% q of the environmental sounding
[Tvenv] = Tv1(T,qenv)		% Tv of the environmental sounding
%
% initialise the eyewall temperature, (Teyewall), and the surface
% pressure, (Ps), using the environmental values
%
Teyewall = T;
Ps = Penv;
%
% initialise a useless Ps1 for the while loop
%
Ps1 = Ps + 999;
%
% commence the iterative process ... convergence is assumed
% once the surface pressure is changing by less than 1hPa
%
%%%%%%%%%%%%%% COMMENCE PRESSURE ITERATIVE LOOP %%%%%%%%%%%%%%%%
i=0;
while abs(Ps1 - Ps) > 1,
i=i+1;
%
% update the saturated water vapor mixing ratio, (qstar), and
% the water vapor mixing ratio, (q), at the surface
%
[qsstar] = qstar1(Ts,Ps)	% qstar at the surface
[qs] = q1(qsstar,RH1)		% q at the surface
%
% update the temperature at the lifting condensation level, (TL),
%
[TL] = TL1(Ts,Ps,qs)	% temperature at lifting condensation
%			% level
%
% update the potential temperature, (theta), at the surface
%
[theta] = theta1(Ts,Ps)
%
% update the equivalent potential temperature, (thetaE),
% (i.e., thetaEs) at the surface
%
[thetaEs] = thetaE1(TL,Ps,qs,theta);
%
% assume the saturated equivalent potential temperature of
% the eyewall column, (thetaECstar), to be exactly equal to
% the equivalent potential temperature at the surface,
% (thetaEs), but constant with height (i.e., a vector also)
%
thetaECstar = thetaEs
%
% update the saturated water vapor mixing ratio, (qstar), and
% the water vapor mixing ratio, (q), for the profile
%
[qstar] = qstar1(Teyewall,p)
%
% update the potential temperature, (theta), for the profile
%
    [theta] = theta1(Teyewall,p)
%
% update the equivalent potential temperature, (thetaE),
% for the profile
%
[thetaE] = thetaE1(Teyewall,p,qstar,theta)
%
%%%%%%%%%%%%%%% COMMENCE Teyewall ITERATIVE sub-LOOP %%%%%%%%%%%%%%%
%
  j=0;
  index = [1];
  while size(index) > 0,
%
    j=j+1;
%
% use convergence factor to speed up iterative process
%
if j == 1,
	thetaECstarCF = thetaECstar;
  else
	CF = 3;		% want to converge in about three iterations
	thetaECstarCF = thetaE + (thetaECstar - thetaE)/CF;
end
%
% update the temperature (as a function of pressure) in 
% the eyewall, (Teyewall(p)),
%
    [Teyewall] = Teyewall1(Teyewall,p,thetaECstarCF,qstar);
%
% update the anomaly between the temperature in the eyewall
% (Teyewall), and the environmental temperature sounding, (T),
%
    deltaTeyewall = Teyewall - T;
%
% update the saturated water vapor mixing ratio, (qstar), 
%
    [qstar] = qstar1(Teyewall,p);
%
% update the potential temperature, (theta),
%
    [theta] = theta1(Teyewall,p);
%
% update the equivalent potential temperature, (thetaE),
%
    [thetaE] = thetaE1(Teyewall,p,qstar,theta);
%
% update the iteration criteria
%
  absdeltheta = abs(thetaE - thetaECstar);
  index = find(absdeltheta > 0.1);
%
    j
  end
%
%%%%%%%%%%%%%%%% END Teyewall ITERATIVE sub-LOOP %%%%%%%%%%%%%
% 
% find the level at which a saturated moist adiabat from the
% lifting condensation level in the eyewall region crosses
% environmental profile (i.e., define (PT))
% (This is the pressure level where deltaTeyewall = 0 !!)
%
% For purposes here, it is the pressure level just below
% (i.e., higher pressure) where deltaTeyewall = 0.
%
% N.B. With successive iterations, this level will move
% higher in the vertical
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
ii = find(deltaTeyewall >= 0);
if size(ii) == 0,
	'Strategy too simple for finding PT. PAUSE.'
	pause
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%
pmin = min(p(ii));	% the highest available level
PT = pmin
%
% calculate the virtual temperature at the surface, (TvPs),
%
[TvPs] = Tv1(Ts,qs)		% Tv at the surface
%
% calculate the virtual temperature profile, (Tv),
%
[Tv] = Tv1(Teyewall,qstar)
%
% calculate the hydrostatic change in surface pressure
% associated with warming aloft (Hirschberg and Fritsch, 1993),
% cf. equation (7) in Holland (1995)
%
Ps1 = Ps;		% save old Ps from previous iteration step
[deltaPs] = deltaPs1(Tv,Tvenv,TvPs,p,Ps,PT)
Ps = Penv + deltaPs	% calculate new Ps for this iteration step
%
i
%'PAUSE'
%pause
end
%%%%%%%%%%%% END PRESSURE ITERATIVE LOOP %%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%% END ITERATIVE PROCESS %%%%%%%%%%%%%%%%%%%
%
%%%%%%%%% COMMENCE EYE SUBSIDENCE WARMING %%%%%%%%%%%%%%%%%%%
%
% calculate the maximum achievable pressure fall, (deltaPsmax),
%
% if eye wall pressure fall is less than 20 hPa, no eye is
% developed
%
if(abs(deltaPs) < 20),
	deltaPsmax = deltaPs,
  else
%
%
% find the temperature value corresponding to the detraining
% level (This is the pressure level where deltaTeyewall = 0)
%
ii=find(p == PT);
TPT = Teyewall(ii);
%
% calculate the moist adiabatic lapse rate (for the adiabatic
% temperature increase of a subsiding parcel in the eye of
% the tropical cyclone), (Tadiab),
%
[Tadiab] = Tadiab1(TPT,PT,p);
%
% calculate the mixing ratio, (M), describing mixing from the
% saturated air in the eyewall with the subsiding air in
% the eye of the tropical cyclone
%
[M] = M1(Tv,TvPs,p);
%
% note: pure subsidence is maintained to the 300hPa level,
% then eyewall air (which lies along a moist adiabat) is
% mixed with the adiabatically warmed air from subsidence
% with a mixing ratio, (M), ... ** therefore set M=0 at
% pressure levels above the 300 hPa level **
%
ii=find(p < 300);
M(ii)=zeros(length(ii),1);
%
% calculate the temperature in the eye, (Teye), (cf.
% equation (11) in Holland (1995)),
%
[Teye] = Teye1(M,Tadiab,Teyewall);
%
% calculate the temperature anomaly in the eye, (deltaTeye),
% (cf. equation (11) in Holland (1995)), from the environmental
% sounding
%
deltaTeye = Teye - T;
%
% Now apply the temperature anomaly, (deltaTeye), to
% equation (7) in Holland (1995) as
%
[Tveye] = Tv1(Teye,qstar);
[deltaPseye] = deltaPs1(Tveye,Tvenv,TvPs,p,Ps,PT);
deltaPsmax = deltaPseye;
%
end
%
%%%%%%%%%%%%%%% END EYE SUBSIDENCE WARMING %%%%%%%%%%%%%%%%%%%
%
%
% calculate the maximum potential intensity, (MPI),
%
MPI(1,k) = Penv + deltaPsmax
%
end			% end the for k = 1:nmths loop
%
%****************************************************************
