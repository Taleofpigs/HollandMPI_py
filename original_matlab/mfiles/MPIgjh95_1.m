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
% NOTE: THIS VERSION DOES THE EYEWALL ITERATIVE LOOP
% AT EACH LEVEL IN TURN (NOT AS A VECTOR).  THE RESULTS
% ARE THE SAME AS FOR THE VECTORISED VERSION!!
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
% Only use January data
T = T(:,1) + 273.15;	% convert to Kelvin
[n] = length(T);
Ts = T(n,1);		% surface value (NEVER CHANGES)
T = T(1:n-1,1);		% 850 mb and higher in profile
p = p(1:n-1,1);		% corresponding pressures
Penv = Penv(1,1);
RH = RH(1,1);
RH = RH*ones(n-1,1);
%XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
%T = T + 273.15;		% convert temperatures to Kelvin
%
%Penv = input('Enter the environmental sea level pressure (mb)> ')
%seast = input('Do you wish to initialise with the environmental sea surface temperature [y] or [n]?> ','s')
%if seast == 'y',
%    Ts = input('Enter the environmental sea surface temperature (deg C)> ')
%    Ts = (Ts - 1) + 273.15;	% SST - 1 degree
%  else
%    ii = find(max(p));
%    ['Maximum pressure level is ',num2str(p(ii)),'hPa']
%    Ts = T(ii);	  % this will be air temperature nearest to the surface
%end
%relhum = input('Have you included a complete relative humidity profile in the atmospheric temperature sounding inputfile [y] or [n]> ','s')
%if relhum ~= 'y',
%    RH = input('Enter the initial level relative humidity (%)> ')
%    [n] = length(T);
%    RH = RH .*ones(n,1);		% vectorise the RH value
%end
%XXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXXX
%
% define the constants and variables
%
Rd = 287;
cp = 1004;
%
% calculate the virtual temperature at the surface, (TvPs),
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
  for i=1:length(p-1),
   j=0;
   absdeltheta = 1;
   while absdeltheta > 0.1,
%
    j=j+1;
%
% use convergence factor to speed up iterative process
%
    if absdeltheta < 0.1,
	thetaECstarCF = thetaECstar;
      else
	CF = 3;		% want to converge in about three iterations
	thetaECstarCF = thetaE(i) + (thetaECstar - thetaE(i))/CF;
    end
%
% update the temperature (as a function of pressure) in 
% the eyewall, (Teyewall(p)),
%
    [Teyewall(i)] = Teyewall1(Teyewall(i),p(i),thetaECstarCF,qstar(i));
%
% update the anomaly between the temperature in the eyewall
% (Teyewall), and the environmental temperature sounding, (T),
%
    deltaTeyewall(i) = Teyewall(i) - T(i);
%
% update the saturated water vapor mixing ratio, (qstar), 
%
    [qstar(i)] = qstar1(Teyewall(i),p(i));
%
% update the potential temperature, (theta),
%
    [theta(i)] = theta1(Teyewall(i),p(i));
%
% update the equivalent potential temperature, (thetaE),
%
    [thetaE(i)] = thetaE1(Teyewall(i),p(i),qstar(i),theta(i));
%
% update the iteration criteria
%
    absdeltheta = abs(thetaE(i) - thetaECstar);
    j
   end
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
'PAUSE'
pause
end
%%%%%%%%%%%% END PRESSURE ITERATIVE LOOP %%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%% END ITERATIVE PROCESS %%%%%%%%%%%%%%%%%%%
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
% calculate the maximum achievable pressure fall, (deltaPsmax),
% by applying the temperature anomaly, (deltaTeye), to
% equation (7) in Holland (1995) as
%
[Tvmax] = Tv1(Teye,qstar);
[deltaPsmax] = deltaPs1(Tvmax,Tvenv,TvPs,p,Ps,PT);
%
% calculate the maximum potential intensity, (MPI),
%
MPI = Penv + deltaPsmax
%
%****************************************************************
