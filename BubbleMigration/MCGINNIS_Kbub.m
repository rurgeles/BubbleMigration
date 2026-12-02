function Kl = MCGINNIS_Kbub(y,v,a,D,bubble_type,GHSZ_top)
% Calculates the gas transfer coefficient across the bubble surface (McGinnis et al., 2006).
%
% Inputs:
%   a - Bubble radius (m)
%   v - Bubble velocity (m/s)
%   D - Diffusion coefficient (cm^2/s)
%	y - Depth (m)
%	GHSZ_top - Depth to the top of the GHSZ (m)  
%   bubble type - dirty->n=2/3 ; clean->n=1/2
% 
% Output:
%   kL - Gas transfer coefficient (cm/s)

d=2*a*100; % cm
v=v*100; % cm/s

if strcmp(bubble_type, 'clean') || y<=GHSZ_top
    n = 1/2;
elseif strcmp(bubble_type, 'dirty') && y>GHSZ_top
    n = 2/3;
end

if d<0.5
    Kl = 1.13*((v/(0.45+0.2*d))^0.5)*D^n;
elseif d>0.5 && d<1.3
    Kl=6.5*D^n;
elseif d>1.3
    Kl=6.94*d^(-1/4)*D^n;
end
end

