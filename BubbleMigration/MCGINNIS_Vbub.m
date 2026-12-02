function Vbub = MCGINNIS_Vbub(T, S, a, y,tau,X_g)

% Inputs:
%   T - Temperature (°C)
%   S - Salinity (ppt)
%   a - Bubble radius (m)
%   y - Depth (m)
%   tau   - Interfacial surface tension (N/m)
%
% Outputs:
%   Vbub - Ascent velocity (m/s)

% Constants
P0 = 101325;       % Atmospheric pressure at surface (Pa)
g = 9.81;          % Gravitational acceleration (m/s^2)
R = 8.314;          % Universal gas constant (J/mol·K)
% Molar masses of the gases in kg/mol
M_g=[0.032,0.02802,0.04401,0.01604]; % Molecular weights of O2, N2, CO2, CH4
M_mix=sum(X_g.*M_g);

% Seawater properties
rho_w = 1000 + 0.8 * S - 0.2 * (T - 10); % Density of seawater (kg/m^3)
mu = 0.001 * (1 + 0.02 * S - 0.02 * (T - 10)); % Dynamic viscosity (Pa·s)

% Pressure at depth
P = P0 + rho_w * g * y; % Total pressure at depth (Pa)

% Gas density
Ta = T + 273.15;         % Absolute temperature (K)
rho_g = (P * M_mix) / (R * Ta); % Calculate the density of the gas mixture (kg/m³)

% Density difference
delta_rho = rho_w - rho_g;

% Bubble diameter
db = 2*a;

% Ascent velocity (Stokes flow)
ub = (g * delta_rho * db^2) / (18 * mu); % m/s

% Reynolds number
Re = (rho_w * ub * db) / mu; % Dimensionless

if 2*a<2.6E-3
    Cd = 24/Re+3/Re^0.5+0.34;
    Vbub=(4*db*g*(1-(rho_g/rho_w))/(3*Cd))^0.5;
else
    Vbub=(2*tau/(db*(rho_w+rho_g))+g*db/2)^0.5;
end
end