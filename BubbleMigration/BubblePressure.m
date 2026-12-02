function [rho_w,Phydrostatic,Pbubble] = BubblePressure(T, S, a, y, tau)
% Calculates the pressure inside a gas bubble in the ocean
%
% Inputs:
%   T     - Temperature (°C)
%   S     - Salinity (ppt)
%   a     - Bubble radius (m)
%   y     - Depth (m)
%   tau   - Interfacial surface tension (N/m)
%
% Output:
%   Pbubble - Bubble pressure (Pa)

% Constants
P0 = 101325;       % Atmospheric pressure at surface (Pa)
g = 9.81;          % Gravitational acceleration (m/s^2)

% Seawater density (approximation)
rho_w = 1000 + 0.8 * S - 0.2 * (T - 10); % kg/m^3

% Hydrostatic pressure
Phydrostatic = P0 + rho_w * g * y; % Pa

% Laplace pressure
Plaplace = 2 * tau / a; % Pa

% Total bubble pressure
Pbubble = Phydrostatic + Plaplace;
end