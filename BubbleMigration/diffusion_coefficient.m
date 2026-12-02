function D = diffusion_coefficient(T, S)

% Diffusion coefficient of gases in cm2/s calculated using the Wilke-Chang equation
% Inputs:
% T - Temperature in Celsius
% S - Salinity in parts per thousand (ppt)

molar_volumes = [73.8,94.1,33.6,98.6];  % Molar volumes in cm^3/mol

% Temperature-dependent viscosity of water (cP) using empirical formula
viscosity_water = water_viscosity(T);  % Call to viscosity function

% Convert temperature to Kelvin
Tk = T + 273.15;

% Calculate diffusion coefficients for each gas in pure water using Wilke-Chang
D_pure = zeros(1, 4);

for i = 1:4
    % Calculate diffusion coefficient for each gas in pure water
    D_pure(i) = (7.4e-8 * Tk^1.5) / (viscosity_water * molar_volumes(i)^(0.5));
end

% Apply salinity correction (using empirical factor)
D = D_pure .* (1 - 1E-3 * S);

% Function to calculate the viscosity of water as a function of temperature
    function viscosity = water_viscosity(temp)
        % Temperature in Celsius, viscosity in centipoise (cP)
        % Empirical relation based on experimental data for water
        % Valid for temperatures between 0°C and 100°C
        if temp <= 0
            viscosity = 1.79;  % cP at 0°C
        elseif temp <= 5
            viscosity = 1.52;  % cP at 5°C
        elseif temp <= 10
            viscosity = 1.31;  % cP at 10°C
        elseif temp <= 15
            viscosity = 1.14;  % cP at 15°C
        elseif temp <= 20
            viscosity = 1.00;  % cP at 20°C
        elseif temp <= 25
            viscosity = 0.89;  % cP at 25°C (room temperature)
        elseif temp <= 30
            viscosity = 0.80;  % cP at 30°C
        elseif temp <= 35
            viscosity = 0.71;  % cP at 35°C
        elseif temp <= 40
            viscosity = 0.65;  % cP at 40°C
        elseif temp <= 45
            viscosity = 0.59;  % cP at 45°C
        elseif temp <= 50
            viscosity = 0.54;  % cP at 50°C
        else
            viscosity = 0.50;  % Approximation above 50°C
        end
    end
end
