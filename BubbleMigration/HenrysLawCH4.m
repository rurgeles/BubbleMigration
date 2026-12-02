function Hc = HenrysLawCH4(T, S, P)
    % Computes Henry's constant for methane in water as a function of 
    % temperature, salinity, and pressure, in m^3·Pa/mol.

% Inputs:
    %   T - Temperature in °C
    %   S - Salinity in ppt 
    %   P - Pressure in atm (absolute pressure)
    %
    % Output:
    %   Hc - Henry's constant for methane (m^3·Pa/mol)
    
    % Constants
    R = 8.314;             % Universal gas constant (J/mol·K)
    T0 = 298.15;           % Reference temperature (25°C = 298.15 K)
    Hc_0 = 714;            % Henry's constant in pure water at 25°C (mol/L·atm)
    delta_H = -19000;      % Enthalpy of solution (J/mol) for methane in water
    ks = 0.03;             % Salting-out coefficient for methane in seawater (approx.)

    % Convert T to Kelvin
    T_K = T + 273.15;  % Temperature in Kelvin
    
    % Temperature correction for Henry's constant (from Van't Hoff)
    Hc_T = Hc_0 * exp(delta_H / R * (1/T_K - 1/T0)); % Henry's constant at T
    
    % Salinity correction (Salting-out effect)
    Hc_S = Hc_T * exp(ks * S); % Corrected for salinity
    
    % Pressure correction (assumes that Hc increases linearly with pressure)
    Hc = Hc_S * P / 101325; % Convert to m^3·Pa/mol

end
    