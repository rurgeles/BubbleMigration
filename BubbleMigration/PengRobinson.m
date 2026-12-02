function Z_gas = PengRobinson(T, P, Tc, Pc, omega)
    % Calculates the Z of the gas using Peng-Robinson EOS.
    %
    % Inputs:
    %   T     - Temperature (K)
    %   P     - Pressure (Pa)
    %   Tc    - Critical temperature (K)
    %   Pc    - Critical pressure (Pa)
    %   omega - Acentric factor
    %
    % Output:
    %   Z - Gas compressibility
    
    % Universal gas constant
    R = 8.314; % J/(mol·K)
    
    % Compute a and b
    a = 0.45724 * (R^2 * Tc^2) / Pc;
    b = 0.07780 * (R * Tc) / Pc;
    
    % Reduced temperature and alpha factor
    Tr = T / Tc;
    kappa = 0.37464 + 1.54226 * omega - 0.26992 * omega^2;
    alpha = (1 + kappa * (1 - sqrt(Tr)))^2;
    a = a * alpha; % Temperature-dependent 'a'
    
    % Define coefficients for cubic equation
    A = (a * P) / (R^2 * T^2);
    B = (b * P) / (R * T);
    
    % Solve cubic equation of state: Z^3 - (1 - B)Z^2 + (A - 2B - 3B^2)Z - (AB - B^2 - B^3) = 0
    coeffs = [1, -(1 - B), A - 2*B - 3*B^2, -(A*B - B^2 - B^3)];
    Z = roots(coeffs); % Solve for Z-factors
    
    % Real root corresponding to physical state
    Z_real = Z(imag(Z) == 0); % Only real roots
    Z_gas = max(Z_real); % Assume gas phase (largest root)

end