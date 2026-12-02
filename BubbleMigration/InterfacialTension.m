function tau=InterfacialTension(T,X_g)
% Input Data
Tc_g = [154.6,126.2,304.2,190.6]; % Critical temperatures for O2, N2, CO2, CH4 in K
k_g = [0.120, 0.125,0.118,0.119,]; % Eötvös constants for O2, N2, CO2, CH4 (mN·m^-1·K^-1)
n = 1.2; % Exponent for the Guggenheim-Katayama equation

Tc_mix = sum(Tc_g.*X_g);
k_mix = sum(k_g.*X_g);

% Guggenheim-Katayama Equation
tau = k_mix * (Tc_mix - T)^n*1E-3;

end