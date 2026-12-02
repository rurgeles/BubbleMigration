function[da_dt,dN_dt_O2,dN_dt_N2,dN_dt_CH4,dN_dt_CO2,Pb_CH4,Pb_CO2,...
    Pb_N2,Pb_O2] = radius_rateofchange(wb,a,y,X_g,T,S,N_O2,N_N2,...
    N_CH4,N_CO2,C_O2,C_N2,C_CH4,C_CO2,Z_CH4,Z_CO2,Z_N2,Z_O2,bubble_type,GHSZ_top)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% calculate new bubble radius rate of change
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%INPUTS%%%%%
% wb - rise velocity - m/s
% a - bubble radius - m
% y - depth - m
% T - Temp - Celsius
% S - Salinity - ppt
% N_gas - # of moles of gas constituent in bubble
% C_gas - Aqueous Concentration of gas constituent - mmol/L

%%%%OUTPUTS%%%%
% da_dt = rate of change of bubble radius (w.r.t. time)
% dN_dt_GAS = rate of change of # of moles of gas constiuent (w.r.t time)
%%
R = 8.3145; % universal gas law constant J/(mol K)
g = 9.81; % gravity constant
Tk = T+273;
%%
%%%% INTERFACIAL SURFACE TENSION %%%%
tau=InterfacialTension(T,X_g);
%%%% internal bubble pressure %%%%
[rho_w,~,Pb] = BubblePressure(T, S, a, y, tau); % [Pa]
%%%% TOTAL # OF MOLS %%%%
N_total = N_O2 + N_N2 + N_CH4 + N_CO2; %mols
%%%% calculate individual molar concentrations %%%%
X_O2 = N_O2./N_total; % initial molar fraction of oxygen
X_N2 = N_N2./N_total; % initial molar fraction of nitrogen
X_CH4 = N_CH4./N_total; % initial molar fraction of nitrogen
X_CO2 = N_CO2./N_total; % initial molar fraction of nitrogen
% New rate of change for the gases partial pressures
Pb_O2 = X_O2.*Pb;
Pb_N2 = X_N2.*Pb;
Pb_CH4 = X_CH4.*Pb;
Pb_CO2 = X_CO2.*Pb;

%% Henry's Law constants (m^3 Pa)/mol
%%%% METHANE %%%%%
H_CH4= HenrysLawCH4(T,S,Pb_CH4);
% %%%% OXYGEN %%%%
% Henry'sconstant for O2 see Weiss 1970
H_O2 = 2.125-0.05021*T+5.77e-4*T^2; %mol/(m^3*bar) from Wuest et al 1974
H_O2 = 1/H_O2*1e5; %(m^3*bar)/mol converted to (m^3*Pa)/mol
% % %%%% NITROGEN %%%%
H_N2 = 1.042-0.0245*T+3.171e-4*T^2; %mol/(m^3*bar) from Wuest et al 1974
H_N2 = 1/H_N2*1e5; %(m^3*bar)/mol converted to (m^3*Pa)/mol
% % %%%% CO2 %%%%
H_CO2 = 1/3.3e-4; % Henry'sconstant for CO2 see Weiss 1970
%% Diffusion Coefficients in [cm2/s]
D_g = diffusion_coefficient(T, S);
D_O2=D_g(1);
D_N2=D_g(2);
D_CO2=D_g(3);
D_CH4=D_g(4);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% individual gas transfer rates
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
[ kbub_CH4 ] = MCGINNIS_Kbub(y,wb,a,D_CH4,bubble_type,GHSZ_top)/100; %[cm/s] converted to [m/s]
[ kbub_CO2 ] = MCGINNIS_Kbub(y,wb,a,D_CO2,bubble_type,GHSZ_top)/100; %[cm/s] converted to [m/s]
[ kbub_N2 ] = MCGINNIS_Kbub(y,wb,a,D_O2,bubble_type,GHSZ_top)/100; %[cm/s] converted to [m/s]
[ kbub_O2 ] = MCGINNIS_Kbub(y,wb,a,D_N2,bubble_type,GHSZ_top)/100; %[cm/s] converted to [m/s]
%% % rate of change of gas inside bubble
dN_dt_O2 = kbub_O2*4*pi.*a.^2.*(C_O2-Pb_O2/H_O2);
dN_dt_N2 = kbub_N2*4*pi.*a.^2.*(C_N2-Pb_N2/H_N2);
dN_dt_CH4 = kbub_CH4*4*pi.*a.^2.*(C_CH4-Pb_CH4/H_CH4);
dN_dt_CO2 = kbub_CO2*4*pi.*a.^2.*(C_CO2-Pb_CO2/H_CO2);
%% total rate of change of gas in the bubble
dN_dt_CH4_p = R*Tk*dN_dt_CH4*Z_CH4;
dN_dt_CO2_p = R*Tk*dN_dt_CO2*Z_CO2;
dN_dt_N2_p = R*Tk*dN_dt_N2*Z_N2;
dN_dt_O2_p = R*Tk*dN_dt_O2*Z_O2;
dN_dt = dN_dt_CH4_p + (dN_dt_O2_p + dN_dt_N2_p + dN_dt_CO2_p);
%% new rate of change of bubble radius
dz_dt = -wb; %m/s % z is defined positive downwards, a bubble rising upward should get larger with increasing hydrostatic pressure
da_dt = (dN_dt - 4/3*pi*a.^3.*rho_w*g.*dz_dt )./(4*pi*a.^2.*Pb-8/3*pi*a*tau);