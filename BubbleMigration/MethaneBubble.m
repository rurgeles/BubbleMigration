function [t,a,y,N_CH4,N_CO2,N_O2,N_N2,N_Total,dN_dt_O2,dN_dt_N2,...
    dN_dt_CH4,dN_dt_CO2,flux_CH4,flux_g,vbub] = MethaneBubble(a,y,T,S,X_g,C_g_inliquid,bubble_type,N,dt,GHSZ_top)

%% assign input parameters
R = 8.31; % universal gas law constant J/(mol K)
a=a*1E-3; % bubble radius from mm to m
Tk = T + 273.15; % temperature in degrees Kelvin
X_O2 = X_g(1); % initial molar fraction of oxygen
X_N2 = X_g(2); % initial molar fraction of nitrogen
X_CO2 = X_g(3); % initial molar fraction of C02
X_CH4 = X_g(4); % initial molar fraction of methane

%% %% Interfacial Surface Tension %%%%%%%%%%%%%%%%%%
tau=InterfacialTension(T,X_g);

%% %% internal bubble pressure %%%%%%%%%%%%%%%%%%
[~,Ph,Pb] = BubblePressure(y,T,S,a,tau);% [Pa]
% partial pressures [Pa]
Pb_O2 = X_O2*Pb;
Pb_N2 = X_N2*Pb;
Pb_CH4 = X_CH4*Pb;
Pb_CO2 = X_CO2*Pb;

%% %%%% molar quantities %%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%% Methane %%%%%%%%%%%%%%%%%%%%%%%%%
Tc = 191.15; %kelvin critical temperature
Pc = 4641000; %Pa critical pressure
w = 0.0115; %accentric factor
[Z_CH4] = PengRobinson(Tk,Pb_CH4,Tc,Pc,w);
N_CH4 = Pb_CH4*4/3*pi*a^3/R/Tk/Z_CH4;

%%%%%%%%%%%%%% Oxygen %%%%%%%%%%%%%%%%%%%%%%%%%%%
Tc = 273.15-118.6; %kelvin critical temperature
Pc = 5050000; %Pa critical pressure
w = 0.021; %accentric factor
if Pb_O2>0
    [Z_O2] = PengRobinson(Tk,Pb_O2,Tc,Pc,w);
else
    [Z_O2] = PengRobinson(Tk,Ph,Tc,Pc,w);
end
N_O2 = Pb_O2*4/3*pi.*a.^3/R/Tk/Z_O2;

%%%%%%%%%%%%%% Nitrogen %%%%%%%%%%%%%%%%%%%%%%%%
Tc = 273.15-146.9; %kelvin critical temperature
Pc = 3390000; %Pa critical pressure
w = 0.038; %accentric factor
if Pb_N2>0
    [Z_N2] = PengRobinson(Tk,Pb_N2,Tc,Pc,w);
else
    [Z_N2] = PengRobinson(Tk,Ph,Tc,Pc,w);
end
N_N2 = Pb_N2*4/3*pi.*a.^3/R/Tk/Z_N2; %mols

%%%%%%%%%%%%%%%%%%%% Carbon Dioxide %%%%%%%%%%%%%
Tc = 273.15+31.04; %kelvin critical temperature
Pc =7380000; %Pa critical pressure
w = 0.225; %accentric factor
if Pb_CO2>0
    [Z_CO2] = PengRobinson(Tk,Pb_CO2,Tc,Pc,w);
else
    [Z_CO2] = PengRobinson(Tk,Ph,Tc,Pc,w);
end
N_CO2 = Pb_CO2*4/3*pi.*a.^3/R/Tk/Z_CO2; %mols

%% prealocate some variables
t(1) = 0;
a(2:N) = 0;
N_O2(2:N) = 0;
N_N2(2:N) = 0;
N_CH4(2:N) = 0;
N_CO2(2:N) = 0;
N_Total(2:N) = 0;
dN_CH4(2:N) = 0;
dN_g(2:N) = 0;
flux_CH4(2:N) = 0;
flux_g(2:N) = 0;
y(2:N) = 0;
t(2:N) = 0;
vbub(2:N) = 0;

%% %%%%%%%%%% calculate a rate of change for the bubble %%%%%%%%%%%%%%%%
i = 1;
while i<N
    %% bubble rise speeds
    %%%%%% [REF: Zheng & Yapa 2002, McGinnis et al 2006]
    vbub(i) = MCGINNIS_Vbub(T,S,a(i),y(i),tau,X_g);
    wb=vbub(i);
    %% local aqueous concentrations in mmol/L or mol/m^3
    C_O2 = C_g_inliquid(1);
    C_N2 = C_g_inliquid(2);
    C_CO2 = C_g_inliquid(3);
    C_CH4 = C_g_inliquid(4);
    %% rates of change
    [da_dt,dN_dt_O2,dN_dt_N2,dN_dt_CH4,dN_dt_CO2,Pb_CH4(i),Pb_CO2(i),...
        Pb_N2(i),Pb_O2(i)] = radius_rateofchange(wb,a(i),y(i),X_g,T,S,...
        N_O2(i),N_N2(i),N_CH4(i),N_CO2(i),C_O2,C_N2,C_CH4,C_CO2,Z_CH4,Z_CO2,Z_N2,Z_O2,bubble_type,GHSZ_top);
    i = i + 1;
    a(i) = a(i-1) + da_dt*dt;
    N_O2(i) = N_O2(i-1) + dN_dt_O2*dt;
    N_N2(i) = N_N2(i-1) + dN_dt_N2*dt;
    N_CO2(i) = N_CO2(i-1) + dN_dt_CO2*dt;
    N_CH4(i) = Pb_CH4(i-1)*4/3*pi*a(i)^3/Z_CH4/R/Tk;
    if i == 2
        N_CH4(1) = N_CH4(2)+dN_dt_CH4;
        N_Total(1) = N_O2(1) + N_N2(1) + N_CH4(1) + N_CO2(1); % total number of moles
    end
    %%
    dN_CH4(i) = N_CH4(i-1)-N_CH4(i);
    dN_g(i) = N_CO2(i-1)-N_CO2(i)+N_O2(i-1)-N_O2(i)+N_N2(i-1)-N_N2(i);
    flux_CH4(i) = dN_CH4(i)/(4*pi*a(i)^2)/dt;
    flux_g(i) = dN_g(i)/(4*pi*a(i)^2)/dt;
    % make sure there are no negative molar concentrations
    N_O2 = max(N_O2,0);
    N_N2 = max(N_N2,0);
    N_CH4 = max(N_CH4,0);
    N_CO2 = max(N_CO2,0);
    N_Total(i)= N_O2(i) + N_N2(i) + N_CH4(i) + N_CO2(i); % total number of moles
    y(i) = y(i-1) - wb*dt;
    t(i) = t(i-1) + dt;
end
a = a(1:i)*1000; % bubble radious conversion from m back to mm
N_O2 = N_O2(1:i);
N_N2 = N_N2(1:i);
N_CH4 = N_CH4(1:i);
N_CO2 = N_CO2(1:i);
y = y(1:i);
t = t(1:i);

end
%%
