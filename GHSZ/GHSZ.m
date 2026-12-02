clc
clearvars

% DATA PREPARATION
T_sf = 1;% Temperature at seafloor [o^C] 
T_sl = 2;% Temperature at sealevel [o^C]
S=3.4;% salinity of water [wt%]
TG_sc= 0.03; % [o^C/m] Sediment column thermal gradient 
mwd = 300;% Depth of the seafloor [m]
g=9.81;% [m/s^2]
rho_w=1030;% Density of water, [kg/m^3]
Po=g*rho_w*mwd/1E6; % Hydrostatic pressure at the seafloor [MPa]

% HYDRATE PHASE BOUNDARY
ToK=273.2;% 0 o^C in K
M_H2O=18.015;% [g]
M_NaCl=58.44;% [g]
Teq=(270:0.1:285);% [K], for Moridis (2003)
Peq=0*Teq;

% Moridis (2003) for 100% CH4 in pure water between 160-320 K
C=[-4.38921173434628E1 7.76302133739303E-1 7.27291427030502E-3 3.85413985900724E-5...
    1.03669656828834E-7 1.09882180475307E-10 1.94138504464560E5 3.31018213397926E3...
    2.25540264493806E1 7.67559117787059E-2 1.30465829788791E-4 8.86065316687571E-8];
for i=1:length(Teq)
    if Teq(i)<ToK
        Peq(i)=exp(C(1)+C(2)*Teq(i)-C(3)*(Teq(i)^2)+C(4)*(Teq(i)^3)...
            -C(5)*(Teq(i)^4)+C(6)*(Teq(i)^5));
    else
        Peq(i)=exp(-C(7)+C(8)*Teq(i)-C(9)*(Teq(i)^2)+C(10)*(Teq(i)^3)...
            -C(11)*(Teq(i)^4)+C(12)*(Teq(i)^5));
    end
end
% To convert the methane hydrate stability curve from pure water to a salt
% water we use eq. 7 in Dickens and Quinby-Hunt (1997)
AHf=6008;% [J/mol] enthalpy of fusion for pure water to ice at 273.2 K.
Tf=ToK;% [K] Temperature of fusion of pure water
N=6; % number of water molecules in the hydrate formula
AHd=54200;% [J/mol] enthalpy of dissociation assumed constant for the range of temperatures considered
% To calculate the fusion temperature of ice in salt water we use Blangden's law:
Kf=1853; % [K*g/mol] Cryoscopic constant for water
MNaCl=58.44;% [g]
mola=(S/100)/MNaCl; % [%] molality of the solution
vHf=2;% is the van't Hoff factor for NaCl
Tfs=Tf-Kf*mola*vHf;% [K] fusion temperature of ice in salt water
Teq_S=(1./Teq-(N*AHf./AHd)*(1/ToK-1/Tfs)).^(-1); % The sign needs to be change if we want to convert to pure water (+) or to salty water (-);

% DEPTH BASE GHSZ ESTIMATION
wc=(0:0.1:mwd);%[m] Water column depth array
sc=(0.1:0.1:500);%[m] Sediment column depth array
mbsl=[wc mwd+sc];
TG_wc=(T_sf-T_sl)/mwd; % [o^C/m] Water column thermal gradient 
T_wc=ToK+T_sf+TG_wc*wc;
T_sc=T_wc(end)+TG_sc*sc;
T= [T_wc T_sc];

P=abs(mbsl*rho_w*g/1E6);
Teqint=interp1(Peq,Teq,P,'linear','extrap');

diff=Teqint-T;
diff1=diff(1:end-1).*diff(2:end);
n=find(diff1<0);
GHSZ_top=mbsl(n(1));
GHSZ_bottom=mbsl(n(2));

figure (1)

plot(Teq,Peq,T,P,[270 300],[Po Po],'LineWidth', 2)
set(gcf, 'Color', 'white'); % Set figure color to white

xlabel ('Temperature [K]')
ylabel ('Pressure [MPa]')
legend ('Methane hydrate phase boundary', 'Temperature profile', 'Seafloor')
axis ij

