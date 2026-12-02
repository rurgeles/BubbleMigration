%% Based on Pillsbury/Weber Bubble Dissolution Model  
clc 
clear all 
close all 

%% choose initial conditions and parameters
T = 6.5; % temperature of water in degC - assumed constant with depth
S = 35; % salinity in ppt - assumed constant with depth
y = 300; % bubble release depth in m
r = 8; % bubble radius in mm
bubble_type = 'dirty'; % use "dirty" for bubbles with coating (e.g. hydrate, oil) and "clean" for clean bubbles
GHSZ_top = y-0; % Depth to the top of the GHSZ (m) - if dirty bubbles along the whole water column GHSZ_top=0
X_g = [0,0,0,1]; % initial fraction of O2, N2, CO2, CH4 in the bubble
C_g_inliquid = [.29,.6021,.01,3e-06]; % aqueous concentration of O2, N2,CO2, CH4 in liquid surrounding bubble in mmol/L or mol/m^3
N = 3000; % number of time steps
dt = 0.1; % time step in seconds

%% Run Bubble Dissolution Model
[t,a,y,N_CH4,N_CO2,N_O2,N_N2,N_Total,dN_dt_O2,dN_dt_N2,dN_dt_CH4,...
    dN_dt_CO2,flux_CH4,flux_g,vbub] = MethaneBubble(r,y,T,S,X_g,C_g_inliquid,bubble_type,N,dt,GHSZ_top);

%% Figures
set(0, 'DefaultFigureColor', 'w');
xmax_a = max(a);
xmax_N = max(N_N2);
ymin_y = max(y)*-1;
figure,
plot(a,0-y(1:length(N_Total)),'linewidth',3)
xlim([0 xmax_a])
ylim([ymin_y 0])
title('Bubble Dissolution Model','fontsize',20)
ylabel('Depth [m]','fontsize',20)
xlabel('Bubble Radius [mm]','fontsize',20)
figure,
subplot(311)
plot(N_CH4./N_Total,0-y(1:length(N_Total)),'linewidth',3)
hold on
plot(N_N2./N_Total,0-y(1:length(N_Total)),'r','linewidth',3)
plot(N_CO2./N_Total,0-y(1:length(N_Total)),'g')
plot(N_O2./N_Total,0-y(1:length(N_Total)),'k')
axis([0 1 ymin_y 0])
title('Bubble Dissolution Model','fontsize',20)
ylabel('Depth [m]','fontsize',20)
xlabel('Bubble Gas Fraction [-]','fontsize',20)
legend([],'Methane','Nitrogen','O2')
set(gca,'fontsize',20)
grid minor
subplot(312)
plot(N_N2,0-y,'r','linewidth',3)
hold on
plot(N_O2,0-y,'k','linewidth',3)
xlim([0 xmax_N])
ylim([ymin_y 0])
ylabel('Depth [m]','fontsize',20)
xlabel('# moles','fontsize',20)
legend([],'Nitrogen','O2')
set(gca,'fontsize',20)
grid minor
subplot(313)
plot(N_CH4,0-y,'linewidth',3)
legend([],'Methane')
ylabel('Depth [m]','fontsize',20)
xlabel('# moles','fontsize',20)
set(gca,'fontsize',20)
grid minor
ylim([ymin_y 0])
figure,
plot(a,100*vbub,'linewidth',3)
xlim([0 xmax_a])
title('Bubble Dissolution Model','fontsize',20)
ylabel('Bubble velocity [cm/s]','fontsize',20)
xlabel('Bubble Radius [mm]','fontsize',20)
figure,
plot(t/60,a,'linewidth',3)
ylim([0 max(a)])
title('Bubble Dissolution Model','fontsize',20)
xlabel('t [min]','fontsize',20)
ylabel('Bubble Radius [mm]','fontsize',20)
