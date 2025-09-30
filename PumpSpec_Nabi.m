%% MECH 403 Final Project
% Car Battery Pump Specification
% Abdullah Nabi

clear;
clc;

cf = 0.0254; %conversion factor inches to meters

%% Parameters

roughness_Al = 1.05e-6; %m
d_p = 10e-3; %m
d_he = 17.17e-3; %m
V_preq = 3.5; %m/s
L_p = 25 * 1.8 + 2 * 3.9; %m

Pr_water = 3.61;
mu_dynamic = 0.5471e-3; % Tm,average 48 deg C
rho_water = 998; %at 50 Deg C
g = 9.81; %m/s^2

%% Pump Head

% Loss Factors
K_90 = 0.22; %non-threaded long radius
K_red = 0.5 - 0.167 .* (d_p ./ d_he) - 0.125 .* (d_p ./ d_he) .^ (2) - 0.208 .* (d_p ./ d_he) .^ (3); %post heat exchanger
K_exp = ((d_he ./ d_p) .^ (2) - 1) .^ (2); %prior to heat exchnager
K_Tjl = 0.14; %non-threaded linear flow through T-joints
K_Tjb = 0.69; %non-threaded branch flow through T-joints
K_coup = 0.08; %non-threaded between the cold plates for each pipe
% Friction Factor
V_p = 0:0.001:5; %m/s
Re = (rho_water .* V_p .* d_p) ./ mu_dynamic;
ff = (-0.782 .* log((6.9 ./ Re + ( 1 ./ 3.7 .* roughness_Al) .^ (1.11)))) .^ ( - 2);
% Head Loss
vh = V_p .^ (2) ./ ( 2 .* g); %m
h_mi = (6 .* K_90 + K_red + K_exp + 20 .* K_Tjb + 20 .* K_Tjl + 12 .* K_coup) .* vh; %m
h_mj = (L_p ./ d_p) .* ff .* vh; %m
h_L = h_mi + h_mj; %m
H_pump = h_L; %m

%% System Curve

VF = ((pi ./ 4) .* d_p ^(2)) .* V_p; %m^3/s
VF_a = VF .* 1000 .* 60 ./ 3.785; %GPM
H_pumpa = H_pump .* 3.28; %ft
% Theoratical Power @ VF operating = 1.1 gpm and corresponding head of
% 18.333 m
DelP = 0.001 .* rho_water .* g .* 18.333; %kPa
VF_m = 1.8675 * 3.785 ./ 60000; %m^3/s
P_theo = VF_m .* DelP %kW

figure (1)
plot(VF_a, H_pumpa, 'r-')
title('System Curve')
xlabel('Volumetric Flow Rate (GPM)')
ylabel('Head (ft)')
legend('System Curve')