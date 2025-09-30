%% MECH 403 Final Project
% Car Battery Heat Exchanger Design
% Abdullah Nabi

clear;
clc;

cf = 0.0254; %conversion factor inches to meters

%Given
Q_req = 1.5084; %kW

%% Design Parameters
% For Finned Circular Tube Compant Heat Exchanger 7.75-5/8T

height = 500e-3 %m
width = 275e-3 %m
depth = 275e-3 %m

%% Air Side 
% Convection Coefficient

T_air_in = 40; %Deg C
v_air = 10; %m/s;
rho_air = 1.013e5/(287*313); %at 40 Deg C
mu_air = 1.907e-5; %at 40 deg C
Pr = 0.706;
c_air = 1008; %J/kgK
sigma = 0.481;
d_h = 3.48e-3; %m

V_amax = v_air/sigma; %m/s
Re_a = (rho_air * V_amax * d_h) / mu_air; 
j_h = 0.00515; %from graph
h_air = (j_h *rho_air * V_amax * c_air) / Pr ^ (2/3); %W/m^2

% Configuration

Vol_core = height * width * depth; %m^3
A_front = height * width; %m^2
alpha_air = 554; %m^2/m^3
finA_totA = 0.95;

%% Water Side 
% Convection Coefficient

T_water_in = 50.9412; %deg C
Pr_water = 3.51;
mu_dynamic = 0.5401e-3; %at 50 Deg C
k_water = 0.645; %at 50 Deg C 
rho_water = 970; %at 50 Deg C
c_water = 4182; %J/kg.K

d_to = 17.17e-3; %m
d_tube = (d_to - (1/16*cf)); %m
A_t = pi / 4 * d_tube^(2); %m^2

% Configuration
N_tubes = (width / (1.5 * cf)) * (depth / (1.75 * cf));
H_tube = height; %m
A_water = N_tubes * pi * d_tube * H_tube; %m^2
alpha_water = A_water / Vol_core; %m^2/m^3
mdot_water = 0.1176; %kg/s
V_water = mdot_water / (N_tubes* rho_water * A_t);
[h_water, Re_water] = internalh_h (V_water, d_tube, Pr_water, mu_dynamic, k_water, rho_water);


%% Overall Calculate Fin Efficiency

L_fin = (1.75/2)*cf; %m
t_fin = 0.016*cf; %m
k_Al = 240; %W/K.m
m = L_fin*sqrt((2*h_air)/(k_Al*t_fin));
L_c = L_fin+(t_fin/2);
eta = tanh(m*L_c)/(m*L_c);
eta_overall = finA_totA * (eta) + 1 - finA_totA;

U_o = (1 / (h_air * eta_overall) + (alpha_air / alpha_water) * (1 / h_water))^(-1);

%% Effectiveness-NTU Method

mdot_air = rho_air * A_front * v_air; %kg/s
C_air = c_air * mdot_air; %W/deg C
C_water = c_water * mdot_water; %W/deg C
C_min = min(C_air, C_water); %W/deg C
A_o = alpha_air * Vol_core; %m^2

C_ratio = min(C_air, C_water) / max(C_air, C_water);
NTU = (U_o * A_o) / C_min;
effectiveness = 1 - exp(        ((NTU^0.22)/C_ratio) * (   exp(-C_ratio*(NTU^0.78))   -1 )                    );
Q_max = C_min * (T_water_in - T_air_in) / 1000; %kW
Q_act = Q_max * effectiveness %kW

delT_air = (Q_act * 1000) / (C_air); %deg C
T_air_out = T_air_in + delT_air; %deg C

delT_water = (Q_act * 1000) / (C_water); %deg C
T_water_out = T_water_in - delT_water %deg C

%% Functions

% Forced Convection Coefficient Function

function [h_conv, Re] = internalh_h (V, d, Pr, visc, k, rho)

Re = (rho * V * d) / (visc);
Nu = 0.023 * (Re ^(0.8)) * (Pr ^(1/3));
h_conv = (Nu * k) / d;
    
end
