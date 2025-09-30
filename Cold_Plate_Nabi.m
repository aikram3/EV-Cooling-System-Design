%% MECH 403 Final Project
% Car Battery Cold Plate Design
% Abdullah Nabi

clear;
clc;

%% Given

T_air = 40 ; %deg C
T_s = 60 ; %deg C
T_inlet = 45 ; %deg C
Q_tot = 1000; %W

R_req = (T_s - T_inlet) / Q_tot; %K/W

k_Al = 240; %W/m.K

Pr_w = 3.61; % Tm,average 48 deg C
alpha_w= 0.0000299;
rho_w = 998;
visc = 0.5471e-3;
k_w = 0.6435; %W/m.K
c_w = 4182; %J/kg.K

%% Design 

L_c = 900e-3 %m
W_c = 300e-3 %m
t_c = 11e-3 %m
t_Al = 4e-3 %m
N = 1 %number of pipes within the cold plate
w_al = W_c - N * t_c; %m
V_w = 1.5 %m/s
d_p = t_c - 1e-3; %m

A_cp = (pi / 4) * (d_p)^(2); %m^2
V_dotw = A_cp * V_w * (60000 / 3.785) %GPM
m_dotw =  A_cp * V_w * rho_w %kg/s

%% Resistance Network

A_b = W_c * L_c; %m^2
A_s = pi * d_p * L_c; %m^2
R_c = 0.001 / A_b; %W

[h_conv, Re] = internalc_h(V_w, d_p, Pr_w, visc, k_w, rho_w)

R_Al = t_Al / (k_Al * (A_b - (N * t_c * L_c))); %K/W
S = (2 * pi * L_c) / (log(1.08 * t_c / d_p)); %K/W Case 6 from the Book
R_surr = 1 / (S * k_Al); %K/W
R_surrp = 1 / ((N / R_surr) + (1 / R_Al)); %K/W

R_conv = 1 / (h_conv * A_s); %K/W
R_convp = 1 / (N / R_conv); %K/W

R_tot = R_c + R_convp + R_surrp; %K/W

% as the cold plate is a rectangular plate with a number of cylinders pipes
% looping and is made out of a highly counductive material like Al hence,
% we can assume that the surrounding Al is at T_s
T_outlet = T_s - ((T_s - T_inlet) * exp(-(pi * d_p * L_c * h_conv) / (m_dotw * c_w))); %deg C

T_lm = ((T_s - T_outlet) - (T_s - T_inlet)) / (log((T_s - T_outlet) / (T_s - T_inlet)));
Q_act = T_lm / R_tot %W

%% Functions

function [h_conv, Re] = internalc_h(V, d, Pr, visc, k, rho)

Re = (rho * V * d) / visc;
Nu = 0.023 * (Re ^(0.8)) * (Pr ^(0.4));
h_conv = (Nu * k)/ d;
end