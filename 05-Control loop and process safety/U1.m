%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%   CSTR NO ISOTÉRMICO DINÁMICO + FUNCIÓN DE TRANSFERENCIA T/ma
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear; clc; close all;

disp("=== MODELO CSTR NO ISOTÉRMICO + FUNCIÓN DE TRANSFERENCIA T/ma ===");

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% ------------------------ PARÁMETROS -------------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

R = 8.314;
T_in0 = 800 + 273.15;     % Temperatura de entrada inicial
T_ref = 1123.15;
P0 = 0.8e6;

CO2_CH4 = 0.3;
H2O_CH4 = 1.7;
CO_CH4  = 1e-12;
H2_CH4  = 1e-12;

% Conversión cinética
conv_mass = 1000/3600;

% Flujos de entrada
F_CH4_in  = 85000/3600;
F_CO2_in  = F_CH4_in*CO2_CH4;
F_CO_in   = F_CH4_in*CO_CH4;
F_H2_in   = F_CH4_in*H2_CH4;
F_H2O_in  = F_CH4_in*H2O_CH4;

F_in = [F_CH4_in; F_CO2_in; F_CO_in; F_H2_in; F_H2O_in];

% Masa de catalizador
W = 140;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% ---- Densidad aparente rho_B y volumen V --------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
eps = 0.45; 
densidades.Ni = 8908;
densidades.Ce = 7130;
densidades.support = 3580;

comp.Ni = 12;
comp.Ce = 4;
comp.support = 84;

rho_est = comp.Ni/100 * densidades.Ni + ...
          comp.Ce/100 * densidades.Ce + ...
          comp.support/100 * densidades.support;

rho_B = rho_est*(1 - eps);
V = W / rho_B;

fprintf("Densidad aparente rho_B = %.2f kg/m3\n", rho_B);
fprintf("Volumen del reactor V = %.4f m3\n\n", V);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% --------------- PROPIEDADES termodinámicas ------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

Cp.CH4 = 72.8; Cp.CO2 = 54.3; Cp.CO = 33.3;
Cp.H2 = 30.1; Cp.H2O = 41.3;

dHref.SRM1 = 206.1e3;
dHref.SRM2 = 164.9e3;
dHref.WGS  = -41.2e3;
dHref.DRM  = 247.3e3;

a = 130; U = 185;
m_a0 = 15; Cp_a = 2414; 
Ta_in0 = 1273.15;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Empaquetar parámetros
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
params.R = R; params.P0 = P0; params.W = W; params.V = V;
params.conv_mass = conv_mass;
params.Cp = Cp; params.dHref = dHref;
params.U = U; params.a = a;
params.T_in = T_in0; params.Ta_in = Ta_in0;
params.rho_B = rho_B;
params.m_a0 = m_a0; params.Cp_a = Cp_a;
params.F_in = F_in;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% ------------------- CONDICIONES INICIALES --------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

x0 = [F_in; T_in0; Ta_in0];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% --------------------- SIMULACIÓN DINÁMICA --------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

tspan = [0 20];
opts = odeset('RelTol',1e-6,'AbsTol',1e-9);

[t_sol, x_sol] = ode15s(@(t,x)cstr_dyn(t,x,params,0), tspan, x0, opts);

xss = x_sol(end,:)';    % estado estable final

fprintf("=========== ESTADO ESTABLE DEL CSTR ===========\n");
fprintf("F_CH4  = %.6f mol/s\n", xss(1));
fprintf("F_CO2  = %.6f mol/s\n", xss(2));
fprintf("F_CO   = %.6f mol/s\n", xss(3));
fprintf("F_H2   = %.6f mol/s\n", xss(4));
fprintf("F_H2O  = %.6f mol/s\n", xss(5));
fprintf("T      = %.3f K\n",   xss(6));
fprintf("Ta     = %.3f K\n",   xss(7));
fprintf("===============================================\n\n");

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% --------------------- LINEALIZACIÓN U -------------------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

nx = 7; 
A = zeros(nx); 
B = zeros(nx,1);

dx = 1e-6; du = 1e-3;   % du es cambio en m_a

% -------- Derivada respecto a estados --------
for i = 1:nx
    xp = xss; xm = xss;
    xp(i) = xp(i) + dx;
    xm(i) = xm(i) - dx;
    fp = cstr_dyn(0, xp, params, 0);
    fm = cstr_dyn(0, xm, params, 0);
    A(:,i) = (fp - fm)/(2*dx);
end

% -------- Derivada respecto a entrada U = m_a --------
fp = cstr_dyn(0, xss, params, du);
fm = cstr_dyn(0, xss, params, -du);
B(:,1) = (fp - fm)/(2*du);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% --------------------- SALIDA (T DEL REACTOR) -----------------------
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

C = zeros(1,nx); 
C(6) = 1;
D = 0;

sys = ss(A,B,C,D);
G = tf(sys);

disp("=== FUNCIÓN DE TRANSFERENCIA T(s)/m_a(s) ===");
G

figure; step(G);
title("Respuesta al escalón de T(s)/m_a(s)");
xlabel("Tiempo [s]"); ylabel("Salida: ΔT [K]");

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%            FUNCIONES DINÁMICAS DEL REACTOR             %%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function dxdt = cstr_dyn(~, x, params, u)

    % Estados
    F_CH4 = x(1); F_CO2 = x(2); F_CO = x(3);
    F_H2  = x(4); F_H2O = x(5);
    T     = x(6); Ta    = x(7);

    % Parámetros
    R = params.R; P0 = params.P0; W = params.W;
    Cp = params.Cp; dHref = params.dHref;
    conv_mass = params.conv_mass;
    U = params.U; a = params.a;
    V = params.V; Cp_a = params.Cp_a;

    % Entrada manipulada: m_a = m_a0 + u
    m_a = params.m_a0 + u;

    T_in = params.T_in;
    Ta_in = params.Ta_in;

    F_in = params.F_in;

    % Composición
    Ftot = max(sum(x(1:5)),1e-20);
    y = x(1:5)/Ftot;

    % Cinética
    [r1,r2,rW,rD] = rates_local(y,P0,T,conv_mass,R,1123.15);

    % Balance molar
    dF_CH4 = F_in(1) - F_CH4 + W * (-(rD + r1 + r2));
    dF_CO2 = F_in(2) - F_CO2 + W * (-rD + r2 + rW);
    dF_CO  = F_in(3) - F_CO  + W * (2*rD + r1 - rW);
    dF_H2  = F_in(4) - F_H2  + W * (2*rD + 3*r1 + 4*r2 + rW);
    dF_H2O = F_in(5) - F_H2O + W * (-r1 - 2*r2 - rW);

    MW = [16.04;44.01;28.01;2.016;18.015];
    M_mix = dot(MW,y)/1000;
    rho_g = P0*M_mix/(R*T);

    FCp = F_CH4*Cp.CH4 + F_CO2*Cp.CO2 + F_CO*Cp.CO + ...
          F_H2*Cp.H2 + F_H2O*Cp.H2O;

    % Calores de reacción
    dCp_SRM1 = (Cp.CO + 3*Cp.H2) - (Cp.CH4 + Cp.H2O);
    dCp_SRM2 = (Cp.CO2 + 4*Cp.H2) - (Cp.CH4 + 2*Cp.H2O);
    dCp_WGS  = (Cp.CO2 + Cp.H2)  - (Cp.CO + Cp.H2O);
    dCp_DRM  = (2*Cp.CO + 2*Cp.H2) - (Cp.CH4 + Cp.CO2);

    dH1 = dHref.SRM1 + dCp_SRM1*(T - 298.15);
    dH2 = dHref.SRM2 + dCp_SRM2*(T - 298.15);
    dHW = dHref.WGS  + dCp_WGS*(T - 298.15);
    dHD = dHref.DRM  + dCp_DRM*(T - 298.15);

    Hrx = W*(r1*dH1 + r2*dH2 + rW*dHW + rD*dHD);

    % Transferencia de calor
    Q = U*a*(Ta - T);

    Cp_molar = sum([Cp.CH4,Cp.CO2,Cp.CO,Cp.H2,Cp.H2O].*y');
    Cp_mass  = Cp_molar/M_mix;

    % Balance energético del reactor
    dT = (Q - FCp*(T - T_in) - Hrx)/(rho_g*V*Cp_mass);

    % Balance energético del fluido de calentamiento
    dTa = (m_a*Cp_a*(Ta_in - Ta) - Q)/(m_a*Cp_a);

    dxdt = [dF_CH4; dF_CO2; dF_CO; dF_H2; dF_H2O; dT; dTa];
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                CINÉTICA DE SUPERFICIE
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [r1,r2,rW,rD] = rates_local(y,P,T,conv_mass,R,Tref)
    y_CH4=y(1); y_CO2=y(2); y_CO=y(3); y_H2=y(4); y_H2O=y(5);

    f_CH4=y_CH4*P; f_CO2=y_CO2*P; f_CO=y_CO*P;
    f_H2=max(y_H2*P,1e-20); f_H2O=y_H2O*P;

    k1=4.72e6*exp(-232477/R*(1/T-1/Tref));
    k2=1.89e3*exp(-267760/R*(1/T-1/Tref));
    kW=1.06e-3*exp(-71537/R*(1/T-1/Tref));
    kD=2.91e-7*exp(-234851/R*(1/T-1/Tref));

    K_CO2=5.97e-7*exp(52670/(R*T));
    K_CO =8.23e-10*exp(70650/(R*T));
    K_H2 =6.12e-14*exp(82900/(R*T));
    K_CH4=6.65e-9*exp(38280/(R*T));
    K_H2O=1.77e5 *exp(-88680/(R*T));

    lnK_WGS =-12.11+5318.69/T+1.01*log(T)+1.14e-4*T;
    lnK_SRM1=2.48-22920.6/T+7.19*log(T)-2.95e-3*T;

    K_WGS =exp(lnK_WGS);
    K_SRM1=exp(lnK_SRM1);
    K_DRM =K_SRM1/K_WGS;
    K_SRM2=K_SRM1*K_WGS;

    denom=(1+K_CO*f_CO+K_H2*f_H2+K_CH4*f_CH4+K_H2O*(f_H2O/f_H2)).^2;

    r1 =k1*(f_CH4*f_H2O-(f_H2^3*f_CO)/K_SRM1)/(f_H2^2.5*denom);
    r2 =k2*(f_CH4*f_H2O^2-(f_H2^4*f_CO2)/K_SRM2)/(f_H2^3.5*denom);
    rW =kW*(f_CO*f_H2O-f_CO2*f_H2/K_WGS)/(f_H2*denom);
    rD =kD*(f_CH4*f_CO2-(f_H2^2*f_CO^2)/K_DRM)/((1+K_CH4*f_CH4+K_CO*f_CO)*(1+K_CO2*f_CO2));

    r1=r1*conv_mass; r2=r2*conv_mass;
    rW=rW*conv_mass; rD=rD*conv_mass;
end
