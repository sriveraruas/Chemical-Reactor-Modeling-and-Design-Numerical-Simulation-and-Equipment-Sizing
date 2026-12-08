# ======================================================
#  REFORMADO MIXTO DE METANO, PBR
# ======================================================
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

# -----------------------------------------------------
# Parámetros generales
# -----------------------------------------------------
R = 8.314  # J/mol·K
T = 1073.15  # K (800 °C)
T_ref = 1123.15  # K
P0 = 1e6 # Pa
CO2_CH4_ratio = 0.3
H2O_CH4_ratio = 1.7
CO_CH4_ratio = 1e-12
H2_CH4_ratio = 1e-12

# -----------------------------------------------------
# Constantes cinéticas aparentes 
# -----------------------------------------------------
k_SRM1_app = 4.72e6 * np.exp(-232477 / R * (1 / T - 1 / T_ref))
k_SRM2_app = 1.89e3 * np.exp(-267760 / R * (1 / T - 1 / T_ref))
k_WGS_app = 1.06e-3 * np.exp(-71537 / R * (1 / T - 1 / T_ref))
k_DRM_app = 2.91e-7 * np.exp(-234851 / R * (1 / T - 1 / T_ref))

# -----------------------------------------------------
# Constantes de adsorción
# -----------------------------------------------------
K_CO2 = 5.97e-7 * np.exp(52670 / (R * T))
K_CO = 8.23e-10 * np.exp(70650 / (R * T))
K_H2 = 6.12e-14 * np.exp(82900 / (R * T))
K_CH4 = 6.65e-9 * np.exp(38280 / (R * T))
K_H2O = 1.77e5 * np.exp(-88680 / (R * T))

# -----------------------------------------------------
# Constantes de equilibrio
# -----------------------------------------------------
ln_Kp_WGS = -12.11 + 5318.69 / T + 1.01 * np.log(T) + 1.14e-4 * T
ln_Kp_SRM1 = 2.48 - 22920.6 / T + 7.19 * np.log(T) - 2.95e-3 * T
Kp_WGS = np.exp(ln_Kp_WGS)
Kp_SRM1 = np.exp(ln_Kp_SRM1)
Kp_DRM = Kp_SRM1 / Kp_WGS
Kp_SRM2 = Kp_SRM1 * Kp_WGS

# -----------------------------------------------------
# Parámetros físicos del lecho (Ecuación de Ergun)
# -----------------------------------------------------
dp = 2.0e-3      # m, diámetro de partícula
eps = 0.45       # porosidad
Dt = 0.3         # m  (Diámetro del tubo)
Ac = np.pi * (Dt / 2.0)**2   # m^2, área transversal

densidades_tipicas = {'Ni': 8908, 'Ce': 7130, 'support': 3580}
composicion_articulo = {'Ni': 12, 'Ce': 4, 'support': 84}
rho_estimada = sum(composicion_articulo[i] / 100 * densidades_tipicas[i] for i in composicion_articulo)
rho_B = rho_estimada * (1 - eps)

# -----------------------------------------------------
# Tasas de reacción
# -----------------------------------------------------
def reaction_rates(y_CH4, y_CO2, y_CO, y_H2, y_H2O, P):

    f_CH4 = y_CH4 * P
    f_CO2 = y_CO2 * P
    f_CO = y_CO * P
    f_H2 = y_H2 * P
    f_H2O = y_H2O * P

    f_H2O_over_f_H2 = f_H2O / f_H2
    denom_ads = (1 + K_CO*f_CO + K_H2*f_H2 + K_CH4*f_CH4 + K_H2O*f_H2O_over_f_H2)

    r_SRM1 = k_SRM1_app * (f_CH4*f_H2O - (f_H2**3*f_CO)/Kp_SRM1) / (f_H2**2.5 * denom_ads**2)
    r_SRM2 = k_SRM2_app * (f_CH4*f_H2O**2 - (f_H2**4*f_CO2)/Kp_SRM2) / (f_H2**3.5 * denom_ads**2)
    r_WGS  = k_WGS_app  * (f_CO*f_H2O - f_CO2*f_H2/Kp_WGS) / (f_H2 * denom_ads**2)
    r_DRM  = k_DRM_app  * (f_CH4*f_CO2 - (f_H2**2*f_CO**2)/Kp_DRM) / ((1+K_CH4*f_CH4+K_CO*f_CO)*(1+K_CO2*f_CO2))

    return np.array([r_SRM1, r_SRM2, r_WGS, r_DRM])

# -----------------------------------------------------
# Factores de efectividad y conversión de unidades
# -----------------------------------------------------
EFE_R_DRM = 1   
EFE_R_SRM2 = 1
EFE_R_SRM1 = 1
EFE_R_WGS = 1
conv_mass = 1000.0 / 3600.0 # mol/(g*h) a mol/(kg*s)
# -----------------------------------------------------
# Viscosidad (Wilke)
# -----------------------------------------------------
mu_ref = {"CH4": 1.10e-5, "CO2": 1.74e-5, "CO": 1.67e-5, "H2": 0.89e-5, "H2O": 1.00e-5}
M_vals = {"CH4": 16.04, "CO2": 44.01, "CO": 28.01, "H2": 2.016, "H2O": 18.015}

def mu_T(mu_298, T): 
    return mu_298 * (T / 298)**0.7

# -----------------------------------------------------
# Listas para guardar viscosidad
# -----------------------------------------------------
mu_profile_vals = []
W_profile_vals = []

# -----------------------------------------------------
# Ecuaciones del reactor con µ variable
# -----------------------------------------------------
def reactor_odes(W, F):
    F_CH4, F_CO2, F_CO, F_H2, F_H2O, P = F
    F_total = F_CH4 + F_CO2 + F_CO + F_H2 + F_H2O
    y_CH4, y_CO2, y_CO, y_H2, y_H2O = np.array([F_CH4, F_CO2, F_CO, F_H2, F_H2O]) / F_total

    # --- Tasas de reacción ---
    r_SRM1, r_SRM2, r_WGS, r_DRM = reaction_rates(y_CH4, y_CO2, y_CO, y_H2, y_H2O, P)
    r_SRM1 *= conv_mass*EFE_R_SRM1; r_SRM2 *= conv_mass*EFE_R_SRM2; r_WGS *= conv_mass*EFE_R_WGS; r_DRM *= conv_mass*EFE_R_DRM  

    # --- Balances molares ---
    dF_CH4_dW = -r_DRM - r_SRM1 - r_SRM2
    dF_CO2_dW = -r_DRM + r_SRM2 + r_WGS
    dF_CO_dW  = 2*r_DRM + r_SRM1 - r_WGS
    dF_H2_dW  = 2*r_DRM + 3*r_SRM1 + 4*r_SRM2 + r_WGS
    dF_H2O_dW = -r_SRM1 - 2*r_SRM2 - r_WGS

    # --- Propiedades del gas ---
    MW = np.array([16.04,44.01,28.01,2.016,18.015])
    M_mix = np.dot(MW,[y_CH4,y_CO2,y_CO,y_H2,y_H2O])/1000
    rho_g = P*M_mix/(R*T)
    v_s = F_total*R*T/(P*Ac)

    # --- Calcular viscosidad de mezcla (Wilke) ---
    mu_i = {sp: mu_T(mu_ref[sp], T) for sp in mu_ref}
    species = list(mu_i.keys())
    phiw = {}
    for i in species:
        for j in species:
            if i == j:
                phiw[(i,j)] = 1.0
            else:
                phiw[(i,j)] = (1/np.sqrt(8))*(1+np.sqrt(mu_i[i]/mu_i[j])*(M_vals[j]/M_vals[i])**0.25)/np.sqrt(1+M_vals[i]/M_vals[j])
    y = {"CH4": y_CH4,"CO2": y_CO2,"CO": y_CO,"H2": y_H2,"H2O": y_H2O}
    num = den = 0.0
    for i in species:
        sum_phi = sum(y[j]*phiw[(i,j)] for j in species)
        num += y[i]*mu_i[i]
        den += y[i]*sum_phi
    mu_mix = num/den

    # Guardar µ y W
    mu_profile_vals.append(mu_mix)
    W_profile_vals.append(W)

    if P <= 0.5e6:
        dP_dW = 0
    # --- Caída de presión (Ergun) ---
    dP_dW = -(1/(rho_B*Ac))*((150*(1-eps)**2*mu_mix*v_s)/(eps**3*dp**2) +(1.75*(1-eps)*rho_g*v_s**2)/(eps**3*dp))

    return [dF_CH4_dW, dF_CO2_dW, dF_CO_dW, dF_H2_dW, dF_H2O_dW, dP_dW]

# -----------------------------------------------------
# Condiciones iniciales
# -----------------------------------------------------
W0, Wf = 0.0, 100
F_ini_CH4 = 85000 / 3600.0
F_ini_CO2 = F_ini_CH4 * CO2_CH4_ratio
F_ini_CO = F_ini_CH4 * CO_CH4_ratio
F_ini_H2 = F_ini_CH4 * H2_CH4_ratio
F_ini_H2O = F_ini_CH4 * H2O_CH4_ratio
F0 = [F_ini_CH4, F_ini_CO2, F_ini_CO, F_ini_H2, F_ini_H2O, P0]

# -----------------------------------------------------
# Meta de H2 y evento que detecta el momento en que se alcanza
# -----------------------------------------------------
M_H2 = 2.016e-3  # kg/mol
H2_target_kg_per_day = 10000.0  # 10 toneladas por día
mol_H2_target_per_s = (H2_target_kg_per_day / M_H2) / 86400.0  # mol/s

def event_H2_target(W, F):
    return F[3] - mol_H2_target_per_s
# -----------------------------------------------------
# Integración con evento
# -----------------------------------------------------
sol = solve_ivp(reactor_odes, (W0, Wf), F0, dense_output=True, rtol=1e-8, atol=1e-11, events=event_H2_target)

if len(sol.t_events[0]) > 0:
    W_target = sol.t_events[0][0]
    W_vals = np.linspace(W0, W_target, 400)
    FCH4, FCO2, FCO, FH2, FH2O, P_vals = sol.sol(W_vals)

else:
    print("--No se logró obtener el flujo de H2 deseado--\n")

# -----------------------------------------------------
# Resultados 
# -----------------------------------------------------

if len(sol.t_events[0]) > 0:

    V_reactor = W_target / rho_B
    X_CH4 = (F_ini_CH4 - FCH4)/F_ini_CH4
    X_CO2 = (F_ini_CO2 - FCO2)/F_ini_CO2
    X_H2O = (F_ini_H2O - FH2O)/F_ini_H2O
    yield_H2_CH4 = FH2[-1]/(F_ini_CH4-FCH4[-1])
    yield_CO_CH4 = FCO[-1]/(F_ini_CH4-FCH4[-1])
    H2_CO2_ratio = FH2[-1]/FCO2[-1]
    H2_CO_ratio = FH2[-1]/FCO[-1]
    y_H2 = FH2[-1]/(FH2[-1]+FCO[-1]+FCO2[-1]+FCH4[-1]+FH2O[-1])
    deltaP = np.abs(P_vals[0]-P_vals[-1])

    print("--La simulación se detuvo al alcanzar el flujo de H2 deseado--\n")

    print("=== RESULTADOS DEL REACTOR ===")

    print("\n --- Meta de producción ---")
    print(f"Para la meta de {H2_target_kg_per_day} kg de H2, se necesita {W_target:.3f} kg de catalizador.")
    print(f"El volumen del reactor es de {V_reactor*1000:.3f} L.")
    print(f"Altura del reactor {V_reactor/Ac:.3f} m")

    print("\n --- Conversiones ---")
    print(f"Conversión CH4 = {X_CH4[-1]*100:.3f} %")
    print(f"Conversión CO2 = {X_CO2[-1]*100:.3f} %")
    print(f"Conversión H2O = {X_H2O[-1]*100:.3f} %")

    print("\n --- Rendimientos ---")
    print(f"Rendimiento H2/CH4 = {yield_H2_CH4:.3f}")
    print(f"Rendimiento CO/CH4 = {yield_CO_CH4:.3f}")

    print("\n --- Selectividades ---")
    print(f"Selectividad H2/CO2 = {H2_CO2_ratio:.3f}")
    print(f"Selectividad H2/CO = {H2_CO_ratio:.3f}")
    print(f"Fracción molar de H2 = {y_H2:.3f}")

    print("\n --- Caida de presión ---")
    print(f"Presión inicial: {P_vals[0]/1e5:.2f} bar")
    print(f"Presión final: {P_vals[-1]/1e5:.2f} bar")
    print(f"Caída de presión: {(deltaP/P_vals[0])*100:.3f} %")

    # -----------------------------------------------------
    # Gráficas
    # -----------------------------------------------------
    # --- Presión ---
    plt.figure(figsize=(8,6))
    plt.plot(W_vals, P_vals/1e5, lw=2)
    plt.xlabel("W (kg de catalizador)")
    plt.ylabel("Presión (bar)")
    plt.title("Caída de presión (Ergun)")
    plt.grid(True)
    plt.tight_layout()
    plt.show()

    # --- Flujos ---
    plt.figure(figsize=(8,6))
    plt.plot(W_vals, FCH4*3600, label="CH₄")
    plt.plot(W_vals, FCO2*3600, label="CO₂")
    plt.plot(W_vals, FCO*3600, label="CO")
    plt.plot(W_vals, FH2*3600, label="H₂")
    plt.plot(W_vals, FH2O*3600, label="H₂O")
    plt.xlabel("W (kg de catalizador)")
    plt.ylabel("Flujo molar (mol/h)")
    plt.title("Perfil de flujos, PBR")
    plt.grid(True)
    plt.tight_layout()
    plt.show()

