import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

r = int(input('Opciones de reactor: \n 1. Isotérmico \n 2. Adiabático \n 3. Cocorriente \n 4. Contracorriente \n 5. Temperatura de la pared constante \n Opción: '))
# -----------------------------------------------------
# Parámetros generales
# -----------------------------------------------------
R = 8.314 # [J/mol·K] Constante universal de los gases
T_ref = 1123.15 # [K] Temperatura de referencia
CO2_CH4_ratio = 0.3 # [-] Relación molar CO2/CH4
H2O_CH4_ratio = 1.7 # [-] Relación molar H2O/CH4
CO_CH4_ratio = 1e-12 # [-] Relación molar CO/CH4
H2_CH4_ratio = 1e-12 # [-] Relación molar H2/CH4

# -----------------------------------------------------
# Constantes cinéticas (Arrhenius)
# -----------------------------------------------------
def k_apparent(T):
    k_SRM1_app = 4.72e6 * np.exp(-232477 / R * (1 / T - 1 / T_ref)) # [mol·Pa^0.5/(gcat·h)]
    k_SRM2_app = 1.89e3 * np.exp(-267760 / R * (1 / T - 1 / T_ref)) # [mol·Pa^0.5/(gcat·h)]
    k_WGS_app = 1.06e-3 * np.exp(-71537 / R * (1 / T - 1 / T_ref)) # [mol/(gcat·h·Pa)]
    k_DRM_app = 2.91e-7 * np.exp(-234851 / R * (1 / T - 1 / T_ref)) # [mol/(gcat·h·Pa^2)]
    return k_SRM1_app, k_SRM2_app, k_WGS_app, k_DRM_app

# -----------------------------------------------------
# Constantes de adsorción
# -----------------------------------------------------
def adsorption_consts(T):
    K_CO2 = 5.97e-7 * np.exp(52670 / (R * T)) # [1/Pa]
    K_CO = 8.23e-10 * np.exp(70650 / (R * T)) # [1/Pa]
    K_H2 = 6.12e-14 * np.exp(82900 / (R * T)) # [1/Pa]
    K_CH4 = 6.65e-9 * np.exp(38280 / (R * T)) # [1/Pa]
    K_H2O = 1.77e5 * np.exp(-88680 / (R * T)) # [-]
    return K_CO2, K_CO, K_H2, K_CH4, K_H2O

# -----------------------------------------------------
# Constantes de equilibrio
# -----------------------------------------------------
def Kp_consts(T):
    ln_Kp_WGS = -12.11 + 5318.69 / T + 1.01 * np.log(T) + 1.14e-4 * T
    ln_Kp_SRM1 = 2.48 - 22920.6 / T + 7.19 * np.log(T) - 2.95e-3 * T
    Kp_WGS = np.exp(ln_Kp_WGS) # [-]
    Kp_SRM1 = np.exp(ln_Kp_SRM1) # [Pa^2]
    Kp_DRM = Kp_SRM1 / Kp_WGS # [Pa^2]
    Kp_SRM2 = Kp_SRM1 * Kp_WGS # [Pa^2]
    return Kp_SRM1, Kp_SRM2, Kp_WGS, Kp_DRM

# -----------------------------------------------------
# Parámetros físicos del lecho
# -----------------------------------------------------
Nt = 30 # Número de tubos
dp = 2.0e-3 # [m] Diámetro de partícula
eps = 0.45 # [-] Porosidad del lecho
Dt = 0.02 # [m] Diámetro de los tubos
Ac = np.pi * (Dt / 2.0)**2 # [m²] Área transversal del tubo

densidades_tipicas = {'Ni': 8908, 'Ce': 7130, 'support': 3580} # [kg/m³]
composicion_articulo = {'Ni': 12, 'Ce': 4, 'support': 84} # [% en peso]
rho_estimada = sum(composicion_articulo[i] / 100 * densidades_tipicas[i] for i in composicion_articulo)
rho_B = rho_estimada * (1 - eps) # [kg/m³] Densidad aparente del lecho

# -----------------------------------------------------
# Factores de efectividad y conversiones
# -----------------------------------------------------
EFE_R_DRM = 1
EFE_R_SRM2 = 1
EFE_R_SRM1 = 1
EFE_R_WGS = 1
conv_mass = 1000.0 / 3600.0 # [mol/(g·h)] → [mol/(kg·s)]

# -----------------------------------------------------
# Capacidades caloríficas
# -----------------------------------------------------
Cp_gases = {'CH4': 72.8, 'CO2': 54.3, 'CO': 33.3, 'H2': 30.1, 'H2O': 41.3} # [J/mol·K]
Cp_c = 2414 # [J/kg·K]

# -----------------------------------------------------
# Tasas de reacción
# -----------------------------------------------------
def reaction_rates(y_CH4, y_CO2, y_CO, y_H2, y_H2O, P, T):
    f_CH4 = y_CH4 * P
    f_CO2 = y_CO2 * P
    f_CO  = y_CO  * P
    f_H2  = y_H2  * P
    f_H2O = y_H2O * P

    k_SRM1_app, k_SRM2_app, k_WGS_app, k_DRM_app = k_apparent(T)
    Kp_SRM1, Kp_SRM2, Kp_WGS, Kp_DRM = Kp_consts(T)
    K_CO2, K_CO, K_H2, K_CH4, K_H2O = adsorption_consts(T)

    denom_ads = (1 + K_CO*f_CO + K_H2*f_H2 + K_CH4*f_CH4 + K_H2O*f_H2O/f_H2)**2

    r_SRM1 = k_SRM1_app * (f_CH4*f_H2O - (f_H2**3 * f_CO)/Kp_SRM1) / (f_H2**2.5 * denom_ads) # [mol/(g·h)]
    r_SRM2 = k_SRM2_app * (f_CH4*f_H2O**2 - (f_H2**4 * f_CO2)/Kp_SRM2) / (f_H2**3.5 * denom_ads) # [mol/(g·h)]
    r_WGS  = k_WGS_app  * (f_CO*f_H2O - f_CO2*f_H2/Kp_WGS) / (f_H2 * denom_ads) # [mol/(g·h)]
    r_DRM  = k_DRM_app  * (f_CH4*f_CO2 - (f_H2**2 * f_CO**2)/Kp_DRM) / ((1+K_CH4*f_CH4+K_CO*f_CO)*(1+K_CO2*f_CO2)) # [mol/(g·h)]

    r_SRM1 *= conv_mass * EFE_R_SRM1 # [mol/(kg·s)]
    r_SRM2 *= conv_mass * EFE_R_SRM2 # [mol/(kg·s)]
    r_WGS  *= conv_mass * EFE_R_WGS  # [mol/(kg·s)]
    r_DRM  *= conv_mass * EFE_R_DRM  # [mol/(kg·s)]

    return r_SRM1, r_SRM2, r_WGS, r_DRM

# -----------------------------------------------------
# Viscosidad (Wilke)
# -----------------------------------------------------
mu_ref = {"CH4": 1.10e-5, "CO2": 1.74e-5, "CO": 1.67e-5, "H2": 0.89e-5, "H2O": 1.00e-5} # [Pa*s]
M_vals = {"CH4": 16.04, "CO2": 44.01, "CO": 28.01, "H2": 2.016, "H2O": 18.015} # [kg/kmol]

def mu_T(mu_298, T):
    return mu_298 * (T / 298.0)**0.7

mu_profile_vals = []
W_profile_vals = []
T_profile_vals = []

# -----------------------------------------------------
# Ecuaciones del reactor
# -----------------------------------------------------
def reactor_odes(W, F):
    F_CH4, F_CO2, F_CO, F_H2, F_H2O, P, T, Ta = F

    F_total = F_CH4 + F_CO2 + F_CO + F_H2 + F_H2O

    y_CH4, y_CO2, y_CO, y_H2, y_H2O = np.array([F_CH4, F_CO2, F_CO, F_H2, F_H2O]) / F_total

    r_SRM1, r_SRM2, r_WGS, r_DRM = reaction_rates(y_CH4, y_CO2, y_CO, y_H2, y_H2O, P, T)

    dF_CH4_dW = -r_DRM - r_SRM1 - r_SRM2
    dF_CO2_dW = -r_DRM + r_SRM2 + r_WGS
    dF_CO_dW  =  2*r_DRM + r_SRM1 - r_WGS
    dF_H2_dW  =  2*r_DRM + 3*r_SRM1 + 4*r_SRM2 + r_WGS
    dF_H2O_dW = -r_SRM1 - 2*r_SRM2 - r_WGS

    MW = np.array([16.04, 44.01, 28.01, 2.016, 18.015])
    M_mix = np.dot(MW, [y_CH4, y_CO2, y_CO, y_H2, y_H2O]) / 1000.0
    rho_g = P * M_mix / (R * T)
    v_s = (F_total/ Nt) * R * T / (P * Ac)

    mu_i = {sp: mu_T(mu_ref[sp], T) for sp in mu_ref}
    species = list(mu_i.keys())
    phiw = {}
    for i in species:
        for j in species:
            if i == j:
                phiw[(i, j)] = 1.0
            else:
                phiw[(i, j)] = (1.0 / np.sqrt(8.0)) * (1.0 + np.sqrt(mu_i[i] / mu_i[j]) * (M_vals[j] / M_vals[i])**0.25) / np.sqrt(1.0 + M_vals[i] / M_vals[j])
    y_frac = {"CH4": y_CH4, "CO2": y_CO2, "CO": y_CO, "H2": y_H2, "H2O": y_H2O}
    num = den = 0.0
    for i in species:
        sum_phi = sum(y_frac[j] * phiw[(i, j)] for j in species)
        num += y_frac[i] * mu_i[i]
        den += y_frac[i] * sum_phi
    mu_mix = num / den

    mu_profile_vals.append(mu_mix)
    W_profile_vals.append(W)
    T_profile_vals.append(T)

    dP_dW = -(1 / (rho_B * Ac)) * ((150 * (1 - eps)**2 * mu_mix * v_s) / (eps**3 * dp**2) + (1.75 * (1 - eps) * rho_g * v_s**2) / (eps**3 * dp))
    
    # Calores de reaccióm

    # ΔH° a 25°C (298 K)
    dH_ref = {'SRM1': 206.1e3,'SRM2': 164.9e3,'WGS':  -41.2e3,'DRM':  247.3e3} # [J/mol]

    # Cálculo de ΔCp
    dCp = {'SRM1': (Cp_gases['CO'] + 3*Cp_gases['H2']) - (Cp_gases['CH4'] + Cp_gases['H2O']),'SRM2': (Cp_gases['CO2'] + 4*Cp_gases['H2']) - (Cp_gases['CH4'] + 2*Cp_gases['H2O']),'WGS':  (Cp_gases['CO2'] + Cp_gases['H2']) - (Cp_gases['CO'] + Cp_gases['H2O']),'DRM':  (2*Cp_gases['CO'] + 2*Cp_gases['H2']) - (Cp_gases['CH4'] + Cp_gases['CO2'])}

    # Calcular ΔH(T) usando la ecuación ΔH(T) = ΔH° + ΔCp(T - Tref)
    dH = {
        key: dH_ref[key] + dCp[key] * (T - 298.15)
        for key in dH_ref
    }

    # Área intercambio de calor por unidad de volumen de reactor
    a = Nt * (4 / Dt) # [1/m]

    if r == 1: # Isotérmico
        dH = {'SRM1': 0, 'SRM2': 0, 'WGS' : 0, 'DRM' : 0} 
        U = 0 # [W/m^2*K]
        m_c = 1e-12 # [kg/s]

    elif r == 2: # Adiabático
        U = 0.0 # [W/m^2*K]          
        m_c = 1e-12 # [kg/s]

    elif r == 3: # Cocorriente
        U = 185 # [W/m^2*K]
        m_c = 5 # [kg/s]

    elif r == 4: # Contracorriente
        U = 185 # [W/m^2*K] 
        m_c = -5 # [kg/s]
    
    elif r == 5: # Pared constante
        U = 185 # [W/m^2*K]
        m_c = 1e12 # [kg/s]
        
    # Cambio de temperatura
    sum_rj_dH = (r_SRM1 * dH['SRM1'] + r_SRM2 * dH['SRM2'] + r_WGS * dH['WGS'] + r_DRM * dH['DRM'])
    sum_FCp = (F_CH4 * Cp_gases['CH4'] + F_CO2 * Cp_gases['CO2'] + F_CO * Cp_gases['CO'] + F_H2 * Cp_gases['H2'] + F_H2O * Cp_gases['H2O'])

    dT_dW = (-sum_rj_dH - (U * a * (T - Ta)/rho_B)) / sum_FCp
    dTa_dW = (U * a * (T - Ta)) / (m_c * Cp_c * rho_B )
    

    return [dF_CH4_dW, dF_CO2_dW, dF_CO_dW, dF_H2_dW, dF_H2O_dW, dP_dW, dT_dW, dTa_dW]

# -----------------------------------------------------
# Condiciones iniciales
# -----------------------------------------------------
W0, Wf = 0.0, 3 # [kg]
T0 = 800 + 273.15  # [K]
Ta0 = 1000 + 273.15 # [K]
P0 = 0.8e6  # [Pa]
F_ini_CH4 = 85000.0 / (3600 * Nt) # [mol/s]
F_ini_CO2 = F_ini_CH4 * CO2_CH4_ratio # [mol/s]
F_ini_CO = F_ini_CH4 * CO_CH4_ratio # [mol/s]
F_ini_H2 = F_ini_CH4 * H2_CH4_ratio # [mol/s]
F_ini_H2O = F_ini_CH4 * H2O_CH4_ratio # [mol/s]
F0 = [F_ini_CH4, F_ini_CO2, F_ini_CO, F_ini_H2, F_ini_H2O, P0, T0, Ta0]

# -----------------------------------------------------
# Meta de producción H2
# -----------------------------------------------------
M_H2 = 2.016e-3 #[kg/mol]
H2_target_kg_per_day = 10000.0 / Nt # [kg/dia]
mol_H2_target_per_s = (H2_target_kg_per_day / M_H2) / 86400.0 # [mol/s]

def event_H2_target(W, F):
    return F[3] - mol_H2_target_per_s
event_H2_target.terminal = True
event_H2_target.direction = 1

# -----------------------------------------------------
# Integración
# -----------------------------------------------------
sol = solve_ivp(reactor_odes, (W0, Wf), F0, dense_output=True, rtol=1e-8, atol=1e-11, events=event_H2_target, method='Radau')

if len(sol.t_events[0]) > 0:
    
    print("\n --La simulación se detuvo al alcanzar el flujo de H2 deseado--\n")
    W_target = sol.t_events[0][0]
    W_vals = np.linspace(W0, W_target, 400)
    FCH4, FCO2, FCO, FH2, FH2O, P_vals, T_vals, Ta_vals = sol.sol(W_vals)

else:
    print("\n--No se logró obtener el flujo de H2 deseado--\n")
    W_vals = np.linspace(W0, Wf, 400)
    FCH4, FCO2, FCO, FH2, FH2O, P_vals, T_vals, Ta_vals  = sol.sol(W_vals)

# -----------------------------------------------------
# Resultados
# -----------------------------------------------------
if len(sol.t_events[0]) > 0:
    V_tubo = W_target / rho_B

X_CH4 = (F_ini_CH4 - FCH4) / F_ini_CH4
X_CO2 = (F_ini_CO2 - FCO2) / F_ini_CO2
X_H2O = (F_ini_H2O - FH2O) / F_ini_H2O
yield_H2_CH4 = FH2[-1] / (F_ini_CH4 - FCH4[-1])
yield_CO_CH4 = FCO[-1] / (F_ini_CH4 - FCH4[-1])
H2_CO2_ratio = FH2[-1] / FCO2[-1]
H2_CO_ratio = FH2[-1] / FCO[-1]
y_H2 = FH2[-1] / (FH2[-1] + FCO[-1] + FCO2[-1] + FCH4[-1] + FH2O[-1])
deltaP = abs(P_vals[0] - P_vals[-1])

print("=== RESULTADOS DEL REACTOR ===")

if len(sol.t_events[0]) > 0:    
    print("\n --- Meta de producción ---")
    print(f'Número de tubos: {Nt}')
    print(f'Diámetro de cada tubo: {Dt} m')
    print(f"Altura de cada tubo: {V_tubo/Ac:.3f} m")
    print(f'Volumen de cada tubo: {V_tubo * 1000:.3f} L')
    print(f"Para la meta de {H2_target_kg_per_day * Nt} kg de H2, se necesita {W_target * Nt:.3f} kg de catalizador ({W_target:.3f} kg por tubo).")
    print(f"El volumen del reactor es de {V_tubo * Nt * 1000:.3f} L.")
    


print("\n --- Conversiones ---")
print(f"Conversión CH4 = {X_CH4[-1]*100:.3f} %")
print(f"Conversión CO2 = {X_CO2[-1]*100:.3f} %")
print(f"Conversión H2O = {X_H2O[-1]*100:.3f} %")

print("\n --- Rendimientos ---")
print(f"Rendimiento H2/CH4 = {yield_H2_CH4:.3f}")
print(f"Rendimiento CO/CH4 = {yield_CO_CH4:.3f}")

print("\n --- Selectividades y fracciones ---")
print(f"H2/CO2 = {H2_CO2_ratio:.3f}")
print(f"H2/CO = {H2_CO_ratio:.3f}")
print(f"Fracción molar H2 = {y_H2:.4f}")

print("\n --- Presión ---")
print(f"Presión inicial: {P_vals[0]/1e5:.2f} bar")
print(f"Presión final: {P_vals[-1]/1e5:.2f} bar")
print(f"Caída de presión ΔP = {deltaP:.1f} Pa")
print(f"Caída de presión: {(deltaP/P_vals[0])*100:.3f} %")

# -----------------------------------------------------
# Gráficas
# -----------------------------------------------------
# --- Flujos ---
plt.figure(figsize=(8,6))
plt.plot(W_vals, FCH4*3600, label="CH₄")
plt.plot(W_vals, FCO2*3600, label="CO₂")
plt.plot(W_vals, FCO*3600, label="CO")
plt.plot(W_vals, FH2*3600, label="H₂")
plt.plot(W_vals, FH2O*3600, label="H₂O")
plt.xlabel("W (kg de catalizador)")
plt.ylabel("Flujo molar (mol/h)")
plt.title("Perfil de flujos, PBR multitubular")
plt.grid(True)
plt.legend() 
plt.tight_layout()

# --- Presión ---
plt.figure(figsize=(8,6))
plt.plot(W_vals, P_vals/1e5, lw=2)
plt.xlabel("W (kg de catalizador)")
plt.ylabel("Presión (bar)")
plt.title("Caída de presión (Ergun, por 1 tubo)")
plt.grid(True)
plt.tight_layout()

# --- Temperatura ---
if r == 1 or r == 2:
    plt.figure(figsize=(8,6))
    plt.plot(W_vals, T_vals-273.15, label="T", lw=2)
    plt.xlabel("W (kg de catalizador)")
    plt.ylabel("Temperatura (°C)")
    plt.title("Perfil de Temperatura (por 1 tubo)")
    plt.legend()
    plt.grid(True)
    plt.tight_layout()
else:
    plt.figure(figsize=(8,6))
    plt.plot(W_vals, T_vals-273.15, label="T", lw=2)
    plt.plot(W_vals, Ta_vals-273.15, label="Ta", lw=2)
    plt.xlabel("W (kg de catalizador)")
    plt.ylabel("Temperatura (°C)")
    plt.title("Perfil de Temperatura (por 1 tubo)")
    plt.legend()
    plt.grid(True)
    plt.tight_layout()

plt.show()

    
