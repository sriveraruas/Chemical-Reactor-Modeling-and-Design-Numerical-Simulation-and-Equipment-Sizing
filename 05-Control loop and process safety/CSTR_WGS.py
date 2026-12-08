# ======================================================
#  REFORMADO MIXTO DE METANO - CSTR ADIABATICO, SOLO WGS
# ======================================================
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import least_squares
from scipy.optimize import root_scalar

# ----------------------------
# Parámetros generales
# ----------------------------
R = 8.314  # J/mol·K
T_in = 1073.15  # K (800 °C) 
T_ref = 1123.15  # K
P0 = 0.8e6  # Pa
CO2_CH4_ratio = 0.3
H2O_CH4_ratio = 1.7
CO_CH4_ratio = 1
H2_CH4_ratio = 1

# ----------------------------
# Factores de efectividad y conversión de unidades
# ----------------------------
EFE_R_DRM  = 0
EFE_R_SRM2 = 0
EFE_R_SRM1 = 0
EFE_R_WGS  = 1
conv_mass = 1000.0 / 3600.0  # mol/(g·h) -> mol/(kg·s)

# ----------------------------
# Funciones cinéticas y termodinámicas
# ----------------------------
def k_apparent(T):
    k_SRM1_app = 4.72e6 * np.exp(-232477 / R * (1 / T - 1 / T_ref))
    k_SRM2_app = 1.89e3 * np.exp(-267760 / R * (1 / T - 1 / T_ref))
    k_WGS_app = 1.06e-3 * np.exp(-71537 / R * (1 / T - 1 / T_ref))
    k_DRM_app = 2.91e-7 * np.exp(-234851 / R * (1 / T - 1 / T_ref))
    return k_SRM1_app, k_SRM2_app, k_WGS_app, k_DRM_app

def adsorption_consts(T):
    K_CO2 = 5.97e-7 * np.exp(52670 / (R * T))
    K_CO = 8.23e-10 * np.exp(70650 / (R * T))
    K_H2 = 6.12e-14 * np.exp(82900 / (R * T))
    K_CH4 = 6.65e-9 * np.exp(38280 / (R * T))
    K_H2O = 1.77e5 * np.exp(-88680 / (R * T))
    return K_CO2, K_CO, K_H2, K_CH4, K_H2O

def Kp_consts(T):
    ln_Kp_WGS = -12.11 + 5318.69 / T + 1.01 * np.log(T) + 1.14e-4 * T
    ln_Kp_SRM1 = 2.48 - 22920.6 / T + 7.19 * np.log(T) - 2.95e-3 * T
    Kp_WGS = np.exp(ln_Kp_WGS)
    Kp_SRM1 = np.exp(ln_Kp_SRM1)
    Kp_DRM = Kp_SRM1 / Kp_WGS
    Kp_SRM2 = Kp_SRM1 * Kp_WGS
    return Kp_SRM1, Kp_SRM2, Kp_WGS, Kp_DRM

# ----------------------------
# Tasas de reacción. Devuelven r en mol/(kg·s)
# ----------------------------
def reaction_rates(y_CH4, y_CO2, y_CO, y_H2, y_H2O, P, T):
    
    f_CH4 = y_CH4 * P
    f_CO2 = y_CO2 * P
    f_CO  = y_CO  * P
    f_H2  = y_H2  * P
    f_H2O = y_H2O * P

    f_H2_safe = max(f_H2, 1e-20)

    k_SRM1_app, k_SRM2_app, k_WGS_app, k_DRM_app = k_apparent(T)
    Kp_SRM1, Kp_SRM2, Kp_WGS, Kp_DRM = Kp_consts(T)
    K_CO2, K_CO, K_H2, K_CH4, K_H2O = adsorption_consts(T)

    denom_ads = (1 + K_CO*f_CO + K_H2*f_H2 + K_CH4*f_CH4 + K_H2O*(f_H2O/f_H2_safe))**2

    r_SRM1 = k_SRM1_app * (f_CH4*f_H2O - (f_H2**3 * f_CO)/Kp_SRM1) / (f_H2_safe**2.5 * denom_ads)
    r_SRM2 = k_SRM2_app * (f_CH4*(f_H2O**2) - (f_H2**4 * f_CO2)/Kp_SRM2) / (f_H2_safe**3.5 * denom_ads)
    r_WGS  = k_WGS_app  * (f_CO*f_H2O - f_CO2*f_H2/Kp_WGS) / (f_H2_safe * denom_ads)
    r_DRM  = k_DRM_app  * (f_CH4*f_CO2 - (f_H2**2 * f_CO**2)/Kp_DRM) / ((1 + K_CH4*f_CH4 + K_CO*f_CO)*(1 + K_CO2*f_CO2))

    # Convertir a mol/(kg·s) 
    r_SRM1 *= conv_mass * EFE_R_SRM1
    r_SRM2 *= conv_mass * EFE_R_SRM2
    r_WGS  *= conv_mass * EFE_R_WGS
    r_DRM  *= conv_mass * EFE_R_DRM

    return r_SRM1, r_SRM2, r_WGS, r_DRM

# ----------------------------
# Condiciones de alimentación 
# ----------------------------
F_in_CH4 = 85000.0 / 3600.0   # mol/s
F_in_CO2 = F_in_CH4 * CO2_CH4_ratio # mol/s
F_in_CO  = F_in_CH4 * CO_CH4_ratio # mol/s
F_in_H2  = F_in_CH4 * H2_CH4_ratio # mol/s
F_in_H2O = F_in_CH4 * H2O_CH4_ratio # mol/s
F_in = np.array([F_in_CH4, F_in_CO2, F_in_CO, F_in_H2, F_in_H2O])


# ----------------------------
# Masa catalizador
# ----------------------------
W_design = 162.0

# ----------------------------
# Propiedades para la transferencia de calor
# ----------------------------
Cp_gases = {'CH4': 72.8, 'CO2': 54.3, 'CO': 33.3, 'H2': 30.1, 'H2O': 41.3}  # J/mol·K
dH_ref = {'SRM1': 206.1e3, 'SRM2': 164.9e3, 'WGS': -41.2e3, 'DRM': 247.3e3}  # J/mol

def reaction_enthalpies(T):
    dCp = {}
    dCp['SRM1'] = (Cp_gases['CO'] + 3*Cp_gases['H2']) - (Cp_gases['CH4'] + Cp_gases['H2O'])
    dCp['SRM2'] = (Cp_gases['CO2'] + 4*Cp_gases['H2']) - (Cp_gases['CH4'] + 2*Cp_gases['H2O'])
    dCp['WGS']  = (Cp_gases['CO2'] + Cp_gases['H2']) - (Cp_gases['CO'] + Cp_gases['H2O'])
    dCp['DRM']  = (2*Cp_gases['CO'] + 2*Cp_gases['H2']) - (Cp_gases['CH4'] + Cp_gases['CO2'])
    dH_T = {}
    for key in dH_ref:
        dH_T[key] = dH_ref[key] + dCp[key] * (T - 298.15)
    return dH_T

a = 0       # m^-1 
U = 0     # W/m2K
Ta = 0    # K

# ----------------------------
# Sistema de ecuaciones del CSTR 
# ----------------------------
def cstr_with_energy_residuals(vars_vec):
    F_CH4, F_CO2, F_CO, F_H2, F_H2O, T = vars_vec
    F_total = F_CH4 + F_CO2 + F_CO + F_H2 + F_H2O
    if F_total <= 0:
        F_total = 1e-20

    y_CH4 = F_CH4 / F_total
    y_CO2 = F_CO2 / F_total
    y_CO = F_CO / F_total
    y_H2 = F_H2 / F_total
    y_H2O = F_H2O / F_total

    r_SRM1, r_SRM2, r_WGS, r_DRM = reaction_rates(y_CH4, y_CO2, y_CO, y_H2, y_H2O, P0, T)

    dF_CH4_dW = - (r_DRM + r_SRM1 + r_SRM2)
    dF_CO2_dW = - r_DRM + r_SRM2 + r_WGS
    dF_CO_dW  = 2*r_DRM + r_SRM1 - r_WGS
    dF_H2_dW  = 2*r_DRM + 3*r_SRM1 + 4*r_SRM2 + r_WGS
    dF_H2O_dW = - r_SRM1 - 2*r_SRM2 - r_WGS

    # Molares (mol/s)
    res1 = F_in_CH4 - F_CH4 + W_design * dF_CH4_dW
    res2 = F_in_CO2 - F_CO2 + W_design * dF_CO2_dW
    res3 = F_in_CO  - F_CO  + W_design * dF_CO_dW
    res4 = F_in_H2  - F_H2  + W_design * dF_H2_dW
    res5 = F_in_H2O - F_H2O + W_design * dF_H2O_dW

    # Energía (J/s)
    Q_dot = U * a * (Ta - T)
    sum_FCp = (F_CH4 * Cp_gases['CH4'] + F_CO2 * Cp_gases['CO2'] + F_CO * Cp_gases['CO'] + F_H2 * Cp_gases['H2'] + F_H2O * Cp_gases['H2O'])
    dH_T = reaction_enthalpies(T)

    H_rx_rate = W_design * (r_SRM1 * dH_T['SRM1'] + r_SRM2 * dH_T['SRM2'] + r_WGS * dH_T['WGS'] + r_DRM * dH_T['DRM'])

    res_energy = (Q_dot - sum_FCp * (T - T_in) - H_rx_rate) / 1e3 # scale energy residual to kJ/s to match magnitudes of molar residuals

    return np.array([res1, res2, res3, res4, res5, res_energy])

# ----------------------------
# Resolver con least_squares con bounds para garantizar F_out >= tiny
# ----------------------------
x0 = np.array([0.5 * F_in_CH4, 0.5 * F_in_CO2, 0.1 * F_in_CO2, 1.0 * F_in_CO2, 1.0 * F_in_H2O, T_in])

lower = np.concatenate([np.ones(5) * 1e-12, np.array([500.0])])
upper = np.concatenate([np.ones(5) * np.inf, np.array([1400.0])])

res = least_squares(cstr_with_energy_residuals, x0, bounds=(lower, upper), xtol=1e-8, ftol=1e-8, gtol=1e-8, max_nfev=20000, method='trf')

if not res.success:
    print('La solución no convergió')
    quit()

F_CH4_out, F_CO2_out, F_CO_out, F_H2_out, F_H2O_out, T_out = res.x
F_out_total = F_CH4_out + F_CO2_out + F_CO_out + F_H2_out + F_H2O_out

# ----------------------------
# Resultados 
# ----------------------------
X_CH4 = (F_in_CH4 - F_CH4_out) / F_in_CH4
X_CO2 = (F_in_CO2 - F_CO2_out) / F_in_CO2 
X_H2O = (F_in_H2O - F_H2O_out) / F_in_H2O

yield_H2_CH4 = F_H2_out / (F_in_CH4 - F_CH4_out) 
yield_CO_CH4 = F_CO_out / (F_in_CH4 - F_CH4_out) 

H2_CO2_ratio = F_H2_out / F_CO2_out 
H2_CO_ratio = F_H2_out / F_CO_out 

y_H2 = F_H2_out / F_out_total


print("=== RESULTADOS CSTR NO ISOTÉRMICO ===\n")

print(f"Temperatura de operación: {T_out:.3f} K ({T_out-273.15}°C)")

print(f"\nMas de catalizador (W) usado: {W_design:.3f} kg")

print("\n--- Flujos de salida (mol/s) ---")
print(f"CH4_in = {F_in_CH4:.3f}")
print(f"CO2_in = {F_in_CO2:.3f}")
print(f"CO_in  = {F_in_CO:.3f}")
print(f"H2_in  = {F_in_H2:.3f}")
print(f"H2O_in = {F_in_H2O:.3f}")

print("\n--- Flujos de salida (mol/s) ---")
print(f"CH4_out = {F_CH4_out:.3f}")
print(f"CO2_out = {F_CO2_out:.3f}")
print(f"CO_out  = {F_CO_out:.3f}")
print(f"H2_out  = {F_H2_out:.3f}")
print(f"H2O_out = {F_H2O_out:.3f}")

print("\n--- Conversiones ---")
print(f"Conversión CH4 = {X_CH4*100:.3f} %")
print(f"Conversión CO2 = {X_CO2*100:.3f} %")
print(f"Conversión H2O = {X_H2O*100:.3f} %")

print("\n--- Rendimientos ---")
print(f"Rendimiento H2/CH4 = {yield_H2_CH4:.3f}")
print(f"Rendimiento CO/CH4 = {yield_CO_CH4:.3f}")

print("\n--- Selectividades y fracción molar de H2 ---")
print(f"H2/CO2 = {H2_CO2_ratio:.3f}")
print(f"H2/CO = {H2_CO_ratio:.3f}")
print(f"Fracción molar H2 en salida = {y_H2:.4f}")

# -----------------------------------------------------
# Gráficas
# -----------------------------------------------------

# Flujos molares
labels = ['CH4','CO2','CO','H2','H2O']
F_in_list  = [F_in_CH4, F_in_CO2, F_in_CO, F_in_H2, F_in_H2O]
F_out_list = [F_CH4_out, F_CO2_out, F_CO_out, F_H2_out, F_H2O_out]
x = np.arange(len(labels))
width = 0.35
plt.figure(figsize=(8,5))
plt.bar(x - width/2, np.array(F_in_list)*3600.0, width, label='in (mol/h)')
plt.bar(x + width/2, np.array(F_out_list)*3600.0, width, label='out (mol/h)')
plt.xticks(x, labels)
plt.ylabel('Flujo molar (mol/h)')
plt.title('Flujos alimentación vs salida - CSTR no isotérmico')
plt.legend()
plt.grid(True, axis='y', linestyle='--', alpha=0.6)
plt.tight_layout()

plt.show()
"""""
# Multiples estados estacionarios

T_range = np.linspace(800, 1600, 60)
Q_list = []
Hrx_list = []

print("\n--- Calculando curvas para multiefectos del CSTR... ---")

for T_test in T_range:

    # Resolver el CSTR a temperatura fija T_test
    def residuals_multistate(F_out_vec):
        F_CH4, F_CO2, F_CO, F_H2, F_H2O = F_out_vec
        F_total = F_CH4 + F_CO2 + F_CO + F_H2 + F_H2O
        if F_total <= 0:
            F_total = 1e-20

        y_CH4 = F_CH4 / F_total
        y_CO2 = F_CO2 / F_total
        y_CO  = F_CO  / F_total
        y_H2  = F_H2  / F_total
        y_H2O = F_H2O / F_total

        # tasas cinéticas a T_test
        r_SRM1, r_SRM2, r_WGS, r_DRM = reaction_rates(y_CH4, y_CO2, y_CO, y_H2, y_H2O, P0, T_test)

        # balances de materia
        dF_CH4 = - (r_DRM + r_SRM1 + r_SRM2)
        dF_CO2 = - r_DRM + r_SRM2 + r_WGS
        dF_CO  =   2*r_DRM + r_SRM1 - r_WGS
        dF_H2  =   2*r_DRM + 3*r_SRM1 + 4*r_SRM2 + r_WGS
        dF_H2O = - r_SRM1 - 2*r_SRM2 - r_WGS

        eq1 = F_in_CH4 - F_CH4 + W_design * dF_CH4
        eq2 = F_in_CO2 - F_CO2 + W_design * dF_CO2
        eq3 = F_in_CO  - F_CO  + W_design * dF_CO
        eq4 = F_in_H2  - F_H2  + W_design * dF_H2
        eq5 = F_in_H2O - F_H2O + W_design * dF_H2O

        return np.array([eq1, eq2, eq3, eq4, eq5])

    # -----------------------------------------------------
    # Resolver para F_out(T_test)
    # -----------------------------------------------------
    x0_multistate = np.maximum(0.5 * F_in, 1e-12)

    sol_T = least_squares(residuals_multistate, x0_multistate, bounds=(1e-12, np.inf),xtol=1e-12, ftol=1e-12, gtol=1e-12, max_nfev=2000)

    if not sol_T.success:
        Q_list.append(np.nan)
        Hrx_list.append(np.nan)
        continue

    F_CH4_t, F_CO2_t, F_CO_t, F_H2_t, F_H2O_t = sol_T.x
    F_total_t = F_CH4_t + F_CO2_t + F_CO_t + F_H2_t + F_H2O_t

    # Composiciones a T_test
    y_CH4 = F_CH4_t / F_total_t
    y_CO2 = F_CO2_t / F_total_t
    y_CO  = F_CO_t  / F_total_t
    y_H2  = F_H2_t  / F_total_t
    y_H2O = F_H2O_t / F_total_t

    # -----------------------------------------------------
    # Calcular tasas con F_out(T_test)
    # -----------------------------------------------------
    r_SRM1, r_SRM2, r_WGS, r_DRM = reaction_rates(y_CH4, y_CO2, y_CO, y_H2, y_H2O, P0, T_test)

    # Entalpías a T_test
    dH_T = reaction_enthalpies(T_test)

    # Calor de reacción (kJ/s)
    H_rx_test = W_design * (r_SRM1*dH_T['SRM1'] + r_SRM2*dH_T['SRM2'] +r_WGS *dH_T['WGS'] +r_DRM *dH_T['DRM']) / 1e3

    # Calor aportado (kJ/s)
    Q_test = U * a * (Ta - T_test) / 1e3

    Q_list.append(Q_test)
    Hrx_list.append(H_rx_test)

plt.figure(figsize=(8,6))
plt.plot(T_range, Q_list, label="Calor aportado")
plt.plot(T_range, Hrx_list, label="Calor de reacción")
plt.xlabel("Temperatura (K)")
plt.ylabel("Energía (kJ/s)")
plt.title("Multiestados")
plt.grid(True, linestyle="--", alpha=0.6)
plt.legend()
plt.tight_layout()
plt.show()
"""""