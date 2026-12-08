import numpy as np

# ======================================================
#  CSTR CON MEMBRANA PARA DRY REFORMING DE METANO
# ======================================================

R = 8.314                 # J/mol·K
T = 1073.15               # K (800 °C)
T_ref = 1123.15           # K
P = 1e6                   # Pa (1 MPa)
CO2_CH4_ratio = 1.5
eta = 0.1

# --- Conversión de CH4 ---
X = 0.5153

# --- Alimentación (por mol CH4) ---
n_CH4_in = 1.0
n_CO2_in = CO2_CH4_ratio
n_CO_in = 0.0
n_H2_in = 0.0

# --- Parámetros cinéticos (Park et al., 2014) ---
k_DRM_app = (2.91e-7 * np.exp(-234851 / R * (1/T - 1/T_ref)))
K_CO2 = 5.97e-7 * np.exp(52670 / (R * T))
K_CO = 8.23e-10 * np.exp(70650 / (R * T))
K_CH4 = 6.65e-9 * np.exp(38280 / (R * T))

# --- Constantes de equilibrio ---
ln_Kp_WGS = -12.11 + 5318.69/T + 1.01*np.log(T) + 1.14e-4*T
ln_Kp_SRM1 = 2.48 - 22920.6/T + 7.19*np.log(T) - 2.95e-3*T
Kp_WGS = np.exp(ln_Kp_WGS)
Kp_SRM1 = np.exp(ln_Kp_SRM1)
Kp_DRM = Kp_SRM1 / Kp_WGS

# ======================================================
#  CÁLCULO BASE DE COMPOSICIONES SIN MEMBRANA
# ======================================================
CH4_reacted = X * n_CH4_in
extent_DRM = CH4_reacted

n_CH4_out = n_CH4_in - CH4_reacted
n_CO2_out = n_CO2_in - extent_DRM
n_CO_out = n_CO_in + 2 * extent_DRM
n_H2_out = n_H2_in + 2 * extent_DRM

n_tot = n_CH4_out + n_CO2_out + n_CO_out + n_H2_out
y_CH4 = n_CH4_out / n_tot
y_CO2 = n_CO2_out / n_tot
y_CO = n_CO_out / n_tot
y_H2 = n_H2_out / n_tot

# ======================================================
#  BLOQUE DE MEMBRANA
# ======================================================
A_m = 1             # m² (área efectiva de membrana)
P_m = 4.57e-3             # mol·m⁻¹·s⁻¹·Pa⁻⁰.⁵
P_perm = 1e3           # Pa (lado permeado ~ vacío)

# Presión parcial de H2 dentro del reactor
P_H2_ret = y_H2 * P

# Flujo de permeación de H2 (mol/(m²·s))
J_H2 = P_m * (np.sqrt(P_H2_ret) - np.sqrt(P_perm))
F_H2_perm = J_H2 * A_m  # mol/s

# ======================================================
#  PROPIEDADES DEL LECHO Y VELOCIDAD DE REACCIÓN
# ======================================================
rho_cat = 1500.0
rho_dil = 1800.0
epsilon_b = 0.40
f_cat = 0.05 / (0.05 + 1)
rho_solid_eff = f_cat * rho_cat + (1 - f_cat) * rho_dil
rho_B = (1 - epsilon_b) * rho_solid_eff

# Tasa de reacción molar (mol/(g_cat·h))
r_DRM = k_DRM_app * (y_CH4*P * y_CO2*P - (y_H2**2 * y_CO**2 * P**2) / Kp_DRM) / (
    (1 + K_CH4*y_CH4*P + K_CO*y_CO*P)*(1 + K_CO2*y_CO2*P)
)
r_DRM_abs = eta * abs(r_DRM)

# Convertir a tasa volumétrica (mol/(m³·s))
r_vol = r_DRM_abs * 1000 * rho_B * f_cat / 3600

# ======================================================
#  CÁLCULO DEL VOLUMEN (BALANCE DE H2)
# ======================================================
F_H2_in = 0.0                # mol/s
F_H2_out = 57.4              # mol/s (dato del problema)
r_H2 = 2 * r_vol             # mol/(m³·s)

V_CSTR_mem = (F_H2_out - F_H2_in + F_H2_perm) / r_H2

# ======================================================
#  RESULTADOS
# ======================================================
print("============================================")
print("     CSTR CON MEMBRANA SELECTIVA A H₂")
print("============================================")
print(f"T = {T-273.15:.1f} °C,  P = {P/1e6:.1f} MPa")
print(f"Relación CO2/CH4 = {CO2_CH4_ratio}")
print("--------------------------------------------")
print(f"r_vol (CH4) = {r_vol:.3e} mol/(m³·s)")
print(f"r_H2 = {r_H2:.3e} mol/(m³·s)")
print(f"J_H2 = {J_H2:.3e} mol/(m²·s)")
print(f"F_H2_perm = {F_H2_perm:.3e} mol/s")
print("--------------------------------------------")
print(f"Flujo H2 salida = {F_H2_out:.3e} mol/s")
print(f"Volumen del CSTR (balance H2) = {V_CSTR_mem:.3e} m³")
print("============================================")
