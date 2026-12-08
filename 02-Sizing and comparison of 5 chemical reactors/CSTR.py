import numpy as np

# ======================================================
#  DRY REFORMING OF METHANE (DRM) - CSTR MODEL
#  Basado en Park et al., Fuel 115 (2014) 357–365
# ======================================================

# --- Datos generales ---
R = 8.314                 # J/mol·K
T = 1073.15               # K (800 °C)
T_ref = 1123.15           # K
P = 1e6                   # Pa (1 MPa)
X = 0.5153                # Fracción de conversión de CH4
CO2_CH4_ratio = 1.5       # Relación molar de alimentación CO2/CH4
eta = 0.1                 # Efectividad (limitaciones difusionales)

# --- Condiciones de alimentación (por 1 mol CH4) ---
n_CH4_in = 1.0
n_CO2_in = CO2_CH4_ratio
n_CO_in = 0.0
n_H2_in = 0.0

# --- Parámetros cinéticos (Park et al., 2014, Tabla 2) ---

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

# --- Cálculo de composición de salida ---
CH4_reacted = X * n_CH4_in
extent_DRM = CH4_reacted

n_CH4_out = n_CH4_in - CH4_reacted
n_CO2_out = n_CO2_in - extent_DRM
n_CO_out = n_CO_in + 2 * extent_DRM
n_H2_out = n_H2_in + 2 * extent_DRM

# Totales y fracciones molares
n_tot = n_CH4_out + n_CO2_out + n_CO_out + n_H2_out
y_CH4 = n_CH4_out / n_tot
y_CO2 = n_CO2_out / n_tot
y_CO = n_CO_out / n_tot
y_H2 = n_H2_out / n_tot

# --- Fugacidades (gas ideal) ---
f_CH4 = y_CH4 * P
f_CO2 = y_CO2 * P
f_CO = y_CO * P
f_H2 = y_H2 * P

# --- Velocidad de reacción (mol/(g_cat·h)) ---
r_DRM = k_DRM_app * (f_CH4 * f_CO2 - (f_H2**2 * f_CO**2) / Kp_DRM) / ( (1 + K_CH4 * f_CH4 + K_CO * f_CO) * (1 + K_CO2 * f_CO2))
r_DRM_abs = eta * abs(r_DRM)

# ======================================================
# NUEVO BLOQUE: DENSIDAD DEL LECHO CON DILUYENTE INERTE
# ======================================================

# --- Propiedades del catalizador y diluyente ---
rho_cat = 1500.0    # kg/m³ (densidad del catalizador, Ni–CeO2/MgAl2O4)
rho_dil = 1800    # kg/m³ (densidad del diluyente, Al2O3)
epsilon_b = 0.40    # porosidad interparticular (vacíos entre pellets)
f_cat = 0.05 / (0.05 + 1)  # fracción másica de catalizador (según artículo: 50 mg cat + 1 g diluyente)

# --- Densidad efectiva del sólido (mezcla cat + diluyente) ---
rho_solid_eff = f_cat * rho_cat + (1 - f_cat) * rho_dil  # kg/m³

# --- Densidad aparente del lecho (considerando porosidad) ---
rho_B = (1 - epsilon_b) * rho_solid_eff  # kg/m³

r_vol = r_DRM_abs * rho_B * 1000 / 3600 * f_cat  # mol/(m³·s)

# --- Flujo molar de CH4 ---
F_CH4_0 = 57.4 / (2 * X)  # mol/s de CH4 alimentado

# --- Volumen del CSTR ---
V_CSTR = (F_CH4_0 * X) / r_vol  # m³

# ======================================================
#  RESULTADOS
# ======================================================
print("============================================")
print("   DRY REFORMING OF METHANE - DRM ONLY (CSTR)")
print("============================================")
print(f"T = {T-273.15:.1f} °C,  P = {P/1e6:.1f} MPa")
print(f"Feed ratio CO2/CH4 = {CO2_CH4_ratio}")
print(f"Conversion X_CH4 = {X}")
print("--------------------------------------------")
print(f"r_DRM = {r_DRM:.3e} mol/(g_cat·h)")
print(f"r_vol = {r_vol:.3e} mol/(m³·s)")
print(f"Volumen del CSTR = {V_CSTR:.3e} m³ ({V_CSTR*1000:.3e} L)")
print("============================================")
