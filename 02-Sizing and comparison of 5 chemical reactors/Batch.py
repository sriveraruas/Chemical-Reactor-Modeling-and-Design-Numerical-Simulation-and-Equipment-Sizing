import numpy as np
from scipy.integrate import simpson

# ======================================================
#  DRY REFORMING OF METHANE (BATCH REACTOR)
# ======================================================

R = 8.314                 # J/mol·K
T = 1073.15               # K (800 °C)
T_ref = 1123.15           # K
P = 1e6                   # Pa (1 MPa)
X_final = 0.5153          # fracción de conversión final
CO2_CH4_ratio = 1.5
eta = 0.1

# --- Composición inicial ---
n_CH4_in = 1.0
n_CO2_in = CO2_CH4_ratio
n_CO_in = 0.0
n_H2_in = 0.0
n_tot_in = n_CH4_in + n_CO2_in

# --- Presiones parciales iniciales ---
y_CH4_0 = n_CH4_in / n_tot_in
f_CH4_0 = y_CH4_0 * P
C_A0 = f_CH4_0 / (R * T)  # mol/m³

# --- Parámetros cinéticos ---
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


# --- Propiedades del catalizador y diluyente ---
rho_cat = 1500.0    # kg/m³ (densidad del catalizador, Ni–CeO2/MgAl2O4)
rho_dil = 1800    # kg/m³ (densidad del diluyente, Al2O3)
epsilon_b = 0.40    # porosidad interparticular (vacíos entre pellets)
f_cat = 0.05 / (0.05 + 1)  # fracción másica de catalizador (según artículo: 50 mg cat + 1 g diluyente)

# --- Densidad efectiva del sólido (mezcla cat + diluyente) ---
rho_solid_eff = f_cat * rho_cat + (1 - f_cat) * rho_dil  # kg/m³

# --- Densidad aparente del lecho (considerando porosidad) ---
rho_B = (1 - epsilon_b) * rho_solid_eff  # kg/m³

def r_vol_of_X(X):
    n_CH4 = n_CH4_in * (1 - X)
    n_CO2 = n_CO2_in - n_CH4_in * X
    n_CO = n_CO_in + 2 * n_CH4_in * X
    n_H2 = n_H2_in + 2 * n_CH4_in * X

    n_tot = n_CH4 + n_CO2 + n_CO + n_H2
    y_CH4, y_CO2, y_CO, y_H2 = n_CH4/n_tot, n_CO2/n_tot, n_CO/n_tot, n_H2/n_tot
    f_CH4, f_CO2, f_CO, f_H2 = y_CH4*P, y_CO2*P, y_CO*P, y_H2*P

    r_DRM = k_DRM_app * (f_CH4*f_CO2 - (f_H2**2 * f_CO**2)/Kp_DRM) / \
            ((1 + K_CH4*f_CH4 + K_CO*f_CO) * (1 + K_CO2*f_CO2))

    r_DRM_abs = eta * abs(r_DRM)
    r_vol = f_cat * r_DRM_abs * rho_B * 1000 / 3600   # mol/(m³·s)
    return r_vol

# --- Integración para obtener el tiempo total ---
X_vals = np.linspace(0, X_final, 200)
r_vals = np.array([r_vol_of_X(x) for x in X_vals])
integrand = C_A0 / r_vals

t_batch = simpson(integrand, X_vals)  # segundos

t_carga = 30  # segundos 
t_total = 2 * t_carga + t_batch

n_batch = 24*3600 / t_total  # número de lotes en 24 h

m_CH4_per_batch = ((10000 / 2.02e-3) / (2 * X_final)) / n_batch #moles de CH4 por lote

# --- Volumen del reactor (batch) ---
V_reactor = m_CH4_per_batch / C_A0  # m³

print(n_batch)

# --- Resultados ---
print("============================================")
print("   DRY REFORMING OF METHANE - BATCH REACTOR")
print("============================================")
print(f"T = {T-273.15:.1f} °C,  P = {P/1e6:.1f} MPa")
print(f"Feed ratio CO2/CH4 = {CO2_CH4_ratio}")
print(f"Conversión X_CH4 = {X_final}")
print("--------------------------------------------")
print(f"Tiempo de reacción = {t_batch/3600:.3f} h")
print(f"Tiempo de reacción = {t_batch:.3e} s")
print(f"Volumen del reactor = {V_reactor:.3e} m³")
print(f"Volumen del reactor = {V_reactor*1000:.3e} L")
print("============================================")
