import numpy as np
import matplotlib.pyplot as plt

# ======================================================
#   Curva de Levenspiel para Reactor Batch - DRM de CH4
# ======================================================

# --- Parámetros generales ---
R = 8.314
T = 1073.15
T_ref = 1123.15
P = 1e6
CO2_CH4_ratio = 1.5
eta = 0.1
X_final = 0.5153

# --- Condiciones iniciales ---
n_CH4_in = 1.0
n_CO2_in = CO2_CH4_ratio
n_CO_in = 0.0
n_H2_in = 0.0
n_tot_in = n_CH4_in + n_CO2_in

y_CH4_0 = n_CH4_in / n_tot_in
f_CH4_0 = y_CH4_0 * P
C_A0 = f_CH4_0 / (R * T)  # mol/m³

# --- Cinética (Park et al., 2014) ---
k_DRM_app = (2.91e-7 * np.exp(-234851 / R * (1/T - 1/T_ref)))
K_CO2 = 5.97e-7 * np.exp(52670 / (R * T))
K_CO = 8.23e-10 * np.exp(70650 / (R * T))
K_CH4 = 6.65e-9 * np.exp(38280 / (R * T))
ln_Kp_WGS = -12.11 + 5318.69/T + 1.01*np.log(T) + 1.14e-4*T
ln_Kp_SRM1 = 2.48 - 22920.6/T + 7.19*np.log(T) - 2.95e-3*T
Kp_WGS = np.exp(ln_Kp_WGS)
Kp_SRM1 = np.exp(ln_Kp_SRM1)
Kp_DRM = Kp_SRM1 / Kp_WGS

# --- Propiedades del catalizador / lecho ---
rho_cat = 1500.0
rho_dil = 1800.0
epsilon_b = 0.40
f_cat = 0.05 / (0.05 + 1)
rho_solid_eff = f_cat * rho_cat + (1 - f_cat) * rho_dil
rho_B = (1 - epsilon_b) * rho_solid_eff

# --- Función: velocidad de reacción volumétrica ---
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

# --- Calcular la curva de Levenspiel (Batch) ---
X_vals = np.linspace(0.001, X_final, 300)
r_vals = np.array([r_vol_of_X(x) for x in X_vals])
C_over_r = C_A0 / r_vals  # eje Y

# --- Tiempo total de reacción (área bajo la curva) ---
t_total = np.trapz(C_over_r, X_vals)  # segundos

# ======================================================
#   Gráfica de Levenspiel - Batch
# ======================================================
plt.figure(figsize=(8,6))
plt.plot(X_vals, C_over_r, color='blue', lw=2, label=r'$C_{A0}/(-r_A)$ vs $X$')
plt.fill_between(X_vals, 0, C_over_r, color='skyblue', alpha=0.3, label=f'Área = {t_total:.2e} s')

# Etiquetas y formato
plt.xlabel('Conversión de CH$_4$ (X)')
plt.ylabel(r'$C_{A0}/(-r_A)$  [s]')
plt.title('Curva de Levenspiel - Reactor Batch (Reforma seca de metano)')
plt.text(X_final/3, max(C_over_r)*0.6, f'Tiempo estimado = {t_total:.2e} s',
         fontsize=11, bbox=dict(facecolor='white', alpha=0.7))
plt.legend()
plt.grid(True)
plt.tight_layout()
plt.show()

print(f"Tiempo estimado del reactor Batch (área bajo la curva): {t_total:.3e} s")
