import numpy as np
import matplotlib.pyplot as plt

# ======================================================
#   Curva de Levenspiel para CSTR - DRY REFORMING CH4
# ======================================================

# --- Parámetros generales ---
R = 8.314
T = 1073.15
T_ref = 1123.15
P = 1e6
CO2_CH4_ratio = 1.5
eta = 0.1
X_final = 0.5153  # conversión del CSTR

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

# --- Propiedades del sólido ---
rho_cat = 1500.0
rho_dil = 1800.0
epsilon_b = 0.40
f_cat = 0.05 / (0.05 + 1)
rho_solid_eff = f_cat * rho_cat + (1 - f_cat) * rho_dil
rho_B = (1 - epsilon_b) * rho_solid_eff  # kg/m³

# --- Flujo molar de CH4 en la alimentación ---
F_CH4_0 = 57.4 / (2 * X_final)  # mol/s

# --- Función de velocidad de reacción ---
def r_vol_of_X(X):
    n_CH4_in, n_CO2_in, n_CO_in, n_H2_in = 1.0, CO2_CH4_ratio, 0.0, 0.0
    n_CH4 = n_CH4_in * (1 - X)
    n_CO2 = n_CO2_in - n_CH4_in * X
    n_CO = n_CO_in + 2 * n_CH4_in * X
    n_H2 = n_H2_in + 2 * n_CH4_in * X
    n_tot = n_CH4 + n_CO2 + n_CO + n_H2
    y_CH4, y_CO2, y_CO, y_H2 = n_CH4/n_tot, n_CO2/n_tot, n_CO/n_tot, n_H2/n_tot
    f_CH4, f_CO2, f_CO, f_H2 = y_CH4*P, y_CO2*P, y_CO*P, y_H2*P
    r_DRM = k_DRM_app * (f_CH4*f_CO2 - (f_H2**2 * f_CO**2)/Kp_DRM) / \
            ((1 + K_CH4*f_CH4 + K_CO*f_CO)*(1 + K_CO2*f_CO2))
    r_DRM_abs = eta * abs(r_DRM)
    r_vol = r_DRM_abs * rho_B * 1000 / 3600 * f_cat  # mol/(m³·s)
    return r_vol

# --- Calcular el punto de salida ---
r_CSTR = r_vol_of_X(X_final)
y_rect = F_CH4_0 / r_CSTR
V_CSTR = F_CH4_0 * X_final / r_CSTR  # volumen del CSTR

# --- Curva de referencia para graficar ---
X_vals = np.linspace(0, X_final, 100)
F_over_r_vals = [F_CH4_0 / r_vol_of_X(x) for x in X_vals]

# --- Gráfica de Levenspiel (solo CSTR) ---
plt.figure(figsize=(8,6))
plt.plot(X_vals, F_over_r_vals, color='blue', lw=2, label='Curva de Levenspiel')
plt.fill_between([0, X_final], 0, y_rect, color='orange', alpha=0.4, label='Volumen del CSTR')

# Líneas de referencia
plt.plot([X_final, X_final], [0, y_rect], '--', color='gray')
plt.plot([0, X_final], [y_rect, y_rect], '--', color='gray')

# Etiquetas
plt.xlabel('Conversión de CH$_4$ (X)')
plt.ylabel(r'$F_{A0}/(-r_A)$ [m³]')
plt.title('Curva de Levenspiel - CSTR (Reforma seca de metano)')
plt.text(X_final/3, y_rect*0.5, f'Área = {V_CSTR:.2e} m³', fontsize=11,
         bbox=dict(facecolor='white', alpha=0.7))
plt.legend()
plt.grid(True)
plt.tight_layout()
plt.show()

print(f"Volumen del CSTR (por ecuación o área del rectángulo): {V_CSTR:.3e} m³")
