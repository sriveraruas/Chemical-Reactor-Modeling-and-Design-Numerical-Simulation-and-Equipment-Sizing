import numpy as np
import matplotlib.pyplot as plt

# ======================================================
#   Curva de Levenspiel para PFR - Reforma seca de CH4
# ======================================================

# --- Parámetros generales ---
R = 8.314
T = 1073.15  # K
T_ref = 1123.15  # K
P = 1e6      # Pa
CO2_CH4_ratio = 1.5
X_final = 0.5153  # conversión final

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

# --- Flujo molar de CH4 en la alimentación ---
F_CH4_0 = 57.4 / (2 * X_final)  # mol/s (igual que en CSTR/PBR para comparar)

# --- Función de velocidad de reacción intrínseca ---
def r_vol_of_X(X):
    # Moles relativos
    n_CH4_in, n_CO2_in, n_CO_in, n_H2_in = 1.0, CO2_CH4_ratio, 0.0, 0.0
    n_CH4 = n_CH4_in * (1 - X)
    n_CO2 = n_CO2_in - n_CH4_in * X
    n_CO = n_CO_in + 2 * n_CH4_in * X
    n_H2 = n_H2_in + 2 * n_CH4_in * X
    n_tot = n_CH4 + n_CO2 + n_CO + n_H2

    # Fracciones molares y presiones parciales
    y_CH4, y_CO2, y_CO, y_H2 = n_CH4/n_tot, n_CO2/n_tot, n_CO/n_tot, n_H2/n_tot
    f_CH4, f_CO2, f_CO, f_H2 = y_CH4*P, y_CO2*P, y_CO*P, y_H2*P

    # Velocidad de reacción intrínseca (sin factores de lecho)
    r_DRM = k_DRM_app * (f_CH4*f_CO2 - (f_H2**2 * f_CO**2)/Kp_DRM) / \
            ((1 + K_CH4*f_CH4 + K_CO*f_CO)*(1 + K_CO2*f_CO2))
    
    return abs(r_DRM)  # mol/(m³·s)

# --- Curva de Levenspiel ---
X_vals = np.linspace(0.001, X_final, 300)
r_vals = np.array([r_vol_of_X(x) for x in X_vals])
F_over_r = F_CH4_0 / r_vals  # [m³] en eje Y

# --- Volumen estimado (área bajo la curva) ---
V_est = np.trapz(F_over_r, X_vals)

# ======================================================
#   Gráfica de Levenspiel - PFR
# ======================================================
plt.figure(figsize=(8,6))
plt.plot(X_vals, F_over_r, color='blue', lw=2, label=r'Curva de Levenspiel $F_{A0}/(-r_A)$ vs $X$')
plt.fill_between(X_vals, 0, F_over_r, color='skyblue', alpha=0.3, label=f'Área = {V_est:.2e} m³')

# Etiquetas y formato
plt.xlabel('Conversión de CH$_4$ (X)')
plt.ylabel(r'$F_{A0}/(-r_A)$  [m³]')
plt.title('Curva de Levenspiel - PFR (Reforma seca de metano)')
plt.text(X_final/3, max(F_over_r)*0.6, f'Volumen estimado = {V_est:.2e} m³',
         fontsize=11, bbox=dict(facecolor='white', alpha=0.7))
plt.legend()
plt.grid(True)
plt.tight_layout()
plt.show()

print(f"Volumen estimado del PFR (área bajo la curva): {V_est:.3e} m³")
