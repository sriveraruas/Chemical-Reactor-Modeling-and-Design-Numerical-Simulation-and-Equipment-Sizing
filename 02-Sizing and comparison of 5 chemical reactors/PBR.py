import numpy as np
from scipy.integrate import simpson

# ======================================================
#  DRY REFORMING OF METHANE (PBR)
# ======================================================

# --- Datos generales ---
R = 8.314                 # J/mol·K
T = 1073.15               # K (800 °C)
T_ref = 1123.15           # K
P = 1e6                   # Pa (1 MPa)
X_final = 0.5153          # fracción de conversión final
X = X_final
CO2_CH4_ratio = 1.5      # relación molar de alimentación CO2/CH4
eta = 0.1                 # efectividad del catalizador

# --- Condiciones de alimentación (por 1 mol CH4) ---
n_CH4_in = 1.0
n_CO2_in = CO2_CH4_ratio
n_CO_in = 0.0
n_H2_in = 0.0
n_t = n_CH4_in + n_CO2_in + n_CO_in + n_H2_in

# --- Parámetros cinéticos ---
k_DRM_app = (2.91e-7 * np.exp(-234851 / R * (1 / T - 1 / T_ref)))
K_CO2 = 5.97e-7 * np.exp(52670 / (R * T))
K_CO = 8.23e-10 * np.exp(70650 / (R * T))
K_CH4 = 6.65e-9 * np.exp(38280 / (R * T))

# --- Constantes de equilibrio ---
ln_Kp_WGS = -12.11 + 5318.69 / T + 1.01 * np.log(T) + 1.14e-4 * T
ln_Kp_SRM1 = 2.48 - 22920.6 / T + 7.19 * np.log(T) - 2.95e-3 * T
Kp_WGS = np.exp(ln_Kp_WGS)
Kp_SRM1 = np.exp(ln_Kp_SRM1)
Kp_DRM = Kp_SRM1 / Kp_WGS

# --- Flujo molar de CH4 ---
F_CH4_0 = 57.4 / (2 * X_final)  # mol/s

# --- Propiedades del catalizador y diluyente ---
phi = 0.4                # porosidad
Dp = 0.00118              # diámetro de partícula [m]
rho_cat = 1500.0    # kg/m³ (densidad del catalizador, Ni–CeO2/MgAl2O4)
rho_dil = 1800    # kg/m³ (densidad del diluyente, Al2O3)
f_cat = 0.05 / (0.05 + 1)  # fracción másica de catalizador (según artículo: 50 mg cat + 1 g diluyente)

# --- Densidad efectiva del sólido (mezcla cat + diluyente) ---
rho_solid_eff = f_cat * rho_cat + (1 - f_cat) * rho_dil  # kg/m³

# --- Densidad aparente del lecho (considerando porosidad) ---
rho_B = (1 - phi) * rho_solid_eff  # kg/m³

# --- Masas molares (kg/mol) ---
M = {
    "CH4": 16.04e-3,
    "CO2": 44.01e-3
    }

# --- Fracciones molares en la alimentación ---
y = {
    "CH4": n_CH4_in/n_t,
    "CO2": n_CO2_in/n_t
}

# --- Parámetros del lecho ---
M_mix = sum(y[i]*M[i] for i in M)
rho_g = P * M_mix / (R * T) # densidad del gas [kg/m³]
              
# ======================================================
#  CÁLCULO DE LA VISCOSIDAD DEL GAS (MEZCLA)   
# ======================================================

# --- Datos de referencia (a 298 K) ---
mu_ref = {
    "CH4": 1.10e-5,   # Pa·s
    "CO2": 1.74e-5,   # Pa·s
}

# --- Función para calcular viscosidad a T ---
def mu_T(mu_298, T):
    return mu_298 * (T / 298)**0.7

# --- Calcular viscosidades a T ---
mu = {i: mu_T(mu_ref[i], T) for i in mu_ref}

# --- Calcular los phi_ij según la regla de Wilke ---
phiw = {}
species = list(mu.keys())

for i in species:
    for j in species:
        if i == j:
            phiw[(i, j)] = 1.0
        else:
            phiw[(i, j)] = (1/np.sqrt(8)) * (1 + np.sqrt(mu[i]/mu[j]) * (M[j]/M[i])**0.25) / np.sqrt(1 + M[i]/M[j])

# --- Calcular la viscosidad de la mezcla ---
num = 0.0
den = 0.0
for i in species:
    sum_phi = sum(y[j] * phiw[(i, j)] for j in species)
    num += y[i] * mu[i]
    den += y[i] * sum_phi

mu_mix = num / den

# ======================================================
#  CÁLCULO DEL DIÁMETRO DEL REACTOR (H : D)
# ======================================================

HD_ratio = 1  # H/D

def calculate_geometry(V):
    D = (4 * V / (HD_ratio * np.pi))**(1/3)  # diámetro [m]
    A = np.pi * D**2 / 4                     # área transversal [m²]
    H = HD_ratio * D                         # altura [m]
    return D, A, H

# ======================================================
#  DISEÑO DEL PBR
# ======================================================
def r_vol_of_X(X):
    n_CH4 = n_CH4_in * (1 - X)
    n_CO2 = n_CO2_in - n_CH4_in * X
    n_CO = n_CO_in + 2 * n_CH4_in * X
    n_H2 = n_H2_in + 2 * n_CH4_in * X

    n_tot = n_CH4 + n_CO2 + n_CO + n_H2
    y_CH4, y_CO2, y_CO, y_H2 = n_CH4/n_tot, n_CO2/n_tot, n_CO/n_tot, n_H2/n_tot

    f_CH4, f_CO2, f_CO, f_H2 = y_CH4*P, y_CO2*P, y_CO*P, y_H2*P

    r_DRM = k_DRM_app * (f_CH4*f_CO2 - (f_H2**2 * f_CO**2) / Kp_DRM) / ((1 + K_CH4*f_CH4 + K_CO*f_CO) * (1 + K_CO2*f_CO2))
    r_DRM_abs = eta * abs(r_DRM)

    r_vol = r_DRM_abs * rho_B * 1000 / 3600 * f_cat
    return r_vol


# --- Integración para obtener el volumen ---
X_vals = np.linspace(0, X_final, 200)
r_vals = np.array([r_vol_of_X(x) for x in X_vals])
integrand = F_CH4_0 / r_vals
V_PFR = simpson(integrand, X_vals)

# --- Cálculo de geometría del reactor ---
D, A, L = calculate_geometry(V_PFR)

# --- Masa de catalizador ---
m_cat = rho_B * f_cat * V_PFR 

# ======================================================
#  CÁLCULO DE CAÍDA DE PRESIÓN (Ecuación de Ergun)
# ======================================================

# Velocidad superficial del gas con condiciones a la entrada, Flujo molar total de alimentación (mol/s)

F_CO2_0 = CO2_CH4_ratio * F_CH4_0
n_total_in = F_CH4_0 + F_CO2_0

# Caudal volumétrico total (m³/s) usando gas ideal
F_V = (n_total_in * R * T) / P

# Velocidad superficial (m/s)
u0 = F_V / A
G = rho_g * u0  # flujo másico por área [kg/(m²·s)]

# Ecuación de Ergun: dP/dz
g_c = 1
dP_dz = -(G / (rho_g * Dp * g_c)) * ((1 - phi) / (phi**3)) * (((150 * (1 - phi) * mu_mix) / Dp) + 1.75 * G)

# ======================================================
#  RESULTADOS - PBR
# ======================================================
print("============================================")
print("   DRY REFORMING OF METHANE - DRM ONLY (PBR)")
print("============================================")
print(f"T = {T-273.15:.1f} °C,  P = {P/1e6:.2f} MPa")
print(f"Relación CO2/CH4 (alimentación) = {CO2_CH4_ratio:.2f}")
print(f"Conversión de CH4 = {X:.3f}")
print("--------------------------------------------")
print(f"Volumen del PBR = {V_PFR:.3e} m³ ({V_PFR * 1000:.3e} L)")
print(f"Diámetro del reactor = {D:.3f} m")
print(f"Altura del reactor   = {L:.3f} m")
print("--------------------------------------------")
print(f"Masa de catalizador activo = {m_cat:.3e} kg")
print(f"Densidad del gas          = {rho_g:.2f} kg/m³")
print(f"Viscosidad de la mezcla   = {mu_mix:.3e} Pa·s")
print(f"Velocidad superficial     = {u0:.3f} m/s")
print("--------------------------------------------")
print(f"Caida de presión = {dP_dz/1e6:.3e} MPa/m")
print(f"Caída de presión neta = {L * dP_dz/1e6:.2f} MPa ({-1 * 100 * (L * dP_dz) / P:.2f} % de la presión inicial)")
print("============================================")



