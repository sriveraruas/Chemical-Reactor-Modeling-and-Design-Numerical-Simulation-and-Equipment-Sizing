import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

# Datos experimentales
C0 = 37.35804409   
tau_exp = np.array([0.451096864, 0.251584466, 0.219126306, 0.194077056])  # s
C_exp = np.array([7.453831367, 11.72566258, 13.48092976, 15.96409814])

# Modelos con sus respectivos k y n
modelos = {
    1: {"nombre": "linealizacion", "k": 3.048664277, "n": 0.959875433},
    2: {"nombre": "diferencial", "k": 0.305090391, "n": 2.028667616},
    3: {"nombre": "no lineal", "k": 0.5422899, "n": 1.691449915},
}

# Función modelo
def C_tau(tau, C0, k, n):
    if abs(n - 1.0) < 1e-6:
        return C0 * np.exp(-k * tau)
    else:
        val = C0**(1-n) - k*(1-n)*tau
        val[val <= 0] = np.nan
        return val**(1/(1-n))

# Función para calcular métricas
def calcular_metricas(C_exp, C_model):
    residuos = C_exp - C_model
    MAE = np.nanmean(np.abs(residuos))
    RMSE = np.sqrt(np.nanmean(residuos**2))
    error_rel_pct = np.nanmean(np.abs(residuos / C_exp)) * 100
    SS_res = np.nansum((C_exp - C_model)**2)
    SS_tot = np.nansum((C_exp - np.nanmean(C_exp))**2)
    R2_clasico = 1 - SS_res/SS_tot
    R2_pearson = np.corrcoef(C_exp, C_model)[0,1]**2
    return MAE, RMSE, error_rel_pct, R2_clasico, R2_pearson

# Menú de selección
print("Modelos disponibles:")
print("1 → Linealización")
print("2 → Diferencial")
print("3 → No lineal")
print("4 → Comparar todos los modelos")
opcion = int(input("Elige un modelo (1, 2, 3 o 4): ").strip())

if opcion in [1,2,3]:
    modelo = modelos[opcion]
    k, n, nombre = modelo["k"], modelo["n"], modelo["nombre"]
    print(f"\nUsando modelo '{nombre}' con k={k}, n={n}")

    # Valores modelo
    C_model_exp = C_tau(tau_exp, C0, k, n)
    MAE, RMSE, error_rel_pct, R2_clasico, R2_pearson = calcular_metricas(C_exp, C_model_exp)

    # Curva modelo suave
    tau_model = np.linspace(0, 0.5, 100)
    C_model = C_tau(tau_model, C0, k, n)

    # --- Gráfico 1: C vs tiempo ---
    plt.figure(figsize=(7,5))
    plt.plot(tau_model, C_model, label=f'Modelo {nombre} (k={k:.3f}, n={n:.3f})')
    plt.scatter(tau_exp, C_exp, color='red', zorder=5, label='Datos experimentales')

    error_text = f"MAE={MAE:.3f}, RMSE={RMSE:.3f}\nError%={error_rel_pct:.1f}%"
    plt.text(0.05, 0.85, error_text, transform=plt.gca().transAxes,
             fontsize=10, bbox=dict(facecolor='white', alpha=0.7))

    plt.xlabel('t (s)')
    plt.ylabel('C_CH4 (mol/m³)')
    plt.title(f'Concentración de CH₄ vs tiempo ({nombre})')
    plt.legend()
    plt.grid(True)
    plt.show()

    # --- Gráfico 2: Curva de paridad ---
    plt.figure(figsize=(6,6))
    plt.scatter(C_exp, C_model_exp, color="blue", label="Paridad datos vs modelo")
    max_val = max(np.nanmax(C_exp), np.nanmax(C_model_exp))
    plt.plot([0, max_val], [0, max_val], 'r--', label='y = x')

    r2_text = f"R² clásico = {R2_clasico:.4f}\nR² Pearson = {R2_pearson:.4f}"
    plt.text(0.05, 0.80, r2_text, transform=plt.gca().transAxes,
             fontsize=10, bbox=dict(facecolor='white', alpha=0.7))

    plt.xlabel('C_exp (mol/m³)')
    plt.ylabel('C_model (mol/m³)')
    plt.title(f'Curva de paridad ({nombre})')
    plt.legend()
    plt.grid(True)
    plt.axis("equal")
    plt.show()

elif opcion == 4:
    resultados = []
    for i, modelo in modelos.items():
        k, n, nombre = modelo["k"], modelo["n"], modelo["nombre"]
        C_model_exp = C_tau(tau_exp, C0, k, n)
        MAE, RMSE, error_rel_pct, R2_clasico, R2_pearson = calcular_metricas(C_exp, C_model_exp)
        resultados.append({
            "Modelo": nombre,
            "k": k,
            "n": n,
            "MAE": MAE,
            "RMSE": RMSE,
            "Error%": error_rel_pct,
            "R² clásico": R2_clasico,
            "R² Pearson": R2_pearson
        })
    
    df_resultados = pd.DataFrame(resultados)
    print("\n📊 Comparación de modelos:\n")
    print(df_resultados.to_string(index=False))

else:
    print("⚠️ Opción no válida. Intenta de nuevo.")
