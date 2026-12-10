import pandas as pd
import matplotlib.pyplot as plt

# 1. Leemos resumen.csv
df = pd.read_csv("resumen.csv")

# 2. Filtramos únicamente las simulaciones válidas del experimento de escape (N_sim == 10000)
# Esto elimina los archivos antiguos de energía/correlación (N_sim > 1000000) y las filas con NaN
df_limpio = df[df["N_sim"] == 10000].copy()

# 3. Separamos las cadenas "media ± error" en columnas numéricas
# Nota: En tu resumen.csv, la columna con los tiempos de escape hasta M=0 es 't_CPU (± err)'
# Si quisieras graficar la columna 'Iteraciones (± err)', cambia "t_CPU (± err)" por "Iteraciones (± err)"
columna_a_graficar = "t_CPU (± err)"

df_limpio[["valor_media", "valor_err"]] = (
    df_limpio[columna_a_graficar]
    .str.split("±", expand=True)
    .astype(float)
)

# 4. Separamos por método y ordenamos por temperatura ascendente
df_glauber = df_limpio[df_limpio["Método"] == "Glauber"].sort_values(by="kBT")
df_nfold = df_limpio[df_limpio["Método"] == "n-fold way"].sort_values(by="kBT")

# 5. Generamos la gráfica con ambos métodos superpuestos y barras de error (sin líneas)
fig, ax = plt.subplots(figsize=(8.5, 5.5), dpi=150)

ax.errorbar(
    df_glauber["kBT"], df_glauber["valor_media"], yerr=df_glauber["valor_err"],
    fmt="o", color="#1f77b4", ecolor="#1f77b4",
    elinewidth=1.5, capsize=4, capthick=1.5, markersize=6,
    label="Glauber estándar"
)

ax.errorbar(
    df_nfold["kBT"], df_nfold["valor_media"], yerr=df_nfold["valor_err"],
    fmt="x", color="#ff7f0e", ecolor="#ff7f0e",
    elinewidth=1.5, capsize=4, capthick=1.5, markersize=7,
    label="n-fold way (BKL)"
)

ax.set_yscale("log")
ax.set_xlabel(r"Temperatura ($k_B T$)", fontsize=12)
ax.set_ylabel(r"Tiempo medio de escape hasta $M = 0$ [MCSS]", fontsize=12)
ax.set_title("Tiempo medio hasta $M = 0$ frente a la temperatura: Glauber vs n-fold way", fontsize=12, fontweight="bold")
ax.grid(True, which="both", linestyle="--", alpha=0.5)
ax.legend(fontsize=11)

plt.tight_layout()
plt.savefig("comparacion_M0_limpia.png", dpi=300)
plt.show()