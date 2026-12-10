import pandas as pd
import matplotlib.pyplot as plt

# 1. Leemos resumen.csv
df = pd.read_csv("resumen.csv")

# 2. Filtramos únicamente las simulaciones válidas de este experimento (N_sim == 10000)
df_limpio = df[df["N_sim"] == 10000].copy()

# 3. Extraemos la media y el error de la columna con los tiempos de CPU
# (En tu resumen.csv actual, esos datos están en la columna "Iteraciones (± err)")
df_limpio[["cpu_media", "cpu_err"]] = (
    df_limpio["Iteraciones (± err)"]
    .str.split("±", expand=True)
    .astype(float)
)

# 4. Separamos por método y ordenamos por temperatura
df_glauber = df_limpio[df_limpio["Método"] == "Glauber"].sort_values(by="kBT")
df_nfold = df_limpio[df_limpio["Método"] == "n-fold way"].sort_values(by="kBT")

# 5. Generamos la gráfica (puntos con barras de error, sin líneas que los unan)
fig, ax = plt.subplots(figsize=(8.5, 5.5), dpi=150)

ax.errorbar(
    df_glauber["kBT"], df_glauber["cpu_media"], yerr=df_glauber["cpu_err"],
    fmt="o", color="#1f77b4", ecolor="#1f77b4",
    elinewidth=1.5, capsize=4, capthick=1.5, markersize=6,
    label="Glauber estándar"
)

ax.errorbar(
    df_nfold["kBT"], df_nfold["cpu_media"], yerr=df_nfold["cpu_err"],
    fmt="x", color="#ff7f0e", ecolor="#ff7f0e",
    elinewidth=1.5, capsize=4, capthick=1.5, markersize=7,
    label="n-fold way (BKL)"
)

ax.set_xlabel(r"Temperatura ($k_B T$)", fontsize=12)
ax.set_ylabel(r"Tiempo medio de CPU [s]", fontsize=12)
ax.set_title("Tiempo medio de CPU frente a la temperatura: Glauber vs n-fold way", fontsize=12, fontweight="bold")
ax.grid(True, which="both", linestyle="--", alpha=0.5)
ax.legend(fontsize=11)

plt.tight_layout()
plt.savefig("t_CPU_limpio.png", dpi=300)
plt.show()