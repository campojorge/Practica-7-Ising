import pandas as pd
import matplotlib.pyplot as plt

# 1. Leemos el archivo resumen.csv
df = pd.read_csv("resumen.csv")

# 2. Separamos la columna "Iteraciones (± err)" en dos columnas numéricas (media y error)
df[["ite_media", "ite_err"]] = (
    df["Iteraciones (± err)"]
    .str.split("±", expand=True)
    .astype(float)
)

# 3. Filtramos por método y ordenamos por temperatura
df_glauber = df[df["Método"] == "Glauber"].sort_values(by="kBT")
df_nfold = df[df["Método"] == "n-fold way"].sort_values(by="kBT")

# 4. Generamos la gráfica (solo puntos con barras de error, sin líneas)
fig, ax = plt.subplots(figsize=(8.5, 5.5))

ax.errorbar(
    df_glauber["kBT"], df_glauber["ite_media"], yerr=df_glauber["ite_err"],
    fmt="o", color="#1f77b4", ecolor="#1f77b4",
    elinewidth=1.5, capsize=4, capthick=1.5, markersize=6,
    label="Glauber estándar"
)

ax.errorbar(
    df_nfold["kBT"], df_nfold["ite_media"], yerr=df_nfold["ite_err"],
    fmt="x", color="#ff7f0e", ecolor="#ff7f0e",
    elinewidth=1.5, capsize=4, capthick=1.5, markersize=7,
    label="n-fold way (BKL)"
)

# Escala logarítmica en el eje Y para apreciar varios órdenes de magnitud
ax.set_yscale("log")

ax.set_xlabel(r"Temperatura ($k_B T$)", fontsize=12)
ax.set_ylabel("Número medio de iteraciones", fontsize=12)
ax.set_title("Iteraciones medias frente a la temperatura: Glauber vs n-fold way", fontsize=13, fontweight="bold")
ax.grid(True, which="both", linestyle="--", alpha=0.5)
ax.legend(fontsize=11)

plt.tight_layout()
plt.savefig("iteraciones_vs_temperatura_desde_resumen.png", dpi=300)
plt.show()