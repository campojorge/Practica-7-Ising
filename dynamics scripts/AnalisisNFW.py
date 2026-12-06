import glob
import os
import re
import pandas as pd

# 1. Carpeta donde están tus CSV
archivos = glob.glob("../data_results/*.csv") + glob.glob("../data_results/N-FW*.csv")

if not archivos:
    raise FileNotFoundError(f"No se encontraron archivos con el patrón: {archivos}")

resultados = []

for ruta in archivos:
    nombre_archivo = os.path.basename(ruta)
    
    # Extraemos kBT (y el método si aparece en el nombre)
    match_kbt = re.search(r"kBT=([-+]?\d*\.?\d+)", nombre_archivo)
    if not match_kbt:
        continue
        
    kBT = float(match_kbt.group(1))
    metodo = "n-fold way" if "N-FW" in nombre_archivo else "Glauber"

    # Leemos el CSV ignorando las líneas de cabecera que empiezan por '#'
    df = pd.read_csv(
        ruta,
        sep=r"\s+",
        comment="#",
        names=["simulacion", "iteraciones", "t_CPU"],
        encoding="latin-1"
    )

    n_sim = len(df)
    ite_media = df["iteraciones"].mean()
    ite_err = df["iteraciones"].sem()

    cpu_media = df["t_CPU"].mean()
    cpu_err = df["t_CPU"].sem()

    resultados.append({
        "Método": metodo,
        "kBT": kBT,
        "N_sim": n_sim,
        "Iteraciones (± err)": f"{ite_media:.2f} ± {ite_err:.2f}",
        "t_CPU (± err)": f"{cpu_media:.6f} ± {cpu_err:.6f}"
    })

# 2. Creamos DataFrame y ordenamos por método y temperatura ascendente
tabla = pd.DataFrame(resultados).sort_values(by=["Método", "kBT"]).reset_index(drop=True)

# 3. Mostramos la tabla en consola y la guardamos en CSV
columnas_visibles = ["Método", "kBT", "N_sim", "Iteraciones (± err)", "t_CPU (± err)"]

print("\n=== RESUMEN DE ITERACIONES Y TIEMPO DE CPU POR TEMPERATURA ===\n")
print(tabla[columnas_visibles].to_string(index=False))

tabla[columnas_visibles].to_csv("resumen.csv", index=False)
print("\nTabla guardada correctamente en resumen.csv")