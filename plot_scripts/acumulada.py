from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt


# ============================================================
# CONFIGURACIÓN
# ============================================================

BASE = Path(__file__).resolve().parent

CARPETA_DATOS = (BASE / "../data_results").resolve()
CARPETA_PLOTS = (BASE / "../plot_results").resolve()

# Temperaturas acordadas para J=1:
# T/Tc = 0.60, 0.65, 0.70, 0.75 y 0.80
TEMPERATURAS = np.array([
    1.361511,
    1.474970,
    1.588430,
    1.701889,
    1.815348,
])

TOLERANCIA_T = 5e-6

# None: espacios o tabuladores.
# Usa "," si las columnas están separadas por comas.
DELIMITADOR = None

MOSTRAR_GRAFICAS = False


# ============================================================
# SELECCIÓN DE TEMPERATURAS
# ============================================================

def obtener_temperatura(archivo):
    return float(archivo.stem.rsplit("_kBT=", 1)[1])


def temperatura_permitida(archivo):

    try:
        temperatura = obtener_temperatura(archivo)
    except (ValueError, IndexError):
        return False

    return bool(np.any(
        np.isclose(
            temperatura,
            TEMPERATURAS,
            rtol=0,
            atol=TOLERANCIA_T,
        )
    ))


# ============================================================
# LECTURA DE DATOS
# ============================================================

def leer_tiempos(archivo):

    datos = np.loadtxt(
        archivo,
        comments="#",
        delimiter=DELIMITADOR,
        ndmin=2,
    )

    if datos.size == 0 or datos.shape[1] != 4:
        raise ValueError(
            "Se esperan 4 columnas: simulación, iteraciones, CPU y MCSS."
        )

    if not np.all(np.isfinite(datos)):
        raise ValueError("El archivo contiene valores no finitos.")

    if len(np.unique(datos[:, 0])) != len(datos):
        raise ValueError(
            "Hay varias filas con el mismo número de simulación."
        )

    # Cuarta columna: tiempo de primera llegada a M=0.
    tiempos = datos[:, 3]

    if np.any(tiempos < 0):
        raise ValueError(
            "Hay tiempos negativos; revisa las simulaciones incompletas."
        )

    return np.sort(tiempos)


# ============================================================
# DISTRIBUCIÓN ACUMULADA EMPÍRICA
# ============================================================

def fraccion_acumulada(tiempos_ordenados, tau):

    numero_llegadas = np.searchsorted(
        tiempos_ordenados,
        tau,
        side="right",
    )

    return numero_llegadas / len(tiempos_ordenados)


# ============================================================
# PROGRAMA PRINCIPAL
# ============================================================

def main():

    CARPETA_PLOTS.mkdir(parents=True, exist_ok=True)

    archivos_glauber = sorted(
        (
            archivo
            for archivo in CARPETA_DATOS.glob(
                "N=*_J=*_H=*_kBT=*.csv"
            )
            if temperatura_permitida(archivo)
        ),
        key=obtener_temperatura,
    )

    print(f"Carpeta de datos: {CARPETA_DATOS}")
    print(
        "Archivos de Glauber en las temperaturas seleccionadas: "
        f"{len(archivos_glauber)}"
    )

    if not archivos_glauber:
        print("No se encontraron archivos para esas temperaturas.")
        return

    creados = 0

    for archivo_g in archivos_glauber:

        archivo_nf = CARPETA_DATOS / ("N-FW_" + archivo_g.name)

        if not archivo_nf.exists():
            print(f"Falta la pareja: {archivo_nf.name}")
            continue

        try:
            tiempos_g = leer_tiempos(archivo_g)
            tiempos_nf = leer_tiempos(archivo_nf)

        except (ValueError, OSError) as error:
            print(f"ERROR en {archivo_g.stem}: {error}")
            continue

        # ----------------------------------------------------
        # DISTRIBUCIONES ACUMULADAS DE LAS SIMULACIONES
        # ----------------------------------------------------

        # Todos los tiempos observados, ordenados y sin repetir.
        tau = np.unique(
            np.concatenate(([0.0], tiempos_g, tiempos_nf))
        )

        fraccion_g = fraccion_acumulada(tiempos_g, tau)
        fraccion_nf = fraccion_acumulada(tiempos_nf, tau)

        tau_max = tau[-1]

        # ----------------------------------------------------
        # EXPONENCIAL AJUSTADA
        # ----------------------------------------------------

        # Una única media combinando los datos de ambos métodos.
        tiempos_conjuntos = np.concatenate((tiempos_g, tiempos_nf))
        theta = np.mean(tiempos_conjuntos)

        if theta <= 0:
            print(
                f"ERROR en {archivo_g.stem}: "
                "el tiempo medio debe ser positivo."
            )
            continue

        # Rejilla regular solo para dibujar suavemente la teoría.
        # Las curvas empíricas conservan sus tiempos originales.
        tau_teoria = np.linspace(0, tau_max, 1500)

        # Equivale a 1 - exp(-tau/theta).
        fraccion_teoria = -np.expm1(-tau_teoria / theta)

        # ----------------------------------------------------
        # GRÁFICA
        # ----------------------------------------------------

        fig, ax = plt.subplots(
            figsize=(10, 6),
            constrained_layout=True,
        )

        ax.step(
            tau,
            fraccion_g,
            where="post",
            color="tab:blue",
            linestyle="-",
            linewidth=2,
            label=f"Glauber ({len(tiempos_g)} simulaciones)",
        )

        ax.step(
            tau,
            fraccion_nf,
            where="post",
            color="tab:orange",
            linestyle="--",
            linewidth=2,
            label=f"n-fold Way ({len(tiempos_nf)} simulaciones)",
        )

        ax.plot(
            tau_teoria,
            fraccion_teoria,
            color="black",
            linestyle=":",
            linewidth=2.8,
            label=(
                r"Exponencial ajustada: $1-e^{-\tau/\theta}$"
                + "\n"
                + rf"$\theta={theta:.2f}$ MCSS"
            ),
        )

        ax.set_xlabel(r"Tiempo $\tau$ (MCSS)")
        ax.set_ylabel(
            r"Fracción que ha alcanzado $M=0$: $F(\tau)$"
        )

        parametros = archivo_g.stem.replace("_", ", ")

        ax.set_title(
            "Distribución acumulada de tiempos de llegada\n"
            + parametros
        )

        ax.set_xlim(0, tau_max)
        ax.set_ylim(0, 1.03)
        ax.set_yticks(np.linspace(0, 1, 11))

        ax.grid(alpha=0.25)
        ax.legend()

        # ----------------------------------------------------
        # GUARDAR SOLO EL PNG
        # ----------------------------------------------------

        salida_png = (
            CARPETA_PLOTS
            / f"acumulada_MCSS_{archivo_g.stem}.png"
        )

        fig.savefig(salida_png, dpi=300)

        print(
            f"Guardado: {salida_png.name}"
            f" | theta = {theta:.6g} MCSS"
        )

        if MOSTRAR_GRAFICAS:
            plt.show()

        plt.close(fig)
        creados += 1

    print(f"\nComparaciones creadas: {creados}")
    print(f"Carpeta de salida: {CARPETA_PLOTS}")


if __name__ == "__main__":
    main()