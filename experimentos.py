"""Mide tiempo de CPU, memoria y calidad de la frontera de las tres técnicas y genera tablas y gráficas.

Uso:  python experimentos.py                 (o simplemente: make)
      python experimentos.py mapa1.json ...  (con instancias propias)
Resultados en la carpeta resultados/.
"""

import csv
import gc
import json
import math
import random
import statistics
import sys
import time
import tracemalloc
from pathlib import Path

from drones import (Grafo, Instancia, branch_and_bound, cargar, diversidad, domina_debil,
                    heuristica_geometrica, hipervolumen, recocido_simulado)

TECNICAS = ["B&B", "Geométrica", "Recocido"]
REPLICAS = 5                                     # semillas 1..5
LIMITE_BB = 5.0                                  # segundos de CPU por ejecución del B&B
ESTUDIO = [(10, 3, 3), (15, 4, 3), (20, 4, 4), (25, 5, 4)]   # (destinos, zonas no-fly, zonas sensibles)
ESCALADO_BB = [8, 9, 10, 11, 12]                 # B&B sin límite de tiempo
CARPETA_RESULTADOS = Path("resultados")
CARPETA_INSTANCIAS = Path("instancias")


def ejecutar(tecnica, grafo, semilla):
    """Devuelve (archivo de Pareto, True si la técnica terminó sin agotar el límite)."""
    if tecnica == "B&B":
        archivo, estadisticas = branch_and_bound(grafo, LIMITE_BB)
        return archivo, estadisticas["completo"]
    if tecnica == "Geométrica":
        return heuristica_geometrica(grafo), True
    return recocido_simulado(grafo, semilla=semilla), True


# ---------------------------------------------------------------------------
# Generador de mapas
# ---------------------------------------------------------------------------

def generar_mapa(n, num_no_fly, num_sensibles, semilla):
    """Mapa reproducible de 10 x 10 km con el hub en el centro. Repite el sorteo si no es factible."""
    for intento in range(50):
        rng = random.Random(semilla + 1000 * intento)
        hub = (5.0, 5.0)
        discos, poligonos = [], []
        while len(poligonos) < num_no_fly:       # polígonos convexos separados entre sí y del hub
            radio = rng.uniform(0.6, 1.1)
            cx, cy = rng.uniform(1.2, 8.8), rng.uniform(1.2, 8.8)
            if math.dist((cx, cy), hub) < radio + 0.8:
                continue
            if any(math.dist((cx, cy), (ox, oy)) < radio + otro_radio + 0.6 for ox, oy, otro_radio in discos):
                continue
            lados, giro = rng.randint(4, 6), rng.uniform(0, 2 * math.pi)
            angulos = [giro + 2 * math.pi * (i + rng.uniform(-0.25, 0.25)) / lados for i in range(lados)]
            poligonos.append([[round(cx + radio * math.cos(a), 4), round(cy + radio * math.sin(a), 4)]
                              for a in angulos])
            discos.append((cx, cy, radio))
        puntos = [hub]
        while len(puntos) < n + 1:               # destinos fuera de las zonas y separados entre sí
            p = (round(rng.uniform(0.3, 9.7), 4), round(rng.uniform(0.3, 9.7), 4))
            if any(math.dist(p, (cx, cy)) < radio + 0.3 for cx, cy, radio in discos):
                continue
            if any(math.dist(p, q) < 0.6 for q in puntos):
                continue
            puntos.append(p)
        zonas = [{"center": [round(rng.uniform(1, 9), 4), round(rng.uniform(1, 9), 4)],
                  "radius": round(rng.uniform(0.9, 1.6), 3), "weight": round(rng.uniform(2.0, 6.0), 2)}
                 for _ in range(num_sensibles)]
        estaciones = set(rng.sample(range(1, n + 1), max(2, n // 3)))
        angulo_viento = rng.uniform(0, 2 * math.pi)
        datos = {
            "name": f"n{n:02d}", "hub": list(hub),
            "destinations": [{"id": i, "x": x, "y": y, "station": i in estaciones}
                             for i, (x, y) in enumerate(puntos) if i > 0],
            "no_fly_zones": poligonos, "sensitive_zones": zonas,
            "battery": {"capacity": 100.0, "consumption_per_km": 6.0},
            "wind": [round(0.25 * math.cos(angulo_viento), 4), round(0.25 * math.sin(angulo_viento), 4)],
            "base_risk_per_km": 0.2, "safety_margin": 0.05,
        }
        try:
            heuristica_geometrica(Grafo(Instancia(datos)))   # comprueba que hay alguna ruta factible
            return datos
        except (RuntimeError, ValueError):
            continue
    raise RuntimeError("No se pudo generar una instancia factible.")


def preparar_instancias():
    """Crea instancias/n10.json ... n25.json si no existen y devuelve sus rutas."""
    CARPETA_INSTANCIAS.mkdir(exist_ok=True)
    rutas = []
    for n, num_no_fly, num_sensibles in ESTUDIO:
        ruta = CARPETA_INSTANCIAS / f"n{n}.json"
        if not ruta.exists():
            ruta.write_text(json.dumps(generar_mapa(n, num_no_fly, num_sensibles, 2026 + n), indent=1),
                            encoding="utf-8")
        rutas.append(ruta)
    return rutas


# ---------------------------------------------------------------------------
# Medidas
# ---------------------------------------------------------------------------

def medir_cpu(funcion):
    """(resultado, segundos de CPU) de una ejecución."""
    gc.collect()
    inicio = time.process_time()
    resultado = funcion()
    return resultado, time.process_time() - inicio


def memoria_maxima(funcion):
    """Pico de memoria (bytes) de una ejecución aparte con tracemalloc."""
    gc.collect()
    tracemalloc.start()
    funcion()
    pico = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    return pico


def redondear(punto):
    return (round(punto[0], 9), round(punto[1], 9), punto[2])


def no_dominados(puntos):
    unicos = sorted({redondear(p) for p in puntos})
    return [p for p in unicos if not any(q != p and domina_debil(q, p) for q in unicos)]


def estudiar(ruta_instancia):
    instancia = cargar(ruta_instancia)
    grafo, segundos_preprocesado = medir_cpu(lambda: Grafo(instancia))
    print(f"\n{instancia.nombre}: N = {instancia.n}, {len(instancia.no_fly)} zonas no-fly, "
          f"preprocesado {segundos_preprocesado * 1000:.1f} ms")
    por_tecnica = {}
    for tecnica in TECNICAS:
        tiempos, fronteras, terminadas = [], [], []
        for semilla in range(1, REPLICAS + 1):
            (archivo, termina), segundos = medir_cpu(lambda: ejecutar(tecnica, grafo, semilla))
            if semilla == 1:
                archivo_semilla_1 = archivo
            tiempos.append(segundos)
            fronteras.append(archivo.frontera())
            terminadas.append(termina)
        pico = memoria_maxima(lambda: ejecutar(tecnica, grafo, 1))
        por_tecnica[tecnica] = {"tiempos": tiempos, "fronteras": fronteras, "memoria": pico,
                                "completo": all(terminadas), "archivo_semilla_1": archivo_semilla_1}
        print(f"  {tecnica:<11} {statistics.mean(tiempos):8.3f} s  {pico / 1024:7.1f} KiB  "
              f"{len(fronteras[0])} soluciones")

    # Calidad: objetivos normalizados con el ideal y el nadir de todas las fronteras de la instancia.
    todos = [p for medida in por_tecnica.values() for frontera in medida["fronteras"] for p in frontera]
    ideal = [min(p[k] for p in todos) for k in range(3)]
    nadir = [max(p[k] for p in todos) for k in range(3)]
    escala = [max(nadir[k] - ideal[k], 1e-9) for k in range(3)]
    referencia = no_dominados(todos)
    for medida in por_tecnica.values():
        medida["hv"], medida["div"], medida["aporta"] = [], [], []
        for frontera in medida["fronteras"]:
            normalizada = [tuple((p[k] - ideal[k]) / escala[k] for k in range(3)) for p in frontera]
            medida["hv"].append(hipervolumen(normalizada, (1.1, 1.1, 1.1)))
            medida["div"].append(diversidad(normalizada))
            medida["aporta"].append(sum(1 for p in frontera if redondear(p) in referencia))
    return {"instancia": instancia, "grafo": grafo, "preprocesado": segundos_preprocesado,
            "tecnicas": por_tecnica, "referencia": referencia}


def escalado_bb():
    """B&B sin límite de tiempo en mapas pequeños: la frontera que da es exacta."""
    filas = []
    for n in ESCALADO_BB:
        grafo = Grafo(Instancia(generar_mapa(n, 3, 3, 2026 + n)))
        (archivo, estadisticas), segundos = medir_cpu(lambda: branch_and_bound(grafo))
        filas.append((n, segundos, estadisticas["nodos"], estadisticas["podas"],
                      len(archivo.soluciones), math.factorial(n)))
        print(f"  B&B exacto N = {n}: {segundos:.3f} s, {estadisticas['nodos']} nodos, "
              f"{estadisticas['podas']} podas")
    return filas


# ---------------------------------------------------------------------------
# Tablas y gráficas
# ---------------------------------------------------------------------------

def formato_tiempo(segundos):
    return f"{segundos * 1000:.2f} ms" if segundos < 1 else f"{segundos:.2f} s"


def media_y_desviacion(valores, formato=lambda v: f"{v:.3f}"):
    return f"{formato(statistics.mean(valores))} ± {formato(statistics.pstdev(valores))}"


def guardar_tablas(estudios, escalado):
    lineas = ["# Resultados", "",
              f"Tiempo de CPU: media ± desviación de {REPLICAS} réplicas. B&B con límite de {LIMITE_BB:.0f} s.", "",
              "## Tabla 1. Tiempo y memoria pico", "",
              "| N | Preprocesado | B&B | Geométrica | Recocido | Mem. B&B | Mem. geom. | Mem. recocido | B&B termina |",
              "|---:|---:|---:|---:|---:|---:|---:|---:|---|"]
    filas_csv = []
    for estudio in estudios:
        n, medidas = estudio["instancia"].n, estudio["tecnicas"]
        termina = "sí" if medidas["B&B"]["completo"] else "no (límite)"
        tiempos = " | ".join(media_y_desviacion(medidas[t]["tiempos"], formato_tiempo) for t in TECNICAS)
        memorias = " | ".join(f"{medidas[t]['memoria'] / 1024:.1f} KiB" for t in TECNICAS)
        lineas.append(f"| {n} | {formato_tiempo(estudio['preprocesado'])} | {tiempos} | {memorias} | {termina} |")
        for t in TECNICAS:
            medida = medidas[t]
            filas_csv.append([n, t, statistics.mean(medida["tiempos"]), statistics.pstdev(medida["tiempos"]),
                              medida["memoria"], statistics.mean(medida["hv"]), statistics.mean(medida["div"]),
                              statistics.mean(len(frontera) for frontera in medida["fronteras"])])
    lineas += ["", "## Tabla 2. Calidad de la frontera (objetivos normalizados)", "",
               "| N | Técnica | Soluciones | Hipervolumen | Diversidad | En la frontera de referencia |",
               "|---:|---|---:|---:|---:|---:|"]
    for estudio in estudios:
        for t in TECNICAS:
            medida = estudio["tecnicas"][t]
            soluciones = media_y_desviacion([len(frontera) for frontera in medida["fronteras"]], lambda v: f"{v:.1f}")
            lineas.append(f"| {estudio['instancia'].n} | {t} | {soluciones} | {media_y_desviacion(medida['hv'])} | "
                          f"{media_y_desviacion(medida['div'])} | "
                          f"{statistics.mean(medida['aporta']):.1f} de {len(estudio['referencia'])} |")
    lineas += ["", "## Tabla 3. Escalado del B&B exacto (sin límite de tiempo)", "",
               "| N | Tiempo de CPU | Nodos | Podas | Puntos de la frontera exacta | N! |",
               "|---:|---:|---:|---:|---:|---:|"]
    lineas += [f"| {n} | {formato_tiempo(segundos)} | {nodos} | {podas} | {puntos} | {factorial} |"
               for n, segundos, nodos, podas, puntos, factorial in escalado]
    lineas += ["", "## Frontera de referencia (distancia km, riesgo, recargas)", ""]
    lineas += [f"- N = {estudio['instancia'].n}: "
               + ", ".join(f"({d:.2f}, {r:.2f}, {c})" for d, r, c in estudio["referencia"])
               for estudio in estudios]
    (CARPETA_RESULTADOS / "resultados.md").write_text("\n".join(lineas) + "\n", encoding="utf-8")
    with open(CARPETA_RESULTADOS / "resultados.csv", "w", newline="", encoding="utf-8") as fichero:
        escritor = csv.writer(fichero)
        escritor.writerow(["N", "tecnica", "tiempo_medio_s", "desviacion_s", "memoria_bytes",
                           "hipervolumen", "diversidad", "soluciones"])
        escritor.writerows(filas_csv)


def guardar_graficas(estudios, escalado):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("  (matplotlib no está instalado: se omiten las gráficas)")
        return
    plt.rcParams.update({"font.size": 11})
    colores = {"B&B": "#c0392b", "Geométrica": "#2471a3", "Recocido": "#229954"}
    ns = [estudio["instancia"].n for estudio in estudios]

    # Figura 1: tiempo frente a N en escala logarítmica.
    fig, ax = plt.subplots(figsize=(7, 3.6))
    for t in TECNICAS:
        ax.errorbar(ns, [statistics.mean(estudio["tecnicas"][t]["tiempos"]) for estudio in estudios],
                    yerr=[statistics.pstdev(estudio["tecnicas"][t]["tiempos"]) for estudio in estudios],
                    marker="o", capsize=3, color=colores[t],
                    label=t + (f" (límite {LIMITE_BB:.0f} s)" if t == "B&B" else ""))
    ax.plot([fila[0] for fila in escalado], [fila[1] for fila in escalado], "s--", color=colores["B&B"],
            alpha=0.6, label="B&B exacto sin límite")
    ax.set_yscale("log")
    ax.set_xlabel("N (destinos)")
    ax.set_ylabel("Tiempo de CPU (s)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(CARPETA_RESULTADOS / "figura1_tiempo.png", dpi=200)
    plt.close(fig)

    # Figura 2: hipervolumen y diversidad por técnica.
    fig, ejes = plt.subplots(1, 2, figsize=(9, 3.4))
    ancho = 0.27
    for ax, clave, titulo in zip(ejes, ("hv", "div"), ("Hipervolumen (mayor es mejor)", "Diversidad")):
        for k, t in enumerate(TECNICAS):
            xs = [i + (k - 1) * ancho for i in range(len(ns))]
            ax.bar(xs, [statistics.mean(estudio["tecnicas"][t][clave]) for estudio in estudios], ancho,
                   yerr=[statistics.pstdev(estudio["tecnicas"][t][clave]) for estudio in estudios], capsize=2,
                   color=colores[t], label=t)
        ax.set_xticks(range(len(ns)), [f"N={n}" for n in ns])
        ax.set_title(titulo, fontsize=11)
        ax.grid(True, axis="y", alpha=0.3)
    ejes[0].legend(fontsize=9)
    fig.tight_layout()
    fig.savefig(CARPETA_RESULTADOS / "figura2_calidad.png", dpi=200)
    plt.close(fig)

    # Figura 3: frontera de la instancia mayor y mapa con la ruta más corta del recocido.
    estudio = estudios[-1]
    instancia, grafo = estudio["instancia"], estudio["grafo"]
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9, 4))
    marcadores = {"B&B": "s", "Geométrica": "^", "Recocido": "o"}
    for t in TECNICAS:
        frontera = estudio["tecnicas"][t]["fronteras"][0]
        ax1.scatter([p[0] for p in frontera], [p[1] for p in frontera], marker=marcadores[t], color=colores[t],
                    s=28, alpha=0.8, label=t)
    ax1.set_xlabel("Distancia (km)")
    ax1.set_ylabel("Riesgo")
    ax1.set_title(f"Frontera de Pareto, N = {instancia.n}", fontsize=11)
    ax1.grid(True, alpha=0.3)
    ax1.legend(fontsize=9)
    for centro, radio, _ in instancia.zonas_sensibles:
        ax2.add_patch(plt.Circle(centro, radio, color="#f5b041", alpha=0.3))
    for poligono in instancia.no_fly:
        ax2.add_patch(plt.Polygon(poligono, color="#7f8c8d", alpha=0.8))
    ruta_mas_corta = min(estudio["tecnicas"]["Recocido"]["archivo_semilla_1"].soluciones)[1]
    circuito = [0] + list(ruta_mas_corta) + [0]
    for a, b in zip(circuito, circuito[1:]):
        xs, ys = zip(*grafo.camino[a][b])
        ax2.plot(xs, ys, color=colores["Recocido"], lw=1.3)
    for i, (x, y) in enumerate(instancia.puntos):
        es_estacion = i in instancia.estaciones
        ax2.plot(x, y, "*" if i == 0 else ("D" if es_estacion else "o"),
                 color="black" if i == 0 else ("#2471a3" if es_estacion else "#333333"),
                 ms=12 if i == 0 else 5)
    ax2.set_xlim(0, 10)
    ax2.set_ylim(0, 10)
    ax2.set_aspect("equal")
    ax2.set_title("Ruta más corta (gris: no-fly; naranja: sensible)", fontsize=10)
    fig.tight_layout()
    fig.savefig(CARPETA_RESULTADOS / "figura3_frontera_mapa.png", dpi=200)
    plt.close(fig)


def main():
    CARPETA_RESULTADOS.mkdir(exist_ok=True)
    rutas = [Path(ruta) for ruta in sys.argv[1:]] or preparar_instancias()
    print("Experimento 1: tiempo, memoria y calidad de las tres técnicas")
    estudios = sorted((estudiar(ruta) for ruta in rutas), key=lambda estudio: estudio["instancia"].n)
    print("\nExperimento 2: escalado del B&B exacto")
    escalado = escalado_bb()
    guardar_tablas(estudios, escalado)
    guardar_graficas(estudios, escalado)
    print(f"\nHecho: tablas y gráficas en {CARPETA_RESULTADOS}/")


if __name__ == "__main__":
    main()
