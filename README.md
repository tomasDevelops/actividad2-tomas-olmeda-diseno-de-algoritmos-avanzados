# Actividad 2 · Rutas multiobjetivo de drones en entornos urbanos

Un dron sale del hub, visita todos los destinos una vez y vuelve (circuito hamiltoniano),
**minimizando a la vez distancia, riesgo sobre zonas sensibles y número de recargas**, sin
cruzar nunca las zonas no-fly. Se comparan tres técnicas y cada una aproxima la frontera de Pareto.

| Técnica | Algoritmo | Función en `drones.py` | Coste |
|---|---|---|---|
| A | Branch and Bound multiobjetivo con poda por cotas | `branch_and_bound` | O(N! · N) en el peor caso |
| B | Heurística geométrica: barrido angular + vecino más próximo + descruce de aristas | `heuristica_geometrica` | O(N³) por peso |
| C | Recocido simulado con archivo de Pareto | `recocido_simulado` | O(N²) |

## Ejecución (un único comando)

```bash
make
```

Ejecuta los experimentos y genera las tablas y gráficas (unos 3-4 minutos). Sin `make`, por
ejemplo en Windows:

```bash
python experimentos.py
```

## Ficheros

| Fichero | Contenido |
|---|---|
| `drones.py` | Lectura del mapa, geometría (intersección de segmentos), grafo de visibilidad + Dijkstra, evaluación de rutas, Pareto y las tres técnicas |
| `experimentos.py` | Generador de instancias, mide tiempo de CPU (`time.process_time`), memoria máxima (`tracemalloc`) y calidad de la frontera |
| `instancias/` | Dataset: n10, n15, n20 y n25 (3–5 polígonos no-fly cada una) |
| `resultados/resultados.md` / `.csv` | Tablas de tiempo, memoria, hipervolumen, diversidad, escalado del B&B y fronteras |
| `resultados/figura1_tiempo.png` | Tiempo frente a N (escala logarítmica) |
| `resultados/figura2_calidad.png` | Hipervolumen y diversidad de cada técnica |
| `resultados/figura3_frontera_mapa.png` | Frontera de Pareto de N = 25 y mapa con la ruta más corta |

## Formato de una instancia

```json
{
 "name": "n10",
 "hub": [5.0, 5.0],
 "destinations": [{"id": 1, "x": 6.85, "y": 4.35, "station": true}, ...],
 "no_fly_zones": [[[2.9, 2.6], [1.8, 3.5], [1.3, 2.4], [2.2, 1.6]], ...],
 "sensitive_zones": [{"center": [6.5, 2.4], "radius": 1.5, "weight": 3.0}, ...],
 "battery": {"capacity": 100.0, "consumption_per_km": 6.0},
 "wind": [-0.24, 0.06],
 "base_risk_per_km": 0.2,
 "safety_margin": 0.05
}
```

Coordenadas en km. Las zonas no-fly son polígonos convexos. `station: true` marca dónde se puede
recargar (el hub siempre). Los pesos ⟨distancia, riesgo, batería⟩ de cada arista se calculan a
partir del mapa.

## Experimentos

1. **Las tres técnicas en n10, n15, n20 y n25**: tiempo de CPU (media de 5 réplicas, semillas 1–5),
   memoria pico, hipervolumen, diversidad y cuántas
   soluciones de cada técnica están en la frontera de referencia. El B&B tiene un límite de 5 s por
   ejecución.
2. **Escalado del B&B exacto**: sin límite de tiempo en mapas de N = 8 a 12, donde la frontera que
   devuelve es exacta.

Los mapas y el recocido usan semillas fijas, así que cada ejecución da las mismas fronteras.
