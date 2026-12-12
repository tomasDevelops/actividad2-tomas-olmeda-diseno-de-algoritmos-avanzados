"""Rutas multiobjetivo de drones: tres técnicas que aproximan la frontera de Pareto.

Un dron sale del hub (vértice 0), visita todos los destinos una vez y vuelve, minimizando
a la vez (distancia, riesgo, recargas) sin cruzar nunca las zonas no-fly.

Técnica A: branch_and_bound        -> exacta, backtracking con poda por cotas.
Técnica B: heuristica_geometrica   -> barrido angular + vecino más próximo + descruce.
Técnica C: recocido_simulado       -> metaheurística con archivo de Pareto.

Solo usa la biblioteca estándar de Python.
"""

import heapq
import json
import math
import random
import sys
import time

EPS = 1e-9


# ---------------------------------------------------------------------------
# Mapa (instancia .json)
# ---------------------------------------------------------------------------

class Instancia:
    """Mapa leído de un .json. El vértice 0 es el hub; 1..N son los destinos."""

    def __init__(self, datos):
        destinos = sorted(datos["destinations"], key=lambda destino: destino["id"])
        self.nombre = datos.get("name", "instancia")
        self.puntos = [tuple(datos["hub"])] + [(destino["x"], destino["y"]) for destino in destinos]
        self.n = len(destinos)
        self.estaciones = {0} | {i for i, destino in enumerate(destinos, 1) if destino.get("station")}
        self.no_fly = [[tuple(punto) for punto in poligono] for poligono in datos["no_fly_zones"]]
        self.zonas_sensibles = [(tuple(zona["center"]), zona["radius"], zona["weight"])
                                for zona in datos["sensitive_zones"]]
        self.capacidad = datos["battery"]["capacity"]               # 100 % de batería
        self.consumo_por_km = datos["battery"]["consumption_per_km"]  # % por km sin viento
        self.viento = tuple(datos.get("wind", (0.0, 0.0)))
        self.riesgo_por_km = datos.get("base_risk_per_km", 0.2)
        self.margen = datos.get("safety_margin", 0.05)


def cargar(ruta_fichero):
    with open(ruta_fichero, encoding="utf-8") as fichero:
        return Instancia(json.load(fichero))


# ---------------------------------------------------------------------------
# Geometría
# ---------------------------------------------------------------------------

def orientacion(o, a, b):
    """Signo del producto vectorial (a - o) x (b - o): 1 izquierda, -1 derecha, 0 colineales."""
    valor = (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    return 1 if valor > 1e-12 else -1 if valor < -1e-12 else 0


def en_segmento(p, q, r):
    """Suponiendo p, q, r colineales, indica si r está dentro del segmento pq."""
    return (min(p[0], q[0]) - 1e-12 <= r[0] <= max(p[0], q[0]) + 1e-12
            and min(p[1], q[1]) - 1e-12 <= r[1] <= max(p[1], q[1]) + 1e-12)


def se_tocan(p1, p2, p3, p4):
    """Test de las cuatro orientaciones: ¿los segmentos p1p2 y p3p4 se cortan o se tocan? O(1)."""
    o1, o2 = orientacion(p3, p4, p1), orientacion(p3, p4, p2)
    o3, o4 = orientacion(p1, p2, p3), orientacion(p1, p2, p4)
    if o1 != o2 and o3 != o4 and 0 not in (o1, o2, o3, o4):
        return True
    return ((o1 == 0 and en_segmento(p3, p4, p1)) or (o2 == 0 and en_segmento(p3, p4, p2))
            or (o3 == 0 and en_segmento(p1, p2, p3)) or (o4 == 0 and en_segmento(p1, p2, p4)))


def se_cruzan(p1, p2, p3, p4):
    """Cruce propio: se cortan en un punto interior de los dos segmentos."""
    return (orientacion(p3, p4, p1) * orientacion(p3, p4, p2) < 0
            and orientacion(p1, p2, p3) * orientacion(p1, p2, p4) < 0)


def lados(poligono):
    return [(poligono[i], poligono[(i + 1) % len(poligono)]) for i in range(len(poligono))]


def dentro_de_poligono(p, poligono):
    """Punto dentro (o sobre el borde) de un polígono convexo: nunca cambia el sentido de giro."""
    giros = {orientacion(a, b, p) for a, b in lados(poligono)}
    return not (1 in giros and -1 in giros)


def visible(p, q, poligonos):
    """El segmento pq no toca ningún lado de ninguna zona no-fly."""
    return not any(se_tocan(p, q, a, b) for poligono in poligonos for a, b in lados(poligono))


def km_dentro_del_circulo(p, q, centro, radio):
    """Km del segmento pq que quedan dentro de un círculo (zona sensible)."""
    dx, dy = q[0] - p[0], q[1] - p[1]
    fx, fy = p[0] - centro[0], p[1] - centro[1]
    a = dx * dx + dy * dy
    b = 2 * (fx * dx + fy * dy)
    c = fx * fx + fy * fy - radio * radio
    discriminante = b * b - 4 * a * c
    if a == 0 or discriminante <= 0:
        return 0.0
    entrada = max(0.0, (-b - math.sqrt(discriminante)) / (2 * a))
    salida = min(1.0, (-b + math.sqrt(discriminante)) / (2 * a))
    return max(0.0, salida - entrada) * math.sqrt(a)


def esquinas_seguras(poligono, margen):
    """Vértices del polígono alejados `margen` km de su centro, para rodearlo sin tocarlo."""
    cx = sum(p[0] for p in poligono) / len(poligono)
    cy = sum(p[1] for p in poligono) / len(poligono)
    esquinas = []
    for x, y in poligono:
        d = math.hypot(x - cx, y - cy)            # distancia de la esquina al centro
        esquinas.append((cx + (x - cx) * (d + margen) / d, cy + (y - cy) * (d + margen) / d))
    return esquinas


# ---------------------------------------------------------------------------
# Grafo con pesos <distancia, riesgo, batería>
# ---------------------------------------------------------------------------

def dijkstra(vecinos, origen):
    """Caminos mínimos desde `origen` con cola de prioridad. O((V + A) log V)."""
    distancia = [math.inf] * len(vecinos)
    padre = [-1] * len(vecinos)
    distancia[origen] = 0.0
    cola = [(0.0, origen)]
    while cola:
        d, u = heapq.heappop(cola)
        if d > distancia[u]:
            continue
        for v, peso in vecinos[u]:
            if d + peso < distancia[v]:
                distancia[v], padre[v] = d + peso, u
                heapq.heappush(cola, (d + peso, v))
    return distancia, padre


class Grafo:
    """Grafo dirigido completo entre hub y destinos.

    dist[i][j], riesgo[i][j] y bateria[i][j] son las tres componentes del peso de la
    arista i -> j; camino[i][j] es la línea que sigue el dron para no cruzar zonas no-fly.
    """

    def __init__(self, instancia):
        self.inst, self.n = instancia, instancia.n
        for i, p in enumerate(instancia.puntos):
            if any(dentro_de_poligono(p, poligono) for poligono in instancia.no_fly):
                raise ValueError(f"El vértice {i} está dentro de una zona no-fly.")

        # 1) Grafo de visibilidad: vértices de la misión + esquinas de las zonas no-fly.
        nodos = list(instancia.puntos)
        for poligono in instancia.no_fly:
            nodos += [esquina for esquina in esquinas_seguras(poligono, instancia.margen)
                      if not any(dentro_de_poligono(esquina, otro) for otro in instancia.no_fly)]
        vecinos = [[] for _ in nodos]
        for i in range(len(nodos)):
            for j in range(i + 1, len(nodos)):
                if visible(nodos[i], nodos[j], instancia.no_fly):
                    longitud = math.dist(nodos[i], nodos[j])
                    vecinos[i].append((j, longitud))
                    vecinos[j].append((i, longitud))

        # 2) Dijkstra desde cada vértice de la misión: trayectoria más corta que evita las zonas.
        tam = self.n + 1
        self.dist = [[0.0] * tam for _ in range(tam)]
        self.riesgo = [[0.0] * tam for _ in range(tam)]
        self.bateria = [[0.0] * tam for _ in range(tam)]
        self.camino = [[[] for _ in range(tam)] for _ in range(tam)]
        for i in range(tam):
            distancia, padre = dijkstra(vecinos, i)
            for j in range(tam):
                if i == j:
                    continue
                if distancia[j] == math.inf:
                    raise ValueError(f"No hay trayectoria entre {i} y {j}.")
                camino, v = [], j
                while v != -1:
                    camino.append(nodos[v])
                    v = padre[v]
                camino.reverse()
                # 3) Pesos de la arista a partir de la trayectoria real.
                tramos = list(zip(camino, camino[1:]))
                self.dist[i][j] = distancia[j]
                self.riesgo[i][j] = sum(self.riesgo_tramo(p, q) for p, q in tramos)
                self.bateria[i][j] = sum(self.consumo_tramo(p, q) for p, q in tramos)
                self.camino[i][j] = camino

    def riesgo_tramo(self, p, q):
        """Riesgo base por km más el peso de cada zona sensible por los km volados dentro."""
        riesgo = self.inst.riesgo_por_km * math.dist(p, q)
        for centro, radio, peso in self.inst.zonas_sensibles:
            riesgo += peso * km_dentro_del_circulo(p, q, centro, radio)
        return riesgo

    def consumo_tramo(self, p, q):
        """Con viento en contra se gasta más batería: por eso el grafo es dirigido."""
        longitud = math.dist(p, q)
        if longitud == 0:
            return 0.0
        viento_en_contra = -((q[0] - p[0]) * self.inst.viento[0] + (q[1] - p[1]) * self.inst.viento[1]) / longitud
        return self.inst.consumo_por_km * longitud * (1 + viento_en_contra)

    def evaluar(self, orden):
        """Objetivos (distancia, riesgo, recargas) del circuito 0 -> orden -> 0, o None si no es factible.

        Recargas mínimas para ese orden con la regla voraz: no recargar hasta que haga
        falta y hacerlo entonces en la última estación visitada.
        """
        capacidad, estaciones = self.inst.capacidad, self.inst.estaciones
        distancia = riesgo = gasto_desde_recarga = gasto_desde_estacion = 0.0
        recargas, previo = 0, 0
        for v in list(orden) + [0]:
            distancia += self.dist[previo][v]
            riesgo += self.riesgo[previo][v]
            gasto_desde_recarga += self.bateria[previo][v]
            gasto_desde_estacion += self.bateria[previo][v]
            if gasto_desde_recarga > capacidad:
                if gasto_desde_estacion > capacidad:
                    return None                   # ni recargando en la última estación llega
                recargas += 1
                gasto_desde_recarga = gasto_desde_estacion
            if v in estaciones:
                gasto_desde_estacion = 0.0
            previo = v
        return (distancia, riesgo, recargas)

    def media(self, matriz):
        """Media de una matriz de pesos sin contar la diagonal."""
        return sum(map(sum, matriz)) / (self.n * (self.n + 1))


# ---------------------------------------------------------------------------
# Pareto
# ---------------------------------------------------------------------------

def domina_debil(a, b):
    """a no es peor que b en ningún objetivo (los tres se minimizan)."""
    return a[0] <= b[0] + EPS and a[1] <= b[1] + EPS and a[2] <= b[2]


class Archivo:
    """Rutas mutuamente no dominadas: la aproximación a la frontera de Pareto."""

    def __init__(self):
        self.soluciones = []                      # lista de (objetivos, ruta)

    def cubre(self, objetivos):
        return any(domina_debil(otros, objetivos) for otros, _ in self.soluciones)

    def anadir(self, objetivos, ruta):
        """Inserta la ruta si nadie la domina y quita las que ella domina. O(|archivo|)."""
        if self.cubre(objetivos):
            return
        self.soluciones = [(otros, r) for otros, r in self.soluciones if not domina_debil(objetivos, otros)]
        self.soluciones.append((objetivos, tuple(ruta)))

    def frontera(self):
        return sorted(objetivos for objetivos, _ in self.soluciones)


def hipervolumen(puntos, referencia):
    """Volumen dominado en 3 objetivos: área 2D por rebanadas del tercer objetivo (recargas)."""
    niveles = sorted({p[2] for p in puntos if p[2] < referencia[2]})
    total = 0.0
    for k, nivel in enumerate(niveles):
        techo = niveles[k + 1] if k + 1 < len(niveles) else referencia[2]
        area, mejor_y = 0.0, referencia[1]
        for x, y, _ in sorted(p for p in puntos if p[2] <= nivel + EPS):
            if x < referencia[0] and y < mejor_y:
                area += (referencia[0] - x) * (mejor_y - y)
                mejor_y = y
        total += area * (techo - nivel)
    return total


def diversidad(puntos):
    """Distancia euclídea media entre todas las parejas de soluciones."""
    parejas = [(p, q) for i, p in enumerate(puntos) for q in puntos[i + 1:]]
    return sum(math.dist(p, q) for p, q in parejas) / len(parejas) if parejas else 0.0


# ---------------------------------------------------------------------------
# Técnica A: Branch and Bound multiobjetivo
# ---------------------------------------------------------------------------

class TiempoAgotado(Exception):
    pass


def branch_and_bound(grafo, limite_segundos=None):
    """Recorre en profundidad las permutaciones de destinos y guarda las rutas no dominadas.
        Devuelve (archivo, estadísticas) con estadísticas = {"nodos", "podas", "completo"}.
    """
    n, dist, riesgo, bateria = grafo.n, grafo.dist, grafo.riesgo, grafo.bateria
    capacidad, estaciones = grafo.inst.capacidad, grafo.inst.estaciones
    archivo = Archivo()
    for objetivos, ruta in heuristica_geometrica(grafo).soluciones:
        archivo.anadir(objetivos, ruta)
    estadisticas = {"nodos": 0, "podas": 0, "completo": True}
    fin = None if limite_segundos is None else time.process_time() + limite_segundos

    # Salidas de cada vértice ordenadas de más barata a más cara (para la cota).
    salidas_dist = [sorted((dist[v][u], u) for u in range(n + 1) if u != v) for v in range(n + 1)]
    salidas_riesgo = [sorted((riesgo[v][u], u) for u in range(n + 1) if u != v) for v in range(n + 1)]
    media_dist, media_riesgo = grafo.media(dist), grafo.media(riesgo)

    def salida_mas_barata(salidas, v, permitidos):
        return next(valor for valor, u in salidas[v] if u in permitidos)

    ruta = []

    def explorar(actual, pendientes, distancia, riesgo_acumulado, gasto_desde_recarga, gasto_desde_estacion, recargas):
        estadisticas["nodos"] += 1
        if fin is not None and estadisticas["nodos"] % 1024 == 0 and time.process_time() > fin:
            raise TiempoAgotado
        if not pendientes:                        # ruta completa: falta volver al hub
            objetivos = grafo.evaluar(ruta)
            if objetivos is not None:
                archivo.anadir(objetivos, ruta)
            return

        # PODA: vector de cotas inferiores de cualquier ruta que complete esta rama.
        permitidos = pendientes | {0}
        cota_dist = distancia + salida_mas_barata(salidas_dist, actual, pendientes)
        cota_riesgo = riesgo_acumulado + salida_mas_barata(salidas_riesgo, actual, pendientes)
        for v in pendientes:
            cota_dist += salida_mas_barata(salidas_dist, v, permitidos)
            cota_riesgo += salida_mas_barata(salidas_riesgo, v, permitidos)
        if archivo.cubre((cota_dist, cota_riesgo, recargas)):
            estadisticas["podas"] += 1
            return

        # RAMIFICAR: primero los destinos más prometedores; se descartan los que agotan la batería.
        hijos = []
        for v in pendientes:
            nuevo_gasto_recarga = gasto_desde_recarga + bateria[actual][v]
            nuevo_gasto_estacion = gasto_desde_estacion + bateria[actual][v]
            nuevas_recargas = recargas
            if nuevo_gasto_recarga > capacidad:
                if nuevo_gasto_estacion > capacidad:
                    continue
                nuevas_recargas += 1
                nuevo_gasto_recarga = nuevo_gasto_estacion
            if v in estaciones:
                nuevo_gasto_estacion = 0.0
            prioridad = dist[actual][v] / media_dist + riesgo[actual][v] / media_riesgo
            hijos.append((prioridad, v, nuevo_gasto_recarga, nuevo_gasto_estacion, nuevas_recargas))
        for _, v, nuevo_gasto_recarga, nuevo_gasto_estacion, nuevas_recargas in sorted(hijos):
            ruta.append(v)
            explorar(v, pendientes - {v}, distancia + dist[actual][v], riesgo_acumulado + riesgo[actual][v],
                     nuevo_gasto_recarga, nuevo_gasto_estacion, nuevas_recargas)
            ruta.pop()

    sys.setrecursionlimit(max(sys.getrecursionlimit(), n + 100))
    try:
        explorar(0, frozenset(range(1, n + 1)), 0.0, 0.0, 0.0, 0.0, 0)
    except TiempoAgotado:
        estadisticas["completo"] = False
    return archivo, estadisticas


# ---------------------------------------------------------------------------
# Técnica B: heurística geométrica
# ---------------------------------------------------------------------------

def coste_mixto(grafo, peso_distancia):
    """Matriz peso_distancia * distancia + (1 - peso_distancia) * riesgo, ambos divididos por su media."""
    media_dist, media_riesgo = grafo.media(grafo.dist), grafo.media(grafo.riesgo)
    return [[peso_distancia * grafo.dist[i][j] / media_dist + (1 - peso_distancia) * grafo.riesgo[i][j] / media_riesgo
             for j in range(grafo.n + 1)] for i in range(grafo.n + 1)]


def coste_ruta(coste, orden):
    circuito = [0] + list(orden) + [0]
    return sum(coste[a][b] for a, b in zip(circuito, circuito[1:]))


def barrido_angular(grafo):
    """Destinos ordenados por su ángulo alrededor del hub."""
    puntos = grafo.inst.puntos
    hx, hy = puntos[0]
    return sorted(range(1, grafo.n + 1), key=lambda v: math.atan2(puntos[v][1] - hy, puntos[v][0] - hx))


def vecino_mas_proximo(coste, n):
    pendientes, orden, actual = set(range(1, n + 1)), [], 0
    while pendientes:
        actual = min(pendientes, key=lambda v: coste[actual][v])
        pendientes.remove(actual)
        orden.append(actual)
    return orden


def descruzar(grafo, coste, orden):
    """Mientras dos tramos se crucen y deshacer el cruce mejore el coste, se invierte el tramo intermedio.
        En el plano, un circuito que se cruza a sí mismo siempre se puede acortar. O(N^3).
    """
    puntos = grafo.inst.puntos
    orden, coste_actual = list(orden), coste_ruta(coste, orden)
    mejora = True
    while mejora:
        mejora = False
        circuito = [0] + orden
        m = len(circuito)
        for i in range(m - 2):
            for j in range(i + 2, m):
                if i == 0 and j == m - 1:
                    continue                      # son tramos consecutivos (se tocan en el hub)
                if se_cruzan(puntos[circuito[i]], puntos[circuito[i + 1]],
                             puntos[circuito[j]], puntos[circuito[(j + 1) % m]]):
                    nuevo = orden[:i] + orden[i:j][::-1] + orden[j:]
                    if coste_ruta(coste, nuevo) < coste_actual - 1e-12:
                        orden, coste_actual, mejora = nuevo, coste_ruta(coste, nuevo), True
                        break
            if mejora:
                break
    return orden


def vecino_con_bateria(grafo, coste):
    """Reparación: vecino más próximo que nunca se aleja de la última estación más de lo que da la batería."""
    capacidad, estaciones = grafo.inst.capacidad, grafo.inst.estaciones
    pendientes, orden, actual, gasto = set(range(1, grafo.n + 1)), [], 0, 0.0
    while pendientes:
        alcanzables = [v for v in pendientes if gasto + grafo.bateria[actual][v] <= capacidad]
        if not alcanzables:
            return None
        if gasto > capacidad / 2 and any(v in estaciones for v in alcanzables):
            alcanzables = [v for v in alcanzables if v in estaciones]
        siguiente = min(alcanzables, key=lambda v: coste[actual][v])
        gasto = 0.0 if siguiente in estaciones else gasto + grafo.bateria[actual][siguiente]
        pendientes.remove(siguiente)
        orden.append(siguiente)
        actual = siguiente
    return orden


def heuristica_geometrica(grafo, num_pesos=11):
    """Barrido angular y vecino más próximo, descruzados, con  pesos entre distancia y riesgo."""
    archivo = Archivo()
    pesos = [k / (num_pesos - 1) for k in range(num_pesos)]
    for peso in pesos:
        coste = coste_mixto(grafo, peso)
        for inicial in (barrido_angular(grafo), vecino_mas_proximo(coste, grafo.n)):
            ruta = descruzar(grafo, coste, inicial)
            for sentido in (ruta, ruta[::-1]):    # grafo dirigido: el sentido importa
                objetivos = grafo.evaluar(sentido)
                if objetivos is not None:
                    archivo.anadir(objetivos, sentido)
    if not archivo.soluciones:                    # ninguna llega por batería: se repara
        for peso in pesos:
            ruta = vecino_con_bateria(grafo, coste_mixto(grafo, peso))
            if ruta is not None and grafo.evaluar(ruta) is not None:
                archivo.anadir(grafo.evaluar(ruta), ruta)
    if not archivo.soluciones:
        raise RuntimeError("No se encontró ninguna ruta factible por batería.")
    return archivo


# ---------------------------------------------------------------------------
# Técnica C: recocido simulado multiobjetivo
# ---------------------------------------------------------------------------

def ruta_vecina(orden, rng):
    """Invertir un tramo (2-opt), mover un destino o intercambiar dos."""
    i, j = sorted(rng.sample(range(len(orden)), 2))
    sorteo = rng.random()
    if sorteo < 0.5:                              # 2-opt
        return orden[:i] + orden[i:j + 1][::-1] + orden[j + 1:]
    nuevo = list(orden)
    if sorteo < 0.8:                              # mover el destino i a la posición j
        nuevo.insert(j, nuevo.pop(i))
    else:                                         # intercambiar i y j
        nuevo[i], nuevo[j] = nuevo[j], nuevo[i]
    return nuevo


def recocido_simulado(grafo, semilla=0, num_pesos=6, evaluaciones_por_destino=20000):
    """Refina las rutas de la técnica B con un recocido por cada peso entre distancia y riesgo.
    """
    rng = random.Random(semilla)
    n = grafo.n
    iniciales = heuristica_geometrica(grafo).soluciones
    archivo = Archivo()
    for objetivos, ruta in iniciales:
        archivo.anadir(objetivos, ruta)
    escala_dist = min(objetivos[0] for objetivos, _ in iniciales)
    escala_riesgo = min(objetivos[1] for objetivos, _ in iniciales)

    evaluaciones_por_peso = evaluaciones_por_destino * n // num_pesos
    paso_enfriamiento = 5 * n
    alfa = 0.005 ** (paso_enfriamiento / evaluaciones_por_peso)   # acaba en el 0,5 % de la temperatura inicial

    for k in range(num_pesos):
        peso = k / (num_pesos - 1)

        def coste(objetivos):
            return peso * objetivos[0] / escala_dist + (1 - peso) * objetivos[1] / escala_riesgo + 0.02 * objetivos[2]

        objetivos, ruta = min(iniciales, key=lambda solucion: coste(solucion[0]))
        actual, coste_actual = list(ruta), coste(objetivos)

        # Temperatura inicial: un empeoramiento medio se acepta con probabilidad 0,5.
        muestras = (grafo.evaluar(ruta_vecina(actual, rng)) for _ in range(100))
        diferencias = [abs(coste(o) - coste_actual) for o in muestras if o is not None]
        temperatura = (sum(diferencias) / len(diferencias) if diferencias else 0.1) / math.log(2) or 1e-6

        for evaluacion in range(evaluaciones_por_peso):
            candidata = ruta_vecina(actual, rng)
            objetivos = grafo.evaluar(candidata)
            if objetivos is not None:
                archivo.anadir(objetivos, candidata)
                delta = coste(objetivos) - coste_actual
                if delta <= 0 or rng.random() < math.exp(-delta / temperatura):
                    actual, coste_actual = candidata, coste_actual + delta
            if (evaluacion + 1) % paso_enfriamiento == 0:
                temperatura *= alfa
    return archivo
