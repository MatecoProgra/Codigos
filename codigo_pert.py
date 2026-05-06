"""
Hecho por Ivan Mateo Rosas Serrato
Declaro que este codigo es de mi autoria
"""


#Definicion de actividades
#Formato: 'ID': (a, m, b, descripción, [predecesoras])

ACTIVIDADES = {
    'A': (3,  6,  12, 'Identificación del blanco terapéutico', []),
    'B': (8,  12, 18, 'Síntesis de candidatos moleculares',    ['A']),
    'C': (5,  8,  12, 'Cribado in vitro',                      ['B']),
    'D': (1,  2,  4,  'Selección candidato líder (NCE)',        ['C']),
    'E': (12, 18, 30, 'Toxicología preclínica GLP',             ['D']),
    'F': (8,  12, 18, 'Farmacocinética y modelado PK/PD',       ['D']),
    'G': (8,  12, 18, 'Formulación farmacéutica (CMC)',         ['D']),
    'H': (3,  6,  12, 'Escalado de manufactura',                ['G', 'F']),
    'I': (12, 12, 14, 'Estudios de estabilidad ICH Q1',         ['G']),
    'J': (4,  6,  9,  'Preparación IND / CTA',                  ['E', 'F', 'H', 'I']),
    'K': (1,  2,  3,  'Aprobación regulatoria IND / CTA',       ['J']),
    'L': (12, 18, 24, 'Fase I — Seguridad',                     ['K']),
    'M': (18, 24, 36, 'Fase II — Eficacia',                     ['L']),
    'N': (24, 36, 60, 'Fase III — Ensayo pivotal',               ['M']),
    'O': (8,  12, 18, 'Análisis estadístico + NDA/MAA',         ['N']),
    'P': (10, 12, 18, 'Revisión FDA / EMA',                     ['O']),
    'Q': (2,  3,  5,  'Aprobación y lanzamiento comercial',     ['P']),
}



#Calcular tiempo 
def calcular_te(a, m, b):    
    return round((a + 4 * m + b) / 6, 2)
#Calcular Varianza
def calcular_varianza(a, b):
    
    return round(((b - a) / 6) ** 2, 4)


#Orden Topologico
def orden_topologico(actividades):
    from collections import deque

    in_degree = {k: 0 for k in actividades}
    sucesores = {k: [] for k in actividades}

    for k, (_, _, _, _, preds) in actividades.items():
        for p in preds:
            sucesores[p].append(k)
            in_degree[k] += 1

    cola = deque([k for k in actividades if in_degree[k] == 0])
    orden = []

    while cola:
        nodo = cola.popleft()
        orden.append(nodo)
        for s in sucesores[nodo]:
            in_degree[s] -= 1
            if in_degree[s] == 0:
                cola.append(s)

    return orden, sucesores


#Early start y Early finish
def paso_adelante(actividades, orden, te):
    ES, EF = {}, {}
    for k in orden:
        preds = actividades[k][4]
        ES[k] = max((EF[p] for p in preds), default=0)
        EF[k] = ES[k] + te[k]
    return ES, EF


#Late start y Late finish
def paso_atras(actividades, orden, sucesores, te, EF):
    T_total = max(EF.values())
    LF, LS = {}, {}

    for k in reversed(orden):
        sucs = sucesores[k]
        LF[k] = min((LS[s] for s in sucs), default=T_total)
        LS[k] = LF[k] - te[k]

    return LS, LF, T_total

#Algoritmo de ruta critica
def encontrar_ruta_critica(actividades, ES, LS, sucesores):
    criticas = {k for k in actividades if round(LS[k] - ES[k], 4) == 0}

    # Reconstruir la secuencia de la ruta crítica
    inicio = [k for k in criticas if not actividades[k][4]]
    ruta, visitados = [], set()

    def dfs(nodo):
        if nodo in visitados:
            return
        visitados.add(nodo)
        ruta.append(nodo)
        for s in sucesores[nodo]:
            if s in criticas:
                dfs(s)

    for s in inicio:
        dfs(s)

    return criticas, ruta

#Mostramos los resultados en pantalla
def imprimir_resultados(actividades, te, varianza, ES, EF, LS, LF, T_total, criticas, ruta_critica):

    # ── Tabla principal ──
    print("\nTabla de parametros PERT")
    print(f"{'ID':<4} {'Actividad':<42} {'te':>5} {'σ²':>6} "
          f"{'ES':>5} {'EF':>5} {'LS':>5} {'LF':>5} {'H':>5}  {'Crítica'}")

    FASES = {
        'A': 'Investigación Básica',
        'E': 'Preclínico',
        'G': 'Manufactura / CMC',
        'J': 'Regulatorio I',
        'L': 'Ensayos Clínicos',
        'O': 'Regulatorio II',
    }
    INICIO_FASE = list(FASES.keys())

    for k in actividades:
        if k in INICIO_FASE:
            print(f"\n  ▸ {FASES[k]}")

        h = round(LS[k] - ES[k], 2)
        critica_str = "  ◀ CRÍTICA" if k in criticas else ""
        print(f"  {k:<4} {actividades[k][3]:<42} {te[k]:>5.1f} {varianza[k]:>6.2f} "
              f"{ES[k]:>5.1f} {EF[k]:>5.1f} {LS[k]:>5.1f} {LF[k]:>5.1f} {h:>5.1f}"
              f"{critica_str}")


    # ── Ruta crítica ──
    print(f"\n{'RUTA CRÍTICA':^105}")
    print()
    ruta_str = " → ".join(ruta_critica)
    print(f"  Secuencia : {ruta_str}")
    print(f"  Duración  : {T_total:.1f} meses  ≈  {T_total/12:.2f} años")

    dur_rc = sum(te[k] for k in ruta_critica)
    var_rc = sum(varianza[k] for k in ruta_critica)
    sigma  = var_rc ** 0.5
    print(f"  Σ te RC   : {dur_rc:.1f} meses")
    print(f"  Varianza  : {var_rc:.2f}  →  σ = {sigma:.2f} meses")
    print(f"  IC 95%    : [{T_total - 2*sigma:.1f} , {T_total + 2*sigma:.1f}] meses"
          f"  ≈  [{(T_total-2*sigma)/12:.1f} , {(T_total+2*sigma)/12:.1f}] años")

    # ── Holguras ──
    print(f"\n{'ACTIVIDADES CON HOLGURA POSITIVA':^105}")
    hay_holgura = False
    for k in actividades:
        h = round(LS[k] - ES[k], 2)
        if h > 0:
            print(f"  {k}  {actividades[k][3]:<42}  H = {h:.1f} meses")
            hay_holgura = True
    if not hay_holgura:
        print("  (ninguna — todas las actividades son críticas)")

    # ── Resumen ──
    total_act  = len(actividades)
    n_criticas = len(criticas)
    print("Resultados")
    print()
    print(f"  Total actividades      : {total_act}")
    print(f"  Actividades críticas   : {n_criticas}  ({n_criticas/total_act*100:.0f}%)")
    print(f"  Actividades con holgura: {total_act - n_criticas}")
    print(f"  Duración total proyecto: {T_total:.1f} meses  ≈  {T_total/12:.2f} años")
def main():
    # Tiempos esperados y varianzas
    te       = {k: calcular_te(*v[:3])       for k, v in ACTIVIDADES.items()}
    varianza = {k: calcular_varianza(v[0], v[2]) for k, v in ACTIVIDADES.items()}

    # Orden topológico y mapa de sucesores
    orden, sucesores = orden_topologico(ACTIVIDADES)

    # Pasos adelante y atrás
    ES, EF              = paso_adelante(ACTIVIDADES, orden, te)
    LS, LF, T_total     = paso_atras(ACTIVIDADES, orden, sucesores, te, EF)

    # Ruta crítica
    criticas, ruta      = encontrar_ruta_critica(ACTIVIDADES, ES, LS, sucesores)

    # Mostrar resultados
    imprimir_resultados(ACTIVIDADES, te, varianza, ES, EF, LS, LF,
                        T_total, criticas, ruta)


if __name__ == '__main__':
    main()
