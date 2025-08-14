import os
from collections import defaultdict, deque
from graphviz import Digraph

EPS = 'ε'       # epsilon interno
CONCAT = '.'    # concatenación explícita
PRIORIDAD_OP = { '*': 3, '+': 3, '?': 3, CONCAT: 2, '|': 1 }
OP_UNARIOS = {'*', '+', '?'}

UNICODE_OP_MAP = {
    '∗': '*', '×': '*',
    '·': CONCAT, '•': CONCAT, '∘': CONCAT,
    '∣': '|', '｜': '|',
    '（': '(', '）': ')',
}

# ====== normalización / tokenización ======
def normaliza_char(c: str) -> str:
    if c == 'e':           # permitir 'e' como epsilon de entrada
        return EPS
    return UNICODE_OP_MAP.get(c, c)

def si_simbolobase(c: str) -> bool:
    if c == EPS:
        return True
    return c.isalpha() or c.isdigit()

def insertar_concatenaciones(exp: str) -> str:
    exp = ''.join(normaliza_char(ch) for ch in exp if not ch.isspace())
    res = []
    for i, c in enumerate(exp):
        c = normaliza_char(c)
        res.append(c)
        if i + 1 < len(exp):
            a = c
            b = normaliza_char(exp[i + 1])
            a_conc = si_simbolobase(a) or a == ')' or a in OP_UNARIOS
            b_conc = si_simbolobase(b) or b == '('
            if a_conc and b_conc:
                res.append(CONCAT)
    return ''.join(res)

def a_postfija(exp: str) -> str:
    salida, pila = [], []
    for crudo in exp:
        c = normaliza_char(crudo)
        if si_simbolobase(c) and c != '(':
            salida.append(c)
        elif c == '(':
            pila.append(c)
        elif c == ')':
            while pila and pila[-1] != '(':
                salida.append(pila.pop())
            if not pila:
                raise ValueError("Paréntesis desbalanceados")
            pila.pop()
        elif c in PRIORIDAD_OP:
            while pila and pila[-1] in PRIORIDAD_OP and PRIORIDAD_OP[pila[-1]] >= PRIORIDAD_OP[c]:
                salida.append(pila.pop())
            pila.append(c)
        else:
            raise ValueError(f"Símbolo no reconocido: {crudo}")
    while pila:
        op = pila.pop()
        if op in ('(', ')'):
            raise ValueError("Paréntesis desbalanceados al final")
        salida.append(op)
    return ''.join(salida)

# ====== AFN por Thompson ======
class AFN:
    def __init__(self, inicio, aceptacion, trans, contador):
        self.inicio = inicio
        self.aceptacion = aceptacion
        self.trans = trans      
        self.contador = contador

    def agregar_trans(self, o, s, d):
        self.trans[o][s].add(d)

def nuevo_estado(contador):
    e = contador[0]
    contador[0] += 1
    return e

def thompson_postfija(post: str) -> AFN:
    pila = []
    trans = defaultdict(lambda: defaultdict(set))
    contador = [0]

    for c_raw in post:
        c = normaliza_char(c_raw)
        if c in OP_UNARIOS or c in (CONCAT, '|'):
            if c == '*':
                a = pila.pop()
                ini, fin = nuevo_estado(contador), nuevo_estado(contador)
                trans[ini][EPS].update({a.inicio, fin})
                trans[a.aceptacion][EPS].update({a.inicio, fin})
                # merge transiciones de a
                for o, dmap in a.trans.items():
                    for s, ds in dmap.items():
                        trans[o][s] |= ds
                pila.append(AFN(ini, fin, trans, contador))

            elif c == '+':
                a = pila.pop()
                ini, fin = nuevo_estado(contador), nuevo_estado(contador)
                trans[ini][EPS].add(a.inicio)
                trans[a.aceptacion][EPS].update({a.inicio, fin})
                for o, dmap in a.trans.items():
                    for s, ds in dmap.items():
                        trans[o][s] |= ds
                pila.append(AFN(ini, fin, trans, contador))

            elif c == '?':
                a = pila.pop()
                ini, fin = nuevo_estado(contador), nuevo_estado(contador)
                trans[ini][EPS].update({a.inicio, fin})
                trans[a.aceptacion][EPS].add(fin)
                for o, dmap in a.trans.items():
                    for s, ds in dmap.items():
                        trans[o][s] |= ds
                pila.append(AFN(ini, fin, trans, contador))

            elif c == CONCAT:
                b, a = pila.pop(), pila.pop()
                trans[a.aceptacion][EPS].add(b.inicio)
                for af in (a, b):
                    for o, dmap in af.trans.items():
                        for s, ds in dmap.items():
                            trans[o][s] |= ds
                pila.append(AFN(a.inicio, b.aceptacion, trans, contador))

            elif c == '|':
                b, a = pila.pop(), pila.pop()
                ini, fin = nuevo_estado(contador), nuevo_estado(contador)
                trans[ini][EPS].update({a.inicio, b.inicio})
                trans[a.aceptacion][EPS].add(fin)
                trans[b.aceptacion][EPS].add(fin)
                for af in (a, b):
                    for o, dmap in af.trans.items():
                        for s, ds in dmap.items():
                            trans[o][s] |= ds
                pila.append(AFN(ini, fin, trans, contador))

        else:
            ini, fin = nuevo_estado(contador), nuevo_estado(contador)
            s = c if c != 'e' else EPS
            trans[ini][s].add(fin)
            pila.append(AFN(ini, fin, trans, contador))

    if len(pila) != 1:
        raise ValueError("Expresión mal formada")
    return pila[0]

# ====== Simulación de AFN ======
def cierre_epsilon(trans, estados):
    res = set(estados)
    cola = deque(estados)
    while cola:
        u = cola.popleft()
        for v in trans[u].get(EPS, set()):
            if v not in res:
                res.add(v)
                cola.append(v)
    return res

def mover(trans, estados, simbolo):
    dest = set()
    for u in estados:
        for v in trans[u].get(simbolo, set()):
            dest.add(v)
    return dest

def simula_afn(afn: AFN, cadena: str) -> bool:
    activos = cierre_epsilon(afn.trans, {afn.inicio})
    for ch in cadena:
        ch = normaliza_char(ch)
        activos = cierre_epsilon(afn.trans, mover(afn.trans, activos, ch))
    return afn.aceptacion in activos

# ====== Dibujo del AFN ======

def dibuja_afn(afn: AFN, ruta_png: str):
    base, _ = os.path.splitext(ruta_png)

    dot = Digraph(format="png")
    dot.attr(rankdir="LR", splines="true", nodesep="0.35", ranksep="0.5")
    dot.attr("node", shape="circle", fontsize="10")

    # nodo de inicio
    start_id = "__start__"
    dot.node(start_id, label="", shape="point")
    dot.edge(start_id, str(afn.inicio), label="")

    # agregar nodos
    todos = set(afn.trans.keys())
    for o, dmap in afn.trans.items():
        todos.add(o)
        for _, ds in dmap.items():
            for d in ds:
                todos.add(d)

    for n in sorted(todos):
        if n == afn.aceptacion:
            dot.node(str(n), shape="doublecircle", style="filled", fillcolor="#ffcc80") # color de estado final
        elif n == afn.inicio:
            dot.node(str(n), style="filled", fillcolor="#8fd19e") # color de estado incial
        else:
            dot.node(str(n), style="filled", fillcolor="#9cd1f7")# color de estado de aceptación

    # aristas
    for o, dmap in afn.trans.items():
        for s, ds in dmap.items():
            label = "ε" if s == EPS else str(s)
            for d in ds:
                dot.edge(str(o), str(d), label=label)

    out_png = dot.render(filename=base, cleanup=True)
    if out_png != ruta_png:
        os.makedirs(os.path.dirname(ruta_png), exist_ok=True)
        try:
            os.replace(out_png, ruta_png)
        except Exception:
            pass

def procesa_archivos(ruta_exp="expresiones.txt", ruta_cad="cadenas.txt"):
    # Lee entradas
    try:
        with open(ruta_exp, encoding="utf-8") as f:
            expresiones = [line.strip() for line in f if line.strip()]
    except FileNotFoundError:
        print(f"No se encontró {ruta_exp}")
        return
    try:
        with open(ruta_cad, encoding="utf-8") as f:
            cadenas = [line.strip() for line in f if line.strip()]
    except FileNotFoundError:
        print(f"No se encontró {ruta_cad}")
        cadenas = []

    print("=== AFN por Thompson y simulación ===")
    for idx, ex in enumerate(expresiones, start=1):
        try:
            # Normaliza y pasa a postfija
            exp_norm = insertar_concatenaciones(ex)
            post = a_postfija(exp_norm)

            # Construye AFN
            afn = thompson_postfija(post)

            # Dibuja AFN
            ruta_png = os.path.join("salidas", f"AFN_{idx}.png")
            dibuja_afn(afn, ruta_png)

            # Simula con todas las cadenas
            print(f"Expresión #{idx}: {ex}")
            if not cadenas:
                print("  (No hay cadenas para simular)")
            for w in cadenas:
                verdict = "sí" if simula_afn(afn, w) else "no"
                print(f"  w = {w} -> {verdict}")

        except Exception as e:
            print(f"Expresión #{idx} inválida: {ex} Error: {e}")

if __name__ == "__main__":
    procesa_archivos("expresiones.txt", "cadenas.txt")
