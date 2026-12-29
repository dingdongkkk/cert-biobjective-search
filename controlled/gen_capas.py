# Cadena gruesa: D capas de K nodos, bipartito completo entre capas consecutivas, más un origen s
# conectado a la primera capa y un destino t tras la última. Costes anticorrelados: c1 uniforme en
# [0, C] y c2 = C - c1 + ruido. Todo camino s-t tiene D+1 arcos; los frentes crecen con la capa y
# cada nodo recibe K frentes parecidos, así que casi todas las extensiones encoladas acaban dominadas.
import sys, random
K, D, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
C = 1000; rng = random.Random(seed)
n = K*D + 2; s = 1; t = n
node = lambda l, j: 2 + l*K + j          # capa l (desde 0), posición j
w = sys.stdout.write
w(f'p sp {n} {K + K*K*(D-1) + K}\n')
def arco(u, v):
    c1 = rng.randrange(C+1); w(f'a {u} {v} {c1} {C-c1+rng.randrange(C//10+1)}\n')
for j in range(K): arco(s, node(0, j))
for l in range(D-1):
    for j in range(K):
        for k in range(K): arco(node(l, j), node(l+1, k))
for j in range(K): arco(node(D-1, j), t)
