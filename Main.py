from Vectors import Vector, Vector_Set, projection
from Matrices import Matrice, Matrice_Carre
'''
To do: (avec ordre de prioriter)
scale and error for PLU
diagonalizability (see black notebook)
higher power matrices
Wilkinson shift pour les matrices symétriques
shifts exceptionnels
schur with deflation
Add checkers to make sure that when a matrice of vector_set is made, all lines and vectors are the same size
'''

Z = Matrice([ #matrice sym
    [ 4,  2, -3,  7,  1, -5,  8,  3, -2,  6],
    [ 2,  9,  5, -4,  6,  3, -1,  7,  8, -3],
    [-3,  5,  2,  8, -7,  4,  6, -2,  3,  1],
    [ 7, -4,  8, -6,  2,  9, -3,  5,  1,  4],
    [ 1,  6, -7,  2,  5, -8,  4,  6, -5,  9],
    [-5,  3,  4,  9, -8,  1,  7, -6,  2,  5],
    [ 8, -1,  6, -3,  4,  7, -2,  1,  9, -4],
    [ 3,  7, -2,  5,  6, -6,  1,  8, -3,  2],
    [-2,  8,  3,  1, -5,  2,  9, -3,  6,  7],
    [ 6, -3,  1,  4,  9,  5, -4,  2,  7, -5]
])

B = Matrice([ #det = 0
    [ 1, 2, 3, -1],
    [ 2, 3, 5,  1],
    [-1, 1, 0,  4],
    [ 3, 1, 4,  2]
])

A = Matrice([ #matrice schur
    [ 3, -4,  2,  7, -1],
    [ 4,  3,  5, -2,  8],
    [ 0,  0,  6,  3,  1],
    [ 0,  0,  0, -2,  5],
    [ 0,  0,  0, -5, -2]
])


C = Matrice([
    [1,0,1,0],
    [0,1,1,0],
    [0,0,0,1]
    ])

D = Matrice([
    [1,1,0,1,0],
    [0,0,1,1,0],
    [0,0,0,0,1]
    ])

V = Vector([1,2,3])

v = Vector([1, 1j])
w = Vector([3, 8j])

print(Z.eigenspaces)



'''Test de vitesse
from random import Random
from time import perf_counter

n = 20 #mettre la dimension de la matrice carrée
r = Random(23)
A = Matrice([[r.randint(-9, 9) for j in range(n)] #fait une matrice
             for i in range(n)])

A_sym = [[0] * n for x in range(n)]

for i in range(n):
    for j in range(i, n):
        A_sym[i][j] = A_sym[j][i] = r.randint(-9, 9)

A_sym = Matrice(A_sym)


debut = perf_counter()
#mettre la condition
A_sym.eigenvalues
fin = perf_counter()

print(fin - debut, "secondes")
'''
