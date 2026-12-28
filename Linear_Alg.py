from functools import cached_property
from math import atan, pi, cos, sin, sqrt
import numpy as np

class Scalar:
    def __init__(self,valeur):
        if isinstance(valeur, float) or isinstance(valeur, int):
            self.valeur = valeur
    
    def __mul__(self, objet_2):
        if isinstance(objet_2, Matrice):
            return objet_2 * self
        return "Mult not defined"
    
class Vector:
    def __init__(self,liste):
        self.valeur = liste
    
    @cached_property
    def norm(self):
        somme = 0
        for x in self.valeur:
            somme = somme + x**2
        return np.sqrt(somme)
    
    @cached_property
    def normalized(self):
        liste = []
        for x in self.valeur:
            liste.append(x/self.norm)
        return Vector(liste)
    
    def __repr__(self):
        ligne_string = "("
        for x in self.valeur:
            ligne_string = ligne_string + f"{x:6.2f}"
        return ligne_string + ")"
    
def projection(a,b):
    '''prend deux vecteurs et project b sur a'''
    if not isinstance(a, Vector) or not isinstance(b, Vector):
        return "projection not defined (vectors needed)"
    
    
    
        
class Matrice:
    '''
    Si c'est un calcule qui retourne un matrice, c'est une méthode.
    sinon, c'est un attribue
    par contre on utilise pas les parenthèse, a cause de @cached_property
    '''
    def __new__(cls, liste): #avant init, on vérifie comment la matrice doit être initialiser
        if cls is Matrice and liste and len(liste) == len(liste[0]): 
            return super().__new__(Matrice_Carre)
        
        return super().__new__(cls)
    
    def __init__(self,liste):
        self.matrice_liste = liste
        self.nb_lignes = len(liste)
        self.nb_colonnes = len(liste[0])
        self.dimension = (self.nb_lignes, self.nb_colonnes)
        
    def __add__(self,matrice2):
        if isinstance(matrice2, Matrice) and self.dimension == matrice2.dimension: #doit être exactement pareil
            matrice_add = []
            for i in range(self.nb_lignes):
                ligne_add = []
                for j in range(self.nb_colonnes):
                    ligne_add.append(self.matrice_liste[i][j] + matrice2.matrice_liste[i][j]) #add chaque entrer
                matrice_add.append(ligne_add)
            return Matrice(matrice_add)
        return "Addition not defined"
    
    def __sub__(self, matrice2):
        return self + matrice2 * Scalar(-1)
    
    def __neg__(self):
        return self * Scalar(-1)
    
    def __mul__(self,objet_2):
        if isinstance(objet_2, Scalar):
            matrice_add = []
            
            for i in range(self.nb_lignes):
                ligne_temp = []
                for j in range(self.nb_colonnes):
                    ligne_temp.append(self.matrice_liste[i][j] * objet_2.valeur)
                matrice_add.append(ligne_temp)
                
            return Matrice(matrice_add)
        
        if isinstance(objet_2, Matrice) and self.nb_colonnes == objet_2.nb_lignes: #condition pour multiplication de matrice
            #multiplication a la cegep
            matrice_mult = []
            
            for i in range(self.nb_lignes):
                ligne_temp = []
                for j in range(objet_2.nb_colonnes):
                    total = 0
                    for k in range(self.nb_colonnes):
                        #longueur commune k, pour une entrée on parcours les entrées de la ligne de l'objet de gauche et colonne de objet de droite
                        total = total + (self.matrice_liste[i][k] * objet_2.matrice_liste[k][j])
                    ligne_temp.append(total)
                matrice_mult.append(ligne_temp)
            
            return Matrice(matrice_mult) 
        
        return "Mult not defined"
    
    def __pow__(self,n):
        return "Power not defined"
    
    #pas d'inverse ni de determinant pour une matrice en général
    @cached_property
    def det(self):
        return "Determinant not defined"
    
    @cached_property
    def inv(self):
        return "inverse not defined"
    
    @cached_property
    def trans(self):
        resultat = Matrice(transposer_func(self.matrice_liste))
        resultat.trans = self
        return resultat
    
    def __repr__(self):
        ligne_string = ""
        for ligne in self.matrice_liste:
            ligne_string = ligne_string + "("
            for element in ligne:
                ligne_string = ligne_string + f"{element:8.2f}"
            ligne_string = ligne_string + ") \n"
        return ligne_string

class Matrice_Carre(Matrice):
    def __init__(self,liste):
        self.matrice_liste = liste
        self.nb_lignes = len(liste)
        self.nb_colonnes = self.nb_lignes
        self.dimension = (self.nb_lignes, self.nb_colonnes)
    
    @cached_property
    def det(self):
        if self.est_triangulaire:
            product = 1
            for i in range(self.nb_lignes):
                product = product * self.matrice_liste[i][i]
            return product
    #on appelle la fonction qui prend la liste caracteristique de la matrice
        '''return determinant_func(self.matrice_liste) #Ancien truc si jamais'''
        return self.U.det * (-1)**self.LU[0]
    
    @cached_property
    def est_inversible(self):
        if self.det == 0:
            return False
        else:
            return True
    
    @cached_property
    def est_triangulaire(self):
        for i in range(self.nb_lignes):
            if all(x == 0 for x in self.matrice_liste[i][(i+1):]):
                upper_triangulaire = True
            else:
                upper_triangulaire = False
                break
            
        if not upper_triangulaire:
            for i in range(self.nb_lignes):
                if all(x == 0 for x in self.matrice_liste[i][:i]):
                    lower_triangulaire = True
                else:
                    lower_triangulaire = False
                    break
        
        if upper_triangulaire or lower_triangulaire:
            return True
        else:
            return False
    
    @cached_property
    def est_symetrique(self):
        for i in range(self.nb_lignes):
            colonne = []
            for j in range(self.nb_lignes):
                colonne.append(self.matrice_liste[j][i])

            if self.matrice_liste[i] != colonne:
                return False
        
        return True
        
    def __pow__(self,n):
        matrice_pow = Matrice(identity_maker_func(self.nb_lignes))
        if n > 0:
            for i in range(n):
                matrice_pow = matrice_pow*self
            return matrice_pow
        
        elif n == 0:
            return matrice_pow
        
        else:
            if self.est_inversible:
                return (self.inv)**n #c'est juste (A-1)^n
            else:
                return None
            
    '''
    Factorisation LU, on fait un attribue L et U. Le U devient simplement le row reduction. P est orthogonal et la matrice de permulation. souvant P = I
    Pour l'instant, juste definie pour matrice carrée...
    '''
    
    @cached_property
    def LU(self):
        permuted = False
        permutation_number = 0
        P = identity_maker_func(self.nb_lignes) #matrice de permutation
        L = identity_maker_func(self.nb_lignes)
        U = [ligne[:] for ligne in self.matrice_liste] #on fait une copie car le row reduction modifie directement la liste donner.
        for i in range(len(U)):
            if U[i][i] != 0:
                for j in range(i+1,len(U)):
                    k = -(U[j][i]/U[i][i]) #U[i][i] on a la colonne i car le pivot est a la même colonne que ligne
                    row_combination_func(U,j,i,k)
                    U[j][i] = 0 #on force 0 pour éviter les erreurs d'arondissement
                    L[j][i] = -k #on met l'inverse de l'operation sur L
            elif U[i][i] == 0:
                for j in range(i+1,len(U)):
                    if U[j][i] != 0:
                        row_switch_func(U,i,j)
                        row_switch_func(P,i,j) #on ajuste la matrice de permuation
                        L[i][:i], L[j][:i] = L[j][:i], L[i][:i]
                        permutation_number = permutation_number + 1
                        permuted = True
                        break #un fois switcher on n'a finis
                if permuted: #si le pivot existe on vient faire le processus en dessous du pivot
                    for j in range(i+1,len(U)):
                        k = -(U[j][i]/U[i][i]) #U[i][i] on a la colonne i car le pivot est a la même colonne que ligne
                        row_combination_func(U,j,i,k)
                        U[j][i] = 0
                        L[j][i] = -k
                    permuted = False
                #si rien se passe la colonne n'a pas de pivots et le determinant est nul
        return (permutation_number,Matrice(U), Matrice(L), Matrice(P))
        
    @cached_property
    def U(self):
        U = self.LU[1]
        return U
        
    @cached_property
    def L(self):
        L = self.LU[2]
        return L
        
    @cached_property
    def P(self):
        P = self.LU[3]
        P.inv = P.trans
        return P
    
    @cached_property
    def inv(self):
        ''' Ancien prog avec matrice matrice adjointe
        inv_A = inverse_func(self.matrice_liste,self.det)
        if not self.est_inversible:
            return None
        else:
            resultat = Matrice_Carre(inv_A)
            resultat.inv = self
            resultat.det = 1/self.det
            return resultat
        '''
        if self.est_inversible:
            U_inv = [[] for x in range(self.nb_lignes)]
            L_inv = [[] for x in range(self.nb_lignes)]
            for i in range(self.nb_lignes): #position of the 1
                for j in range(self.nb_lignes-1,-1,-1):
                    if j > i:
                        U_inv[j].append(0)
                    else:
                        if j == i:
                            z = 1 #il a un 1 a la position i dans la matrice identiter
                        else:
                            z = 0                         
                        for k in range(j+1,self.nb_lignes):
                            z = z - self.U.matrice_liste[j][k] * U_inv[k][i] #previous computed variable                    
                        z = z/self.U.matrice_liste[j][j]
                        U_inv[j].append(z)
                    
                    l = (self.nb_lignes-1) - j  
                    if l < i:
                        L_inv[l].append(0)
                    else:
                        if l == i:
                            x = 1 #il a un 1 a la position i dans la matrice identiter
                        else:
                            x = 0
                        for k in range(l):
                            x = x - self.L.matrice_liste[l][k] * L_inv[k][i] #previous computed variable                    
                        L_inv[l].append(x)
                    
             
            U_inv = Matrice(U_inv)
            L_inv = Matrice(L_inv)
            A_inv = U_inv * L_inv * self.P
            return A_inv
        
        else:
            return None
        
    @cached_property
    def diagonalize(self):
        n = self.nb_lignes
        if self.est_symetrique:
            B = Matrice([ligne[:] for ligne in self.matrice_liste])
            P = Matrice(identity_maker_func(n))
            rotation_performed = True
            while rotation_performed:
                rotation_performed = False
                for i in range(n-1):
                    for j in range(i+1,n):
                        if B.matrice_liste[i][j] > 1e-12:
                            a = B.matrice_liste[i][i]
                            b = B.matrice_liste[i][j]
                            d = B.matrice_liste[j][j]
                            if a == d:
                                theta = pi / 4
                            else:
                                theta = 0.5 * atan(2*b/(a-d))
                                
                            '''c'est ça que on veut faire, mais vue que l'operation est simple on fait un changement de colonnes
                            R = Matrice(rotation_matrix_func(n, i, j, theta))
                            B = R.trans * B * R
                            P = P * R
                            '''
                            #pour B*R:
                            rotation_column_func(B.matrice_liste,i,j,cos(theta),sin(theta))
                            #pour R.trans * B:
                            rotation_row_func(B.matrice_liste,i,j,cos(theta),sin(theta))
                            
                            #pour P
                            rotation_column_func(P.matrice_liste,i,j,cos(theta),sin(theta))
                           

                            
                            rotation_performed = True
                
            return (B,P)
        else:
            return "matrice might no be diagonalizable"
        
    @cached_property
    def eigenvalues(self):
        if self.est_symetrique:
            values = []
            for i in range(self.nb_lignes):
                values.append(self.diagonalize[0].matrice_liste[i][i])
            
            return values
        else:
            return "eigen values not defined"
    
    @cached_property
    def trace(self):
        return sum(self.eigenvalues)
'''
Les fonctions prennent des listes régulières en arguments, et retournes des listes régulières
Mettre "func" quand c'est une function
ces fonctions sont utilisées par la méthodes et attribues des matrices, sans plus
on réserve tout operation directe pour la classe
'''

'''
Cette fonction est inutile
mettre number_theory dans le folder pour utiliser...
def transformer_matrice_carre(liste): 
    if number_theory.nmb_divisors(len(liste))%2 != 0:
        x = int(np.sqrt(len(liste))) #changer pour ma propre fonction plus tard
        liste_matrice = []
        for y in range(x,len(liste)+1,x):
            liste_matrice.append(liste[y-x:y])
        return liste_matrice
    else:
        return "Matrice is not square"
'''
    
def identity_maker_func(dim): #fait une matrice identiter d'une certaine dimension
    identity = []
    for i in range(dim):
        une_ligne = [0] * dim
        une_ligne[i] = 1
        identity.append(une_ligne)
    return identity

def transposer_func(matrice):
    matrice_trans = []
    for y in range(len(matrice[0])):
        ligne = []
        for x in range(len(matrice)):
            ligne.append(matrice[x][y])
        matrice_trans.append(ligne)
    return matrice_trans

def rotation_matrix_func(n, i, j, theta):
    R = identity_maker_func(n)

    c = cos(theta)
    s = sin(theta)

    R[i][i] = c
    R[j][j] = c
    R[i][j] = -s
    R[j][i] = s

    return R

def rotation_column_func(matrice, i, j, c, s):
    for k in range(len(matrice)):
        x = matrice[k][i]
        y = matrice[k][j]

        matrice[k][i] = c*x + s*y
        matrice[k][j] = -s*x + c*y

def rotation_row_func(matrice, i, j, c, s):
    for k in range(len(matrice)):
        x = matrice[i][k]
        y = matrice[j][k]

        matrice[i][k] = c*x + s*y
        matrice[j][k] = -s*x + c*y

'''Row operations'''
'''Modifie directement la liste passée en entrer'''
def row_combination_func(matrice,ligne_to_mod_position,ligne_position,k,l=1):
    #k: factor  |   ligne_position: ligne ajouter   |   ligne_to_mod_position: ligne qui est remplacer
    for i in range(len(matrice[ligne_to_mod_position])):
        matrice[ligne_to_mod_position][i] = l*matrice[ligne_to_mod_position][i] + matrice[ligne_position][i]*k

def row_mult_factork_func(matrice, ligne_position, k):
    for i in range(len(matrice[ligne_position])):
        matrice[ligne_position][i] = matrice[ligne_position][i]*k

def row_switch_func(matrice, ligne1_position, ligne2_position):
    matrice[ligne1_position], matrice[ligne2_position] = matrice[ligne2_position], matrice[ligne1_position]

'''Column Operation'''
def column_combination_func(matrice,col_to_mod_position,col_position,k,l):
    '''C'i = kC'i + lCj'''
    for j in range(len(matrice)):
        matrice[j][col_to_mod_position] = k*matrice[j][col_to_mod_position] +  l*matrice[j][col_position]
        


'''
Fonctions version récursive avec la formule d'ajointe et les cofacteurs (O(n!))
Note:
On nomme les fonctions pareils comme ça on n'a pas besoin de changer les classes dépendament des méthodes utilisers
Simplement changer changer quel section est mis en commentaire


def determinant_func(matrice):
    if len(matrice) == 1:
        return matrice[0][0]
    determinant = 0
    j = 0
    for x in matrice[0]:
        determinant = determinant + (x * cof_func(0,j,matrice))
        j = j + 1
    return determinant

def cof_func(i,j,matrice):
    Mij = []
    copie_matrice =  matrice[:] #copie de la matrice
    copie_matrice.pop(i)
    for y in copie_matrice:
        new_y = y[:] #copie des sous_listes
        new_y.pop(j)
        Mij.append(new_y)
    return (-1)**(i+j+2) * determinant_func(Mij)

def matrice_cof_func(matrice):
    cof_A = []
    for i in range(len(matrice)):
        cof_ligne = []
        for j in range(len(matrice[0])):
            cof_ligne.append(cof_func(i,j,matrice))
        cof_A.append(cof_ligne)
    return cof_A

def inverse_func(matrice,determinant):
    if determinant == 0:
        return None
    adj_A = transposer_func(matrice_cof_func(matrice))
    determinant_factor = 1/determinant
    for i in range(len(matrice)):
        for j in range(len(matrice[0])):
            adj_A[i][j] = adj_A[i][j] * determinant_factor
            
    return adj_A #adjoint transformed by determinant_factor
'''

Z = Matrice([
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

A = Matrice([
    [4,  2],
    [2,  5]
])

a = Vector([3,1])
print(a.normalized)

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
A_sym.eigen_values
fin = perf_counter()

print(fin - debut, "secondes")
'''
