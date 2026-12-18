import numpy as np
#import number_theory
from functools import cached_property

class Scalar:
    def __init__(self,valeur):
        if isinstance(valeur, float) or isinstance(valeur, int):
            self.valeur = valeur
    
    def __mul__(self, objet_2):
        if isinstance(objet_2, Matrice_Carre):
            return objet_2 * self
        return "Mult not defined"
        

class Matrice_Carre:
    '''
    Si c'est un calcule qui retourne un matrice, c'est une méthode.
    sinon, c'est un attribue
    par contre on utilise pas les parenthèse, a cause de @cached_property
    '''
    def __init__(self,liste):
        self.matrice_liste = liste
        self.dimension = len(liste)
    
    @cached_property
    def det(self):
        return determinant_func(self.matrice_liste)
    
    @cached_property
    def inv(self):
        inv_A = inverse_func(self.matrice_liste,self.det)
        if inv_A == None:
            return None
        else:
            resultat = Matrice_Carre(inv_A)
            resultat.inv = self
            resultat.det = 1/self.det
            return resultat
    
    @cached_property
    def trans(self):
        resultat = Matrice_Carre(transposer_func(self.matrice_liste))
        resultat.trans = self
        return resultat
    
  
    def __add__(self,matrice2):
        if isinstance(matrice2, Matrice_Carre) and self.dimension == matrice2.dimension:
            matrice_add = []
            for i in range(self.dimension):
                ligne_add = []
                for j in range(self.dimension):
                    ligne_add.append(self.matrice_liste[i][j] + matrice2.matrice_liste[i][j])
                matrice_add.append(ligne_add)
            return Matrice_Carre(matrice_add)
        return "Addition not defined"
    
    def __sub__(self,matrice2):
        return self + matrice2 * Scalar(-1)
    
    def __neg__(self):
        return self * Scalar(-1)
    
    def __mul__(self,objet_2):
        if isinstance(objet_2, Scalar):
            matrice_add = []
            
            for i in range(self.dimension):
                ligne_temp = []
                for j in range(self.dimension):
                    ligne_temp.append(self.matrice_liste[i][j] * objet_2.valeur)
                matrice_add.append(ligne_temp)
            return Matrice_Carre(matrice_add)
        
        if isinstance(objet_2, Matrice_Carre):
            matrice_mult = []
            
            for i in range(self.dimension):
                ligne_temp = []
                for j in range(self.dimension):
                    total = 0
                    for k in range(self.dimension):
                        total = total + (self.matrice_liste[i][k] * objet_2.matrice_liste[k][j])
                    ligne_temp.append(total)
                matrice_mult.append(ligne_temp)
            
            A = Matrice_Carre(matrice_mult) #on crée l'objet matrice
            if "det" in self.__dict__ and "det" in objet_2.__dict__: #on trickshot le calcule juste si c'est déja en mémoire
                A.det = self.det * objet_2.det
    
            return A
        
        return "Mult not defined"
    
    def __pow__(self,n):
        matrice_pow = Matrice_Carre(identity_maker_func(self.dimension))
        if n > 0:
            for i in range(n):
                matrice_pow = matrice_pow*self
            return matrice_pow
        
        elif n == 0:
            return matrice_pow
        
        else:
            if self.inv != None:
                return (self.inv)**n #c'est juste (A-1)^n
            else:
                return None
                
    def __repr__(self):
        ligne_string = ""
        for ligne in self.matrice_liste:
            ligne_string = ligne_string + "("
            for element in ligne:
                ligne_string = ligne_string + f"{element:8.2f}"
            ligne_string = ligne_string + ") \n"
        return ligne_string
        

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
    
def identity_maker_func(dim):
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

X = [
    [3, 2, 6, 1, 4, 5, 0, 2, 7],
    [4, 5, 1, 2, 3, 6, 2, 0, 4],
    [2, 4, 7, 3, 0, 2, 6, 5, 2],
    [6, 0, 2, 5, 1, 3, 7, 4, 2],
    [0, 6, 4, 2, 5, 1, 4, 2, 3],
    [4, 2, 0, 6, 2, 7, 3, 5, 4],
    [2, 4, 6, 0, 4, 2, 5, 1, 7],
    [6, 2, 4, 2, 0, 6, 4, 3, 5],
    [4, 0, 2, 6, 4, 2, 6, 2, 1]
]

B = [[1,2,3],[4,5,6],[7,8,10]]
A =[[7,-3,4],[2,8,-5],[9,1,6]]

B = Matrice_Carre(B)
A = Matrice_Carre(A)
X = Matrice_Carre(X)

print(X.det)
print(X**3)
print((X**3).det)





