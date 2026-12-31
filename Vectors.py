'''Vectors'''
from functools import cached_property
from math import sqrt
from Scalars import Scalar

class Vector:
    def __init__(self,liste):
        self.list = liste
        self.dim = len(liste)
    
    def __mul__(self,objet_2):
        if isinstance(objet_2, Vector):
            if len(self.list) == len(objet_2.list):
                liste = []
                for i in range(len(self.list)):
                    liste.append(self.list[i] * objet_2.list[i])
                return sum(liste)
            else:
                raise TypeError("Vectors need to be same size")
            
        if isinstance(objet_2, float) or isinstance(objet_2, int) or isinstance(objet_2, complex):
            liste = []
            for i in range(len(self.list)):
                liste.append(self.list[i] * objet_2)
            return Vector(liste)
        
        raise TypeError("Multiplication not defined for these objects")
    
    def __rmul__(self,objet_2):
        return self * objet_2
    
    def __add__(self,objet_2):
        if isinstance(objet_2, Vector):
            if len(self.list) == len(objet_2.list):
                liste = []
                for i in range(len(self.list)):
                    liste.append(self.list[i] + objet_2.list[i])
                return Vector(liste)
            else:
                raise TypeError("Vectors need to be same size")
        else:
            raise TypeError("Addition not defined for these objects")
    
    def __sub__(self, objet_2):
        return self + objet_2 * Scalar(-1)
    
    def __neg__(self):
        return self * Scalar(-1)
            
    @cached_property
    def norm(self):
        somme = 0
        for x in self.list:
            somme = somme + x**2
        return sqrt(somme)
    
    @cached_property
    def normalized(self):
        if self.norm == 0:
            return self
        liste = []
        for x in self.list:
            liste.append(x/self.norm)
        return Vector(liste)
    
    def __repr__(self):
        return repr(Vector_Set([self]))

class Vector_Set:
    '''Reçoit une liste de colonne, fait des vecteurs'''
    def __init__(self,colonne_liste):
        if all(isinstance(vecteur, Vector) for vecteur in colonne_liste):
            self.vector_list = colonne_liste
            self.cardinality = len(colonne_liste)
        else:
            liste = []
            for vecteur in colonne_liste:
                liste.append(Vector(vecteur))
                
            '''Une liste de objet Vector pour utiliser les methodes de cette classe'''
            self.vector_list = liste
            self.cardinality = len(liste)
    
    @cached_property
    def gram_schmidt(self):
        '''retourne une base orthonormé de l'espace engendré par les vecteurs du set'''
        new_set = []
        for i in range(self.cardinality):
            vector = self.vector_list[i]
            for _ in range(2):
                for j in range(i):
                    vector = vector - projection(new_set[j], vector)
            
            if vector.norm <= 1e-12 * self.vector_list[i].norm:
                new_set.append(Vector([0]*vector.dim))
            else:
                new_set.append(vector.normalized)
                
        new_set_zeros = new_set
        new_set = [u for u in new_set if u.norm != 0]
    
        return Vector_Set(new_set)
    
    @cached_property
    def patched_orthonormal(self):
        vector_length = len(self.vector_list[0].list)
        if self.gram_schmidt.cardinality < vector_length:
            A = [x for x in self.gram_schmidt.vector_list]
            if A != []:
                pivots = self.gram_schmidt.make_a_matrice.trans.calc_RREF[1]
            else:
                pivots = []
            
            total_pivots = []
            for i in range(vector_length):
                total_pivots.append(i)
            
            for x in pivots:
                total_pivots.remove(x)
            
            for y in total_pivots:
                e = [0]*vector_length
                e[y] = 1
                
                A.append(Vector(e))
            
            return Vector_Set(A).orthonormal
            
        else:
            return self.orthonormal
    
    @cached_property
    def orthonormal(self):
        return self.gram_schmidt
    
    @cached_property
    def make_a_matrice(self):
        from Matrices import Matrice
        lines_list = []
        for i in range(len(self.vector_list[0].list)):
            liste = []
            for j in range(self.cardinality):
                liste.append(self.vector_list[j].list[i])
            lines_list.append(liste)
            
        return Matrice(lines_list)
    
    def __repr__(self):
        ligne_string = ""
        for ligne in self.make_a_matrice.rows:
            ligne_string = ligne_string + "("
            for element in ligne:
                ligne_string = ligne_string + f"{element:8.2f})("
            ligne_string = ligne_string.rstrip("(")
            ligne_string = ligne_string + "\n"
        return ligne_string
    

'''Fonctions'''
def projection(a,b):
    '''prend deux vecteurs et project b sur a'''
    if not isinstance(a, Vector) or not isinstance(b, Vector):
        raise TypeError("Projection not defined for these objects")
    
    if a.norm == 0:
        return Vector([0]*a.dim)
    
    else:
        return a * Scalar((a*b)/(a*a))