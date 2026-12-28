'''Vectors'''
from functools import cached_property
from math import sqrt
from Scalars import Scalar

class Vector:
    def __init__(self,liste):
        self.valeur = liste
        self.dim = len(liste)
    
    def __mul__(self,objet_2):
        if isinstance(objet_2, Vector):
            if len(self.valeur) == len(objet_2.valeur):
                liste = []
                for i in range(len(self.valeur)):
                    liste.append(self.valeur[i] * objet_2.valeur[i])
                return sum(liste)
            else:
                return "Vectors need to be same size"
            
        if isinstance(objet_2, Scalar):
            liste = []
            for i in range(len(self.valeur)):
                liste.append(self.valeur[i] * objet_2.valeur)
            return Vector(liste)
        
        return "Mult not defined"
    
    def __add__(self,objet_2):
        if isinstance(objet_2, Vector):
            if len(self.valeur) == len(objet_2.valeur):
                liste = []
                for i in range(len(self.valeur)):
                    liste.append(self.valeur[i] + objet_2.valeur[i])
                return Vector(liste)
            else:
                return "Vectors need to be same size"
            
        return "Addition not defined"
    
    def __sub__(self, objet_2):
        return self + objet_2 * Scalar(-1)
    
    def __neg__(self):
        return self * Scalar(-1)
            
    @cached_property
    def norm(self):
        somme = 0
        for x in self.valeur:
            somme = somme + x**2
        return sqrt(somme)
    
    @cached_property
    def normalized(self):
        liste = []
        for x in self.valeur:
            liste.append(x/self.norm)
        return Vector(liste)
    
    def __repr__(self):
        liste = []
        for x in self.valeur:
            liste.append(float(round(x,2)))
        return str(tuple(liste))
    
    

class Vector_Set:
    '''Reçoit une liste de colonne, fait des vecteurs'''
    def __init__(self,colonne_liste):
        if all(isinstance(vecteur, Vector) for vecteur in colonne_liste):
            self.vector_liste = colonne_liste
            self.number_vectors = len(colonne_liste)
        else:
            liste = []
            for vecteur in colonne_liste:
                liste.append(Vector(vecteur))
                
            '''Une liste de objet Vector pour utiliser les methodes de cette classe'''
            self.vector_liste = liste
            self.number_vectors = len(liste)
    
    @cached_property
    def gram_schmidt(self):
        '''retourne une base orthonormé de l'espace engendré par les vecteurs du set'''
        new_set = []
        for i in range(self.number_vectors):
            current_vector = self.vector_liste[i]
            vector = self.vector_liste[i]
            for j in range(i):
                vector = vector - projection(new_set[j],current_vector)
            
            if vector.norm < 1e-12:
                new_set.append(Vector([0]*vector.dim))
            else:
                new_set.append(vector.normalized)
        
        new_set = [u for u in new_set if u.norm != 0]
    
        return Vector_Set(new_set)
    
    @cached_property
    def make_a_matrice(self):
        from Matrices import Matrice
        matrice_liste = []
        for i in range(len(self.vector_liste[0].valeur)):
            liste = []
            for j in range(self.number_vectors):
                liste.append(self.vector_liste[j].valeur[i])
            matrice_liste.append(liste)
            
        return Matrice(matrice_liste)
    
    def __repr__(self):
        ligne_string = ""
        for ligne in self.make_a_matrice.matrice_liste:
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
        return "projection not defined (vectors needed)"
    
    if a.norm == 0:
        return Vector([0]*a.dim)
    
    else:
        return a * Scalar((a*b)/(a*a))