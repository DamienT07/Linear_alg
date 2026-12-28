'''Scalars'''

class Scalar:
    def __init__(self,valeur):
        if isinstance(valeur, float) or isinstance(valeur, int):
            self.valeur = valeur
        else:
            raise TypeError("A scalar must be an int or float")
    
    def __mul__(self, objet_2):
        from Matrices import Matrice
        from Vectors import Vector
        '''On check la nature de l'objet deux et après on flip et ça vient chercher le mult des autres classes'''
        if isinstance(objet_2, Matrice):
            return objet_2 * self
        
        if isinstance(objet_2, Vector):
            return objet_2 * self
        
        raise TypeError("Multiplication not defined for these objects")
