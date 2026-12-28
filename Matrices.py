'''Matrices'''
from functools import cached_property
from math import atan, pi, cos, sin

from Scalars import Scalar
from Matrices_functions import (
    identity_maker_func,
    transpose_func,
    rotation_column_func,
    rotation_row_func,
    row_combination_func,
    row_switch_func
)
#not in use: from Matrices_functions import determinant_func, cof_func, matrice_cof_func, inverse_func

class Matrice:
    def __new__(cls, liste): #avant init, on vérifie comment la matrice doit être initialiser
        if cls is Matrice and liste and len(liste) == len(liste[0]): 
            return super().__new__(Matrice_Carre)
        
        return super().__new__(cls)
    
    def __init__(self,liste):
        self.lines_list = liste
        self.nb_lines = len(liste)
        self.nb_columns = len(liste[0])
        self.dim = (self.nb_lines, self.nb_columns)
    
    def column(self,j):
        liste = []
        for i in range(self.nb_lines):
            liste.append(self.lines_list[i][j])
        return liste
    
    @cached_property
    def columns_list(self):
        '''Retourne un liste de colonne a la place de une liste de lignes tel que une matrice est défénie dans le programme'''
        return self.trans.lines_list
        
    def __add__(self,matrice2):
        if isinstance(matrice2, Matrice):
            if self.dim == matrice2.dim:
                matrice_add = []
                for i in range(self.nb_lines):
                    ligne_add = []
                    for j in range(self.nb_columns):
                        ligne_add.append(self.lines_list[i][j] + matrice2.lines_list[i][j]) #add chaque entrer
                    matrice_add.append(ligne_add)
                return Matrice(matrice_add)
            
            else:
                raise ValueError("Matrices need to have the same size.")
        else:
            raise TypeError("Addition not defined for these objects")
    
    def __sub__(self, matrice2):
        return self + matrice2 * Scalar(-1)
    
    def __neg__(self):
        return self * Scalar(-1)
    
    def __mul__(self,objet_2):
        if isinstance(objet_2, Scalar):
            matrice_add = []
            
            for i in range(self.nb_lines):
                ligne_temp = []
                for j in range(self.nb_columns):
                    ligne_temp.append(self.lines_list[i][j] * objet_2.valeur)
                matrice_add.append(ligne_temp)
                
            return Matrice(matrice_add)
        
        if isinstance(objet_2, Matrice):
            if self.nb_columns == objet_2.nb_lines:
                #multiplication a la cegep
                matrice_mult = []
                
                for i in range(self.nb_lines):
                    ligne_temp = []
                    for j in range(objet_2.nb_columns):
                        total = 0
                        for k in range(self.nb_columns):
                            #longueur commune k, pour une entrée on parcours les entrées de la ligne de l'objet de gauche et colonne de objet de droite
                            total = total + (self.lines_list[i][k] * objet_2.lines_list[k][j])
                        ligne_temp.append(total)
                    matrice_mult.append(ligne_temp)
            
                return Matrice(matrice_mult)
            
            else:
                raise ValueError("Matrices need to have compatible dimension.")
        else:
            raise TypeError("Multiplication not defined for these objects")
    
    def __pow__(self,n):
        raise TypeError("Powers not defined for this object")
    
    #pas d'inverse ni de determinant pour une matrice en général
    @cached_property
    def det(self):
        raise ValueError("Determinant not defined for rectangular matrices")
    
    @cached_property
    def inv(self):
        raise ValueError("inverse not defined for rectangular matrices")
    
    @cached_property
    def eigenvalues(self):
        raise ValueError("Eigenvalues not defined for rectangular matrices")
    
    @cached_property
    def trans(self):
        resultat = Matrice(transpose_func(self.lines_list))
        resultat.trans = self
        return resultat
    
    def __repr__(self):
        ligne_string = ""
        for ligne in self.lines_list:
            ligne_string = ligne_string + "("
            for element in ligne:
                ligne_string = ligne_string + f"{element:8.2f}"
            ligne_string = ligne_string + ") \n"
        return ligne_string
    
class Matrice_Carre(Matrice):
    def __init__(self,liste):
        self.lines_list = liste
        self.nb_lines = len(liste)
        self.nb_columns = self.nb_lines
        self.dim = (self.nb_lines, self.nb_columns)
    
    @cached_property
    def det(self):
        if self.is_triangular:
            product = 1
            for i in range(self.nb_lines):
                product = product * self.lines_list[i][i]
            return product
    #on appelle la fonction qui prend la liste caracteristique de la matrice
        '''return determinant_func(self.lines_list) #Ancien truc si jamais'''
        return self.U.det * (-1)**self.PLU[0]
    
    @cached_property
    def is_invertible(self):
        if abs(self.det) < 1e-14:
            return False
        else:
            return True
    
    @cached_property
    def is_triangular(self):
        for i in range(self.nb_lines):
            if all(x == 0 for x in self.lines_list[i][(i+1):]):
                upper_triangulaire = True
            else:
                upper_triangulaire = False
                break
            
        if not upper_triangulaire:
            for i in range(self.nb_lines):
                if all(x == 0 for x in self.lines_list[i][:i]):
                    lower_triangulaire = True
                else:
                    lower_triangulaire = False
                    break
        
        if upper_triangulaire or lower_triangulaire:
            return True
        else:
            return False
    
    @cached_property
    def is_symmetric(self):
        for i in range(self.nb_lines):
            colonne = []
            for j in range(self.nb_lines):
                colonne.append(self.lines_list[j][i])

            if self.lines_list[i] != colonne:
                return False
        
        return True
    
    def __pow__(self,n):
        matrice_pow = Matrice(identity_maker_func(self.nb_lines))
        if n > 0:
            for i in range(n):
                matrice_pow = matrice_pow*self
            return matrice_pow
        
        elif n == 0:
            return matrice_pow
        
        else:
            if self.is_invertible:
                return (self.inv)**(-n) #c'est juste (A-1)^n
            else:
                raise ValueError("inverse not defined")
            
    '''
    Factorisation LU, on fait un attribue L et U. Le U devient simplement le row reduction. P est orthogonal et la matrice de permulation. souvant P = I
    Pour l'instant, juste definie pour matrice carrée...
    '''
    @cached_property
    def PLU(self):
        permutation_number = 0
        P = identity_maker_func(self.nb_lines) #matrice de permutation
        L = identity_maker_func(self.nb_lines)
        U = [ligne[:] for ligne in self.lines_list] #on fait une copie car le row reduction modifie directement la liste donner.
        for i in range(len(U)):
            biggest_pivot = abs(U[i][i])
            for j in range(i+1,len(U)):
                if abs(U[j][i]) > biggest_pivot:
                    biggest_pivot = abs(U[j][i])
                    biggest_pivot_position = j
            
            if biggest_pivot == 0:
                continue
            
            if abs(U[i][i]) == biggest_pivot:
                for j in range(i+1,len(U)):
                    k = -(U[j][i]/U[i][i]) #U[i][i] on a la colonne i car le pivot est a la même colonne que ligne
                    row_combination_func(U,j,i,k)
                    U[j][i] = 0 #on force 0 pour éviter les erreurs d'arondissement
                    L[j][i] = -k #on met l'inverse de l'operation sur L
            else:
                row_switch_func(U,i,biggest_pivot_position)
                row_switch_func(P,i,biggest_pivot_position) #on ajuste la matrice de permuation
                L[i][:i], L[biggest_pivot_position][:i] = L[biggest_pivot_position][:i], L[i][:i]
                permutation_number = permutation_number + 1
            
                for j in range(i+1,len(U)):
                    k = -(U[j][i]/U[i][i]) #U[i][i] on a la colonne i car le pivot est a la même colonne que ligne
                    row_combination_func(U,j,i,k)
                    U[j][i] = 0
                    L[j][i] = -k
                #si rien se passe la colonne n'a pas de pivots et le determinant est nul
        return (permutation_number,Matrice(U), Matrice(L), Matrice(P))
        
    @cached_property
    def U(self):
        U = self.PLU[1]
        return U
    
    @cached_property
    def L(self):
        L = self.PLU[2]
        return L
        
    @cached_property
    def P(self):
        P = self.PLU[3]
        P.inv = P.trans
        return P
    
    @cached_property
    def inv(self):
        ''' Ancien prog avec matrice matrice adjointe
        inv_A = inverse_func(self.lines_list,self.det)
        if not self.is_invertible:
            return None
        else:
            resultat = Matrice_Carre(inv_A)
            resultat.inv = self
            resultat.det = 1/self.det
            return resultat
        '''
        if self.is_invertible:
            U_inv = [[] for x in range(self.nb_lines)]
            L_inv = [[] for x in range(self.nb_lines)]
            for i in range(self.nb_lines): #position of the 1
                for j in range(self.nb_lines-1,-1,-1):
                    if j > i:
                        U_inv[j].append(0)
                    else:
                        if j == i:
                            z = 1 #il a un 1 a la position i dans la matrice identiter
                        else:
                            z = 0                         
                        for k in range(j+1,self.nb_lines):
                            z = z - self.U.lines_list[j][k] * U_inv[k][i] #previous computed variable                    
                        z = z/self.U.lines_list[j][j]
                        U_inv[j].append(z)
                    
                    l = (self.nb_lines-1) - j  
                    if l < i:
                        L_inv[l].append(0)
                    else:
                        if l == i:
                            x = 1 #il a un 1 a la position i dans la matrice identiter
                        else:
                            x = 0
                        for k in range(l):
                            x = x - self.L.lines_list[l][k] * L_inv[k][i] #previous computed variable                    
                        L_inv[l].append(x)
                        
            U_inv = Matrice(U_inv)
            L_inv = Matrice(L_inv)
            A_inv = U_inv * L_inv * self.P
            return A_inv
        
        else:
            raise ValueError("inverse not defined")

    @cached_property
    def diagonalize(self):
        n = self.nb_lines
        if self.is_symmetric:
            B = Matrice([ligne[:] for ligne in self.lines_list])
            P = Matrice(identity_maker_func(n))
            rotation_performed = True
            while rotation_performed:
                rotation_performed = False
                for i in range(n-1):
                    for j in range(i+1,n):
                        if abs(B.lines_list[i][j]) > 1e-12:
                            a = B.lines_list[i][i]
                            b = B.lines_list[i][j]
                            d = B.lines_list[j][j]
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
                            rotation_column_func(B.lines_list,i,j,cos(theta),sin(theta))
                            #pour R.trans * B:
                            rotation_row_func(B.lines_list,i,j,cos(theta),sin(theta))
                            
                            #pour P
                            rotation_column_func(P.lines_list,i,j,cos(theta),sin(theta))
                        
                            rotation_performed = True
            
            D = B
            return (D,P) #diagonal and eigen basis
        else:
            raise NotImplementedError("Matrice might not be diagonalizable")
        
    @cached_property
    def eigenvalues(self):
        if self.is_symmetric:
            values = []
            for i in range(self.nb_lines):
                values.append(self.diagonalize[0].lines_list[i][i])
            return values
        else:
            raise NotImplementedError("Eigenvalues not implemented yet")
