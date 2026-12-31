'''Matrices'''
from functools import cached_property
from math import atan, pi, cos, sin
from cmath import sqrt, isclose

from Vectors import Vector_Set, Vector
from Matrices_functions import (
    identity_maker_func,
    transpose_func,
    rotation_column_func,
    rotation_row_func,
    row_combination_func,
    row_mult_factork_func,
    row_switch_func
)
#not in use: from Matrices_functions import determinant_func, cof_func, matrice_cof_func, inverse_func

class Matrice:
    def __new__(cls, liste): #avant init, on vérifie comment la matrice doit être initialiser
        if cls is Matrice and liste and len(liste) == len(liste[0]): 
            return super().__new__(Matrice_Carre)
        
        return super().__new__(cls)
    
    def __init__(self,liste):
        self.tolerence = None
        self.rows = liste
        self.nb_rows = len(liste)
        self.nb_columns = len(liste[0])
        self.dim = (self.nb_rows, self.nb_columns)
    
    def column(self,j):
        liste = []
        for i in range(self.nb_rows):
            liste.append(self.rows[i][j])
        return liste
    
    @cached_property
    def columns(self):
        '''Retourne un liste de colonne a la place de une liste de lignes tel que une matrice est défénie dans le programme'''
        return self.trans.rows
        
    def __add__(self,matrice2):
        if isinstance(matrice2, Matrice):
            if self.dim == matrice2.dim:
                matrice_add = []
                for i in range(self.nb_rows):
                    ligne_add = []
                    for j in range(self.nb_columns):
                        ligne_add.append(self.rows[i][j] + matrice2.rows[i][j]) #add chaque entrer
                    matrice_add.append(ligne_add)
                return Matrice(matrice_add)
            
            else:
                raise ValueError("Matrices need to have the same size.")
        else:
            raise TypeError("Addition not defined for these objects")
    
    def __sub__(self, matrice2):
        return self + matrice2 * (-1)
    
    def __neg__(self):
        return self * (-1)
    
    def __mul__(self,objet_2):
        if isinstance(objet_2, float) or isinstance(objet_2, int) or isinstance(objet_2, complex):
            matrice_add = []
            
            for i in range(self.nb_rows):
                ligne_temp = []
                for j in range(self.nb_columns):
                    ligne_temp.append(self.rows[i][j] * objet_2)
                matrice_add.append(ligne_temp)
                
            return Matrice(matrice_add)
        
        if isinstance(objet_2, Matrice):
            if self.nb_columns == objet_2.nb_rows:
                #multiplication a la cegep
                matrice_mult = []
                
                for i in range(self.nb_rows):
                    ligne_temp = []
                    for j in range(objet_2.nb_columns):
                        total = 0
                        for k in range(self.nb_columns):
                            #longueur commune k, pour une entrée on parcours les entrées de la ligne de l'objet de gauche et colonne de objet de droite
                            total = total + (self.rows[i][k] * objet_2.rows[k][j])
                        ligne_temp.append(total)
                    matrice_mult.append(ligne_temp)
            
                return Matrice(matrice_mult)
            
            else:
                raise ValueError("Matrices need to have compatible dimension.")
        else:
            raise TypeError("Multiplication not defined for these objects")
    
    def __rmul__(self,objet_2):
        return self * objet_2
    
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
    def is_invertible(self):
        return False
    
    @cached_property
    def is_triangular(self):
        return False
    
    @cached_property
    def is_symmetric(self):
        return False
    
    @cached_property
    def PLU(self):
        permutation_number = 0
        P = identity_maker_func(self.nb_rows) #matrice de permutation
        L = identity_maker_func(self.nb_rows)
        U = [ligne[:] for ligne in self.rows] #on fait une copie car le row reduction modifie directement la liste donner.
        i = 0 #ligne courrante
        for t in range(self.nb_columns):
            if i == self.nb_rows: #si cette condition est vrai, on n'a tout nos pivot.
                break
            
            biggest_possible_pivot = abs(U[i][t])
            for j in range(i+1,self.nb_rows):
                if abs(U[j][t]) > biggest_possible_pivot:
                    biggest_possible_pivot = abs(U[j][t])
                    biggest_possible_pivot_position = j
            
            if self.tolerence is None:
                scale = max(abs(row[t]) for row in self.rows)
                threshold = 1e-12 * scale
            else:
                threshold = self.tolerence


            if biggest_possible_pivot > threshold:
                if abs(U[i][t]) == biggest_possible_pivot:
                    for j in range(i+1,self.nb_rows):
                        k = -(U[j][t]/U[i][t])
                        row_combination_func(U,j,i,k)
                        U[j][t] = 0 #on force 0 pour éviter les erreurs d'arondissement
                        L[j][i] = -k #on met l'inverse de l'operation sur L
                else:
                    row_switch_func(U,i,biggest_possible_pivot_position)
                    row_switch_func(P,i,biggest_possible_pivot_position) #on ajuste la matrice de permuation
                    L[i][:i], L[biggest_possible_pivot_position][:i] = L[biggest_possible_pivot_position][:i], L[i][:i]
                    permutation_number = permutation_number + 1
                
                    for j in range(i+1,self.nb_rows):
                        k = -(U[j][t]/U[i][t]) 
                        row_combination_func(U,j,i,k)
                        U[j][t] = 0
                        L[j][i] = -k
                i = i + 1
            else:
                for j in range(i, self.nb_rows):
                    U[j][t] = 0 #puisque on les considère tous nul, might as well les wipe
     
        return (permutation_number,Matrice(U), Matrice(L), Matrice(P), i)
    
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
    def rank(self):
        return self.PLU[4]
    
    @cached_property
    def nullity(self):
        return self.nb_columns - self.PLU[4]
    
    @cached_property
    def REF(self):
        return self.U
    
    @cached_property
    def calc_RREF(self):
        tolerence = 1e-12
        pivots = [] #r(ow,column) of pivot for each column that has said pivot
        if self.is_invertible:
            return (Matrice(identity_maker_func(self.nb_rows)),list(range(self.nb_rows)))
        else:
            A = [ligne[:] for ligne in self.REF.rows]
            i = 0
            for j in range(self.nb_columns):
                if i == self.nb_rows: #si cette condition est vrai, on n'a tout nos pivot.
                    break
                if A[i][j] != 0: #it should be exactly 0 since we corrected it in the LU factorisation
                    row_mult_factork_func(A, i, 1/A[i][j])
                    
                    for k in range(i):
                        row_combination_func(A,k,i,-A[k][j])
                    
                    pivots.append(j)
                    i = i + 1
        return (Matrice(A),pivots)
    
    @cached_property
    def RREF(self):
        return self.calc_RREF[0]
    
    @cached_property
    def kernel(self):
        pivots = self.calc_RREF[1]
        liste_temp = [i for i in range(self.nb_columns)]
        not_pivot = [x for x in liste_temp if x not in set(pivots)]
        A = [ligne[:] for ligne in self.RREF.rows]
        ker_dim = self.nb_columns - len(pivots)
        kernel = []
        
        if ker_dim == 0:
            return Vector_Set([])
        
        else:
            for j in range(len(not_pivot)):
                liste_vecteur = self.RREF.column(not_pivot[j])[:len(pivots)]
                free_var_column = []
                for x in liste_vecteur:
                    if x != 0:
                        free_var_column.append(-x)
                    else:
                        free_var_column.append(x)
                
                for k in range(len(not_pivot)):
                    if k == j:
                        free_var_column.insert(not_pivot[k],1)
                    else:
                        free_var_column.insert(not_pivot[k],0)
               
                
                kernel.append(free_var_column)
            
            kernel.reverse()
            return Vector_Set(kernel)
        
    
    '''QR factorisation'''
    @cached_property
    def Q(self):
        V = Vector_Set(self.columns)
        return V.patched_orthonormal.make_a_matrice
    
    @cached_property
    def R(self):
        return self.Q.trans*self
    
    @cached_property
    def trans(self):
        resultat = Matrice(transpose_func(self.rows))
        resultat.trans = self
        return resultat
    
    def __repr__(self):
        ligne_string = ""
        for ligne in self.rows:
            ligne_string = ligne_string + "("
            for element in ligne:
                ligne_string = ligne_string + f"{element:8.2f}"
            ligne_string = ligne_string + ") \n"
        return ligne_string
    
class Matrice_Carre(Matrice):
    @cached_property
    def det(self):
        if self.is_triangular:
            product = 1
            for i in range(self.nb_rows):
                product = product * self.rows[i][i]
            return product
    #on appelle la fonction qui prend la liste caracteristique de la matrice
        '''return determinant_func(self.rows) #Ancien truc si jamais'''
        return self.U.det * (-1)**self.PLU[0]
    
    @cached_property
    def is_invertible(self):
        if self.rank == self.nb_columns:
            return True
        else:
            return False
    
    @cached_property
    def is_triangular(self):
        for i in range(self.nb_rows):
            if all(x == 0 for x in self.rows[i][(i+1):]):
                upper_triangulaire = True
            else:
                upper_triangulaire = False
                break
            
        if not upper_triangulaire:
            for i in range(self.nb_rows):
                if all(x == 0 for x in self.rows[i][:i]):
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
        for i in range(self.nb_rows):
            colonne = []
            for j in range(self.nb_rows):
                colonne.append(self.rows[j][i])

            if self.rows[i] != colonne:
                return False
        
        return True
    
    def __pow__(self,n):
        matrice_pow = Matrice(identity_maker_func(self.nb_rows))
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
        
        
    @cached_property
    def inv(self):
        ''' Ancien prog avec matrice matrice adjointe
        inv_A = inverse_func(self.rows,self.det)
        if not self.is_invertible:
            return None
        else:
            resultat = Matrice_Carre(inv_A)
            resultat.inv = self
            resultat.det = 1/self.det
            return resultat
        '''
        if self.is_invertible:
            U_inv = [[] for x in range(self.nb_rows)]
            L_inv = [[] for x in range(self.nb_rows)]
            for i in range(self.nb_rows): #position of the 1
                for j in range(self.nb_rows-1,-1,-1):
                    if j > i:
                        U_inv[j].append(0)
                    else:
                        if j == i:
                            z = 1 #il a un 1 a la position i dans la matrice identiter
                        else:
                            z = 0                         
                        for k in range(j+1,self.nb_rows):
                            z = z - self.U.rows[j][k] * U_inv[k][i] #previous computed variable                    
                        z = z/self.U.rows[j][j]
                        U_inv[j].append(z)
                    
                    l = (self.nb_rows-1) - j  
                    if l < i:
                        L_inv[l].append(0)
                    else:
                        if l == i:
                            x = 1 #il a un 1 a la position i dans la matrice identiter
                        else:
                            x = 0
                        for k in range(l):
                            x = x - self.L.rows[l][k] * L_inv[k][i] #previous computed variable                    
                        L_inv[l].append(x)
                        
            U_inv = Matrice(U_inv)
            L_inv = Matrice(L_inv)
            A_inv = U_inv * L_inv * self.P
            return A_inv
        
        else:
            raise ValueError("inverse not defined")

    
    @cached_property
    def is_schur(self):
        if self.dim == (1,1):
            return True
        schur = False
        last_sub_triangle_not_zero = False
        bad_col = False
        j = 0
        for col in self.columns:
            scale = max(abs(row[j]) for row in self.rows)

            for i in range(j+2,self.nb_rows): #schur accept pas uniquement une matrice triangulaires
                if abs(col[i]) > 1e-12*scale:
                    bad_col = True
                    break
                
            if bad_col:
                break
                    
            if abs(col[j+1]) > 1e-12*scale:
                if not last_sub_triangle_not_zero:
                    last_sub_triangle_not_zero = True
                    a = self.rows[j][j]
                    b = self.rows[j][j+1]
                    c = self.rows[j+1][j]
                    d = self.rows[j+1][j+1]
                    if ((a-d)**2 + 4*b*c) >= 0:
                        '''real eigen values'''
                        break
                else:
                    break
                
            else:
                last_sub_triangle_not_zero = False
            
            if j == (self.nb_columns - 2):
                schur = True
                break
   
            j = j + 1
            
        return schur
    
    @cached_property
    def schur(self):        
        Ak = self
        I = Matrice(identity_maker_func(self.nb_rows))
        iterations = 0
        max_iterations = max(2000, 200 * self.nb_rows)
        while not Ak.is_schur and iterations < max_iterations:
            iterations = iterations + 1
            
            shift = Ak.rows[-1][-1]
            Ak = Ak - (shift * I)
            Ak = Ak.R * Ak.Q + shift * I
            
        
        if iterations >= max_iterations:
            raise RuntimeError(f"QR algorithm failed to converge after {iterations} iterations.")
            
        return Ak
    
    @cached_property
    def deflation(self):
        '''retourne une defalted matrice si une valeur propre est isoler'''
        deflated = [ligne[:] for ligne in self.rows]
        eigenvalues = []
        deflation = False
        
        scale1 = max(abs(col[-1]) for col in self.columns)
        scale2 = max(abs(col[-2]) for col in self.columns)
        
        single_eigen_value = all(abs(self.rows[-1][j]) <= 1e-12*scale1 for j in range(self.nb_columns - 1))
        
        double_eigen_value_row1 = all(abs(self.rows[-1][j]) <= 1e-12*scale1 for j in range(self.nb_columns - 2))
        double_eigen_value_row2 = all(abs(self.rows[-2][j]) <= 1e-12*scale2 for j in range(self.nb_columns - 2))
        
        double_eigen_value = double_eigen_value_row1 and double_eigen_value_row2
        
        a = self.rows[-2][-2]
        b = self.rows[-2][-1]
        c = self.rows[-1][-2]
        d = self.rows[-1][-1]
        
        if single_eigen_value:
            deflation = True
            
            eigenvalues.append(deflated[-1][-1])
            for i in range(self.nb_rows):
                deflated[i].pop(-1)
            deflated.pop(-1)
        
        
        elif ((a-d)**2 + 4*b*c) < 0 and double_eigen_value:
            deflation = True

            A = Matrice([[a,b],[c,d]])
            for x in A.eigenvalues:
                eigenvalues.append(x)
            for i in range(self.nb_rows):
                deflated[i].pop(-1)
                deflated[i].pop(-1)
            deflated.pop(-1)
            deflated.pop(-1)
        
        return (Matrice(deflated),eigenvalues, deflation)
    
    @cached_property
    def jacobi(self):
        scale = max(abs(y) for row in self.rows for y in row)
        n = self.nb_rows
        if self.is_symmetric:
            B = Matrice([ligne[:] for ligne in self.rows])
            P = Matrice(identity_maker_func(n))
            rotation_performed = True
            while rotation_performed:
                rotation_performed = False
                for i in range(n-1):
                    for j in range(i+1,n):
                        if abs(B.rows[i][j]) > 1e-12*scale:
                            a = B.rows[i][i]
                            b = B.rows[i][j]
                            d = B.rows[j][j]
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
                            rotation_column_func(B.rows,i,j,cos(theta),sin(theta))
                            #pour R.trans * B:
                            rotation_row_func(B.rows,i,j,cos(theta),sin(theta))
                            
                            #pour P
                            rotation_column_func(P.rows,i,j,cos(theta),sin(theta))
                        
                            rotation_performed = True
            
            D = B
            return (D,P) #diagonal and eigen basis
        else:
            raise TypeError("Jacobi algorithm does not work on this matrix")
        
            
    @cached_property
    def eigenvalues(self):
        eigenvalues = []
        if self.dim == (2,2):
            a = self.rows[0][0]
            b = self.rows[0][1]
            c = self.rows[1][0]
            d = self.rows[1][1]
            delta = (a-d)**2 + 4*b*c

            lambda1 = (a+d + sqrt(delta))/2
            lambda2 = (a+d - sqrt(delta))/2
            eigenvalues.append(lambda1)
            eigenvalues.append(lambda2)
            
        elif self.is_symmetric:
            for i in range(self.nb_rows):
                eigenvalues.append(self.diagonalize[0].rows[i][i])
        
        else:
            Ak = self
            iterations = 0
            max_interations = 500
            while Ak.dim != (1,1) and Ak.dim != (2,2) and iterations < max_interations:
                iterations = iterations + 1
                
                I = Matrice(identity_maker_func(Ak.nb_rows))
                shift = Ak.rows[-1][-1]
                Ak = Ak - (shift * I)
                Ak = Ak.R * Ak.Q + shift * I
                
                for x in Ak.deflation[1]:
                    eigenvalues.append(x)
                    
                if Ak.deflation[2]:
                    iterations = 0
                    
                Ak = Ak.deflation[0]
            
            
            if Ak.dim == (1,1):
                eigenvalues.append(Ak.rows[0][0])
                
            elif Ak.dim == (2,2):
                eigenvalues.extend(Ak.eigenvalues)
            
            elif iterations >= max_interations:
                raise RuntimeError(f"QR algorithm failed to converge after {iterations} iterations without deflation.")
            
        '''tolerence'''
        tol = 1e-8
        scale = max(abs(y) for row in self.rows for y in row)
        for i in range(len(eigenvalues)):
            x = eigenvalues[i]
            for j in range(i+1,len(eigenvalues)):
                y = eigenvalues[j]
                if isclose(x, y, rel_tol=tol, abs_tol=tol*scale):
                    eigenvalues[j] = eigenvalues[i]
                        
        return eigenvalues
    
    @cached_property
    def eigenspaces(self):
        scale = max(abs(y) for row in self.rows for y in row)
        tolerence = 1e-8
        eigenspaces = []
        checked_values = []
        I = Matrice(identity_maker_func(self.nb_rows))
        for x in self.eigenvalues:
            if x not in checked_values:
                A = self-(x*I)
                A.tolerence = tolerence * scale
                lamda_basis = (x, A.kernel)
                eigenspaces.append(lamda_basis)
                    
            checked_values.append(x)
        
        return eigenspaces

            
    @cached_property
    def diagonalize(self):
        if self.is_symmetric:
            return self.jacobi
        else:
            raise NotImplementedError("Matrice might not be diagonalizable")
            
