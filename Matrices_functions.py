from math import cos, sin
'''
Les fonctions prennent des listes régulières en arguments, et retournes des listes régulières
Mettre "func" quand c'est une function
ces fonctions sont utilisées par la méthodes et attribues des matrices, sans plus
on réserve tout operation directe pour la classe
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
