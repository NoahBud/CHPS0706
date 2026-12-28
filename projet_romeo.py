# Projet CHPS0706 : refroidissement de l'eau entre la clim et ROMEO
# python3 projet_romeo.py
# (le maillage disque.msh doit etre dans le meme dossier, il est créé par disque.ffem)
#
# D'où ça vient : "notes" = notes du projet données par le prof, sinon CM / TD / TP du cours.
# La base du code est mon solveur du TP2 (validation_pen.py).

import math
import numpy as np


# paramètres du sujet

# paramètres fixés (notes p.5)
c_eau = 4.2e6   # capacité calorifique de l'eau
K_eau = 0.6     # conductivité thermique de l'eau (W/m/K)
f = 0.0         # source de chaleur (il n'y en a pas dans l'eau)
R = 0.05        # rayon de la section (m)
L = 50.0        # distance clim -> ROMEO (m)
uE = 40.0       # température extérieure (°C)
n = 10          # nombre de pas de temps
objectif = 20.0 # température moyenne à ne pas dépasser à l'arrivée (°C) (notes p.1)

# paramètres de réglage (notes p.6)
V = 0.5/3.6         # vitesse du flot : 0.5 km/h en m/s
alpha = 26/0.002    # inox : conductivité / épaisseur
uc = 15.0           # température de sortie de clim (°C)

# T et Delta dépendent de V, ils sont donc calculés dans la fonction simulation


# lecture du maillage

def lit_fichier_msh(fichier_msh):
    # D'où : TP1 exo 1 (format .msh : CM chap. 1)
    # Sert à : récupérer les noeuds, les triangles et les aretes de bord du maillage
    # 1ere ligne nbn nbe nba, puis les noeuds, les triangles, les aretes de bord
    with open(fichier_msh, "r") as mesh:
        nbn, nbe, nba = [int(v) for v in mesh.readline().split()]
        coord, refn = [], []
        for _ in range(nbn):
            xs, ys, r = mesh.readline().split()
            coord.append((float(xs), float(ys)))
            refn.append(int(r))
        tri, reft = [], []
        for _ in range(nbe):
            n1, n2, n3, r = [int(v) for v in mesh.readline().split()]
            tri.append((n1, n2, n3))  # attention numéros à partir de 1
            reft.append(r)
        ar, refa = [], []
        for _ in range(nba):
            n1, n2, r = [int(v) for v in mesh.readline().split()]
            ar.append((n1, n2))
            refa.append(r)
    return nbn, nbe, nba, coord, tri, ar, refn, reft, refa


def pas_et_qualite_maillage(coord, tri):
    # D'où : TP1 exo 3 (formules : TD1 exo 1)
    # Sert à : vérifier que le maillage est correct (pas h et qualité Q, Q = 1 si équilatéral)
    pas_locaux, qualites_locales = [], []
    for (n1, n2, n3) in tri:
        n1, n2, n3 = n1 - 1, n2 - 1, n3 - 1
        (x1, y1), (x2, y2), (x3, y3) = coord[n1], coord[n2], coord[n3]
        L1 = math.sqrt((x2 - x1)**2 + (y2 - y1)**2)
        L2 = math.sqrt((x3 - x1)**2 + (y3 - y1)**2)
        L3 = math.sqrt((x3 - x2)**2 + (y3 - y2)**2)
        h_t = max(L1, L2, L3)
        d_t = (L1 + L2 + L3) / 2   # demi-périmètre
        mes_t = abs((x2 - x1)*(y3 - y1) - (y2 - y1)*(x3 - x1)) / 2
        r_t = mes_t / d_t  # rayon cercle inscrit
        q_t = (math.sqrt(3) / 6) * (h_t / r_t)
        pas_locaux.append(h_t)
        qualites_locales.append(q_t)
    return max(pas_locaux), max(qualites_locales)


# coefficients élémentaires
# D'où : TD3 (démonstrations) et TP2 (code). Rôle de chaque terme : CM chap. 3, "Termes matriciels"
# xl, yl = coords des 3 sommets d'un triangle
# xa, ya = coords des 2 extrémités d'une arete de bord

def aire(xl, yl):
    # D'où : TD1 exo 1 question 1
    # Sert à : mes(T), utilisée dans tous les coefficients d'un triangle
    return abs((xl[1] - xl[0])*(yl[2] - yl[0]) - (yl[1] - yl[0])*(xl[2] - xl[0])) / 2

def longueur(xa, ya):
    # Sert à : mes(A), utilisée dans tous les coefficients d'une arete
    return math.sqrt((xa[1] - xa[0])**2 + (ya[1] - ya[0])**2)

def coeffelem_P1_rigid(xl, yl):
    # matrice 3x3 kl : intégrale de K * grad(psi_j).grad(psi_i) sur le triangle
    # D'où : TD3 exo 2, codé au TP2 (ici kappa = K_eau constant)
    # Sert à : la diffusion de la chaleur dans l'eau, terme -div(K grad u)
    x1, x2, x3 = xl
    y1, y2, y3 = yl
    c = K_eau / (4*aire(xl, yl))
    kl = np.zeros((3, 3))
    kl[0, 0] = c*((x2 - x3)**2 + (y2 - y3)**2)
    kl[1, 1] = c*((x3 - x1)**2 + (y3 - y1)**2)
    kl[2, 2] = c*((x1 - x2)**2 + (y1 - y2)**2)
    kl[0, 1] = c*(-(x1 - x3)*(x2 - x3) - (y1 - y3)*(y2 - y3))
    kl[0, 2] = c*(-(x3 - x2)*(x1 - x2) - (y3 - y2)*(y1 - y2))
    kl[1, 2] = c*(-(x2 - x1)*(x3 - x1) - (y2 - y1)*(y3 - y1))
    kl[1, 0], kl[2, 0], kl[2, 1] = kl[0, 1], kl[0, 2], kl[1, 2]    # symétrique
    return kl

def coeffelem_P1_masse(xl, yl):
    # matrice 3x3 ml : intégrale de psi_j * psi_i sur le triangle
    # D'où : TD3 exo 1 (calcul exact)
    # Sert à : l'évolution en temps, terme c * du/dt (nouveau par rapport au TP2 qui était stationnaire)
    # Pourquoi la masse exacte : c'est la définition de M dans les notes p.4. Au TP2 j'avais la masse
    # condensée (TD3 exo 6), qui est une approximation de celle-ci par quadrature aux sommets.
    return aire(xl, yl)/12 * np.array([[2., 1., 1.], [1., 2., 1.], [1., 1., 2.]])

def coeffelem_P1_source(xl, yl):
    # vecteur 3 fl : intégrale de f * psi_i sur le triangle
    # D'où : TD3 exo 3 (point milieu), codé au TP2
    # Sert à : la source de chaleur f. Ici f = 0 donc fl = 0, on le garde pour suivre les notes
    return aire(xl, yl)/3 * f * np.ones(3)

def coeffelem_P1_poids(xa, ya, alpha):
    # matrice 2x2 pa : intégrale de alpha * psi_j * psi_i sur l'arete
    # D'où : TD3 exo 4 question 1 (calcul exact), codé au TP2
    # Sert à : la condition de Fourier-Robin, partie alpha*u (inconnue donc dans la matrice)
    return longueur(xa, ya)/6 * alpha * np.array([[2., 1.], [1., 2.]])

def coeffelem_P1_transf(xa, ya, alpha):
    # vecteur 2 ea : intégrale de alpha * uE * psi_i sur l'arete
    # D'où : TD3 exo 5 question 2, codé au TP2 (exact ici car alpha et uE sont constants, question 3)
    # Sert à : la condition de Fourier-Robin, partie alpha*uE (connue donc au second membre)
    return longueur(xa, ya)/2 * alpha * uE * np.ones(2)


# assemblage

def assemblage_EF_P1(nbn, nbe, nba, coord, tri, ar, refa, alpha):
    # D'où : algorithme du CM chap. 3 ("Algorithme d'Assemblage"), codé au TP2
    # Nouveau : la matrice de masse M, assemblée comme la rigidité (TD3 exo 6 question 1)
    # Sert à : construire A, M et F une fois pour toutes, avant la boucle en temps (remarque des notes p.5)

    # etape 1 : tout à zéro
    A = np.zeros((nbn, nbn))
    M = np.zeros((nbn, nbn))
    F = np.zeros(nbn)

    # etape 2 : boucle sur les triangles
    for l in range(nbe):
        I = [k - 1 for k in tri[l]]  # numéros des 3 sommets, on pense à l'indexation depuis 0 de python
        xl = [coord[i][0] for i in I]
        yl = [coord[i][1] for i in I]
        kl = coeffelem_P1_rigid(xl, yl)
        ml = coeffelem_P1_masse(xl, yl)
        fl = coeffelem_P1_source(xl, yl)
        for i in range(3):
            F[I[i]] += fl[i]
            for j in range(3):
                A[I[i], I[j]] += kl[i, j]  # += car un noeud appartient à plusieurs triangles
                M[I[i], I[j]] += ml[i, j]

    # etape 3 : boucle sur les aretes du bord de Fourier-Robin (ref 1)
    for a in range(nba):
        if refa[a] != 1:
            continue
        I = [k - 1 for k in ar[a]]  # numéros des 2 noeuds de l'arete
        xa = [coord[i][0] for i in I]
        ya = [coord[i][1] for i in I]
        pa = coeffelem_P1_poids(xa, ya, alpha)
        ea = coeffelem_P1_transf(xa, ya, alpha)
        for i in range(2):
            F[I[i]] += ea[i]
            for j in range(2):
                A[I[i], I[j]] += pa[i, j]
    return A, M, F


# calcul de la température de l'eau pendant le trajet

def simulation(A, M, F, uc, V):
    # D'où : algorithme itératif des notes p.4-5
    # Sert à : suivre une tranche d'eau de la clim (t = 0) jusqu'à ROMEO (t = T)
    # Renvoie : les instants, les distances à la clim, et la température aux noeuds à chaque instant
    T = L/V         # temps de parcours du flot (notes p.6)
    Delta = T/n     # pas de temps (notes p.6)
    B = c_eau/Delta * M + A     # matrice du système, ne change pas pendant la boucle (notes p.4)

    Uold = uc * np.ones(len(F))     # instant initial : toute l'eau est à uc
    t = 0.0
    temps, distances, U = [t], [0.0], [Uold]
    for i in range(1, n + 1):
        t = t + Delta       # nouvel instant
        d = t*V             # distance à la clim
        Gold = F + c_eau/Delta * (M @ Uold)     # second membre, dépend de l'ancienne température
        Unew = np.linalg.solve(B, Gold)         # résolution de B Unew = Gold
        temps.append(t)
        distances.append(d)
        U.append(Unew)
        Uold = Unew         # le nouveau devient l'ancien pour le pas suivant
    return temps, distances, U


def temperature_moyenne(U):
    # D'où : formule des notes p.5 : somme des températures aux noeuds / nombre de noeuds
    # Sert à : avoir un seul nombre à comparer à l'objectif de 20 °C
    return np.sum(U) / len(U)


def cherche_uc(A, M, F, uc, V):
    # D'où : le "uc ?" du contexte (notes p.1) et l'objectif (notes p.5)
    # Sert à : trouver à quelle température régler la clim
    # Méthode : on baisse uc de 0.1 °C et on relance, jusqu'à passer sous l'objectif
    # (on s'arrete à 0 °C car l'eau gèlerait)
    essais = []
    while uc >= 0:
        temps, distances, U = simulation(A, M, F, uc, V)
        moyenne = temperature_moyenne(U[-1])    # U[-1] = le dernier calculé = arrivée à ROMEO
        essais.append((uc, moyenne))
        if moyenne <= objectif:
            return uc, essais
        uc = round(uc - 0.1, 1)
    return None, essais     # aucun réglage ne marche


# programme principal

if __name__ == "__main__":

    # 1) lecture du maillage
    nbn, nbe, nba, coord, tri, ar, refn, reft, refa = lit_fichier_msh("disque.msh")
    h, Q = pas_et_qualite_maillage(coord, tri)
    print("===== maillage =====")
    print("nbn =", nbn, " nbe =", nbe, " nba =", nba)
    print("pas h = %.4f m   qualité Q = %.2f" % (h, Q))

    # 2) vérification des coefficients sur le cas test du TP2 : triangle (0,0) (1,0) (0,1), arete (0,0) (0,1)
    # on divise par K_eau et alpha pour retrouver les valeurs de l'annexe du TP2 (kappa = 1)
    xl, yl = [0, 1, 0], [0, 0, 1]
    xa, ya = [0, 0], [0, 1]
    print("\n===== coefficients élémentaires (cas test) =====")
    print("kl / K_eau =\n", coeffelem_P1_rigid(xl, yl) / K_eau)
    print("ml * 24 =\n", coeffelem_P1_masse(xl, yl) * 24)    # aire = 1/2 donc aire/12 = 1/24
    print("pa / alpha =\n", coeffelem_P1_poids(xa, ya, alpha) / alpha)
    print("ea / (alpha*uE) =", coeffelem_P1_transf(xa, ya, alpha) / (alpha*uE))

    # 3) assemblage, une seule fois
    A, M, F = assemblage_EF_P1(nbn, nbe, nba, coord, tri, ar, refa, alpha)
    print("\n===== assemblage =====")
    print("somme de M = %.6f   (aire du disque pi*R^2 = %.6f)" % (np.sum(M), math.pi*R**2))

    # 4) trajet avec les paramètres du sujet
    temps, distances, U15 = simulation(A, M, F, uc, V)
    print("\n===== trajet avec uc = %.1f °C =====" % uc)
    print("  t (s)    d (m)    moyenne    min      max")
    for i in range(n + 1):
        print("%6.0f   %6.1f   %7.2f   %6.2f   %6.2f"
              % (temps[i], distances[i], temperature_moyenne(U15[i]), U15[i].min(), U15[i].max()))
    moyenne = temperature_moyenne(U15[-1])
    if moyenne <= objectif:
        print("arrivée à ROMEO : %.2f °C -> objectif atteint" % moyenne)
    else:
        print("arrivée à ROMEO : %.2f °C -> trop chaud (objectif : %.0f °C)" % (moyenne, objectif))

    # 5) réglage de la clim
    uc_trouve, essais = cherche_uc(A, M, F, uc, V)
    print("\n===== réglage de la clim =====")
    if uc_trouve is None:
        print("aucune température de clim ne permet d'atteindre l'objectif")
    else:
        print("il faut régler la clim à uc = %.1f °C (arrivée : %.2f °C)" % (uc_trouve, essais[-1][1]))

    # 6) influence des deux autres paramètres de réglage, un seul à la fois (uc = 15 °C)
    # attention : si V augmente, Delta diminue, et le maillage devient trop grossier pour ce pas de temps :
    # quelques noeuds passent sous uc (impossible en vrai), donc on affiche aussi le min pour le surveiller
    print("\n===== influence de la vitesse V =====")
    essais_V = []
    for V_kmh in [0.25, 0.5, 1.0, 1.5, 2.0, 2.5]:
        t_essai, d_essai, U = simulation(A, M, F, uc, V_kmh/3.6)
        essais_V.append((V_kmh, temperature_moyenne(U[-1])))
        print("V = %.2f km/h   arrivée : %.2f °C" % essais_V[-1],
              "  (min sur le trajet : %.2f °C)" % np.min(U))

    print("\n===== influence de alpha (isolation du tuyau) =====")
    essais_alpha = []
    for al in [13000, 1000, 300, 100, 50]:
        A2, M2, F2 = assemblage_EF_P1(nbn, nbe, nba, coord, tri, ar, refa, al)  # alpha change A et F
        t_essai, d_essai, U = simulation(A2, M2, F2, uc, V)
        essais_alpha.append((al, temperature_moyenne(U[-1])))
        print("alpha = %5.0f   arrivée : %.2f °C" % essais_alpha[-1])

    # 7) fichiers de résultats pour tracer les graphiques (à relire avec np.loadtxt)
    moyennes = [temperature_moyenne(u) for u in U15]
    np.savetxt("resultats_trajet.txt", np.column_stack([temps, distances, moyennes]),
               fmt="%.4f", header="uc = %.1f : t(s) d(m) moyenne(C)" % uc)
    np.savetxt("resultats_uc.txt", essais, fmt="%.4f", header="uc(C) moyenne_arrivee(C)")
    np.savetxt("resultats_V.txt", essais_V, fmt="%.4f", header="V(km/h) moyenne_arrivee(C)")
    np.savetxt("resultats_alpha.txt", essais_alpha, fmt="%.4f", header="alpha moyenne_arrivee(C)")
    np.savetxt("resultats_champ.txt", np.column_stack([coord] + U15),
               fmt="%.6f", header="uc = %.1f : x(m) y(m) puis temperature aux instants t0 ... t%d" % (uc, n))
    print("\nfichiers de résultats enregistrés : resultats_*.txt")
