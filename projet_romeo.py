#usage :python3 projet_romeo.py
#disque.msh doit etre dans le meme dossier
import math
import os
import numpy as np

#paramètres fixés par le sujet
c_eau = 4.2e6 
K_eau = 0.6 #conductivité
f = 0.0 #source de chaleur (il n'y en a pas dans l'eau)
R = 0.05 #rayon de la section (m)
L = 50.0 # distance clim -> ROMEO (m)
uE = 40.0 # température extérieure en °C
n = 10 # nombre de pas de temps
objectif = 20.0 # température à ne pas dépasser à l'arrivée 
V = 0.5/3.6 # vitesse du flot en m/s
alpha = 26/0.002 # inox : conductivité / épaisseur
uc = 15.0 # température moyenne de l'eau en sortie de clim
# T, Delta dépendent de V -> calculés dans la simulation


# lecture du maillage repris du TP1
def lit_fichier_msh(fichier_msh):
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

# xl, yl = coords des 3 sommets d'un triangle
def aire(xl, yl):
    return abs((xl[1] - xl[0])*(yl[2] - yl[0]) - (yl[1] - yl[0])*(xl[2] - xl[0])) / 2

# xa, ya = coords des 2 extrémités d'une arete de bord
def longueur(xa, ya):
    # Sert à : mes(A), utilisée dans tous les coefficients d'une arete
    return math.sqrt((xa[1] - xa[0])**2 + (ya[1] - ya[0])**2)

# coefficients élémentaires (TP2) -> diffusion de la chaleur dans l'eau
def coeffelem_P1_rigid(xl, yl):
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

#TD3 -> pour l'évolution en temps
def coeffelem_P1_masse(xl, yl):
    return aire(xl, yl)/12 * np.array([[2., 1., 1.], [1., 2., 1.], [1., 1., 2.]])

def coeffelem_P1_source(xl, yl):
    # vecteur 3 fl : intégrale de f * psi_i sur le triangle
    return aire(xl, yl)/3 * f * np.ones(3)

def coeffelem_P1_poids(xa, ya, alpha):
    # matrice 2x2 pa : intégrale de alpha * psi_j * psi_i sur l'arete
    return longueur(xa, ya)/6 * alpha * np.array([[2., 1.], [1., 2.]])

def coeffelem_P1_transf(xa, ya, alpha):
    # vecteur 2 ea : intégrale de alpha * uE * psi_i sur l'arete
    return longueur(xa, ya)/2 * alpha * uE * np.ones(2)


#TP2 -> construire A, M, F
def assemblage_EF_P1(nbn, nbe, nba, coord, tri, ar, refa, alpha):
    A = np.zeros((nbn, nbn))
    M = np.zeros((nbn, nbn))
    F = np.zeros(nbn)

    #gestion triangles -> remplissage des matrices
    for l in range(nbe):
        I = [k - 1 for k in tri[l]]  # numéros des 3 sommets, on pense à l'indexation depuis 0
        xl = [coord[i][0] for i in I]
        yl = [coord[i][1] for i in I]
        kl = coeffelem_P1_rigid(xl, yl)
        ml = coeffelem_P1_masse(xl, yl)
        fl = coeffelem_P1_source(xl, yl)
        for i in range(3):
            F[I[i]] += fl[i] # -> 0
            for j in range(3):
                A[I[i], I[j]] += kl[i, j]  # += car un noeud appartient à plusieurs triangles
                M[I[i], I[j]] += ml[i, j]

    #gestion arêtes
    for a in range(nba):
        if refa[a] != 1:
            continue
        I = [k - 1 for k in ar[a]]  # numéros des 2 noeuds de l'arete
        xa = [coord[i][0] for i in I]
        ya = [coord[i][1] for i in I]
        pa = coeffelem_P1_poids(xa, ya, alpha)
        ea = coeffelem_P1_transf(xa, ya, alpha)
        for i in range(2):
            F[I[i]] += ea[i] # -> c'est ici que la température à un impact
            for j in range(2):
                A[I[i], I[j]] += pa[i, j]
    return A, M, F


# calcul de la température de l'eau pendant le trajet
def simulation(A, M, F, uc, V):
    #suivre une tranche d'eau de la clim (t = 0) jusqu'à ROMEO (t = T)
    # return : les instants, les distances à la clim, et la température aux noeuds à chaque instant
    T = L/V # temps de parcours
    Delta = T/n # pas de temps
    B = c_eau/Delta * M + A # matrice du système

    Uold = uc * np.ones(len(F)) # instant initial : toute l'eau est à uc
    t = 0.0
    temps, distances, U = [t], [0.0], [Uold]
    for i in range(1, n + 1):
        t = t + Delta # nouvel instant
        d = t*V # distance à la clim
        Gold = F + c_eau/Delta * (M @ Uold)# second membre, dépend de l'ancienne température
        Unew = np.linalg.solve(B, Gold) # résolution de B Unew = Gold
        temps.append(t)
        distances.append(d)
        U.append(Unew)
        Uold = Unew # le nouveau devient l'ancien pour le pas suivant
    return temps, distances, U


def temperature_moyenne(U):
    # D'où : formule des notes p.5 : somme des températures aux noeuds / nombre de noeuds
    # Sert à : avoir un seul nombre à comparer à l'objectif de 20 °C
    return np.sum(U) / len(U)


def cherche_uc(A, M, F, uc, V):
    #trouver à quelle température régler la clim
    # --> on baisse uc de 0.1 °C et on relance, jusqu'à passer sous l'objectif
    # (min 0 °C car l'eau gèlerait)
    essais = []
    while uc >= 0:
        temps, distances, U = simulation(A, M, F, uc, V)
        moyenne = temperature_moyenne(U[-1])    # = le dernier calculé = arrivée à ROMEO
        essais.append((uc, moyenne))
        if moyenne <= objectif:
            return uc, essais
        uc = round(uc - 0.1, 1)
    return None, essais     #si aucun réglage ne marche

if __name__ == "__main__":
    nbn, nbe, nba, coord, tri, ar, refn, reft, refa = lit_fichier_msh("disque.msh")
    h, Q = pas_et_qualite_maillage(coord, tri)
    print("-------MAILLAGE-------")
    print("nbn =", nbn, " nbe =", nbe, " nba =", nba)
    print("pas h = %.4f m   qualité Q = %.2f" % (h, Q))

    xl, yl = [0, 1, 0], [0, 0, 1]
    xa, ya = [0, 0], [0, 1]
    print("\n----Vérif coefficients élémentaires (cas test TP2)---")
    print("kl / K_eau =\n", coeffelem_P1_rigid(xl, yl) / K_eau)
    print("ml * 24 =\n", coeffelem_P1_masse(xl, yl) * 24)    # aire = 1/2 donc aire/12 = 1/24
    print("pa / alpha =\n", coeffelem_P1_poids(xa, ya, alpha) / alpha)
    print("ea / (alpha*uE) =", coeffelem_P1_transf(xa, ya, alpha) / (alpha*uE))

    A, M, F = assemblage_EF_P1(nbn, nbe, nba, coord, tri, ar, refa, alpha)
    print("\n----assemblage----")
    print("somme de M = %.6f   (aire du disque pi*R^2 = %.6f)" % (np.sum(M), math.pi*R**2))

    temps, distances, U15 = simulation(A, M, F, uc, V)
    print("\n===== trajet avec uc = %.1f °C =====" % uc)
    print("  t (s)    d (m)    moyenne    min      max")
    for i in range(n + 1):
        print("%6.0f   %6.1f   %7.2f   %6.2f   %6.2f" % (temps[i], distances[i], temperature_moyenne(U15[i]), U15[i].min(), U15[i].max()))
    moyenne = temperature_moyenne(U15[-1])
    if moyenne <= objectif:
        print("arrivée à ROMEO : %.2f °C -> objectif atteint" % moyenne)
    else:
        print("arrivée à ROMEO : %.2f °C -> trop chaud (objectif : %.0f °C)" % (moyenne, objectif))

    uc_trouve, essais = cherche_uc(A, M, F, uc, V)
    print("\n---réglage de la clim---")
    if uc_trouve is None:
        print("aucune température de clim ne permet d'atteindre l'objectif")
    else:
        print("il faut régler la clim à uc = %.1f °C (arrivée : %.2f °C)" % (uc_trouve, essais[-1][1]))

    print("\ninfluence de la vitesse V")
    essais_V = []
    for V_kmh in [0.25, 0.5, 1.0, 1.5, 2.0, 2.5]:
        t_essai, d_essai, U = simulation(A, M, F, uc, V_kmh/3.6)
        essais_V.append((V_kmh, temperature_moyenne(U[-1])))
        print("V = %.2f km/h   arrivée : %.2f °C" % essais_V[-1], "  (min sur le trajet : %.2f °C)" % np.min(U))

    print("\ninfluence de alpha (isolation du tuyau)")
    essais_alpha = []
    for al in [13000, 1000, 300, 100, 50]:
        A2, M2, F2 = assemblage_EF_P1(nbn, nbe, nba, coord, tri, ar, refa, al)  # alpha change A et F
        t_essai, d_essai, U = simulation(A2, M2, F2, uc, V)
        essais_alpha.append((al, temperature_moyenne(U[-1])))
        print("alpha = %5.0f   arrivée : %.2f °C" % essais_alpha[-1])

    #fichiers de résultats pour tracer les graphiques 
    os.makedirs("resultats", exist_ok=True) # crée le dossier s'il n'existe pas
    moyennes = [temperature_moyenne(u) for u in U15]
    np.savetxt("resultats/resultats_trajet.txt", np.column_stack([temps, distances, moyennes]),
               fmt="%.4f", header="uc = %.1f : t(s) d(m) moyenne(C)" % uc)
    np.savetxt("resultats/resultats_uc.txt", essais, fmt="%.4f", header="uc(C) moyenne_arrivee(C)")
    np.savetxt("resultats/resultats_V.txt", essais_V, fmt="%.4f", header="V(km/h) moyenne_arrivee(C)")
    np.savetxt("resultats/resultats_alpha.txt", essais_alpha, fmt="%.4f", header="alpha moyenne_arrivee(C)")
    np.savetxt("resultats/resultats_champ.txt", np.column_stack([coord] + U15), fmt="%.6f", header="uc = %.1f : x(m) y(m) puis temperature aux instants t0 ... t%d" % (uc, n))