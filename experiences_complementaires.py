# python3 experiences_complementaires.py      (disque.msh et projet_romeo.py dans le même dossier)
#  test1 : la moyenne "aux noeuds" du sujet, comparée à une moyenne qui tient compte des aires
#  test2 : l'influence du nombre de pas de temps n

import numpy as np
import projet_romeo as pr


def moyenne_aire(M, U):
    return np.sum(M @ U) / np.sum(M)

nbn, nbe, nba, coord, tri, ar, refn, reft, refa = pr.lit_fichier_msh("disque.msh")
A, M, F = pr.assemblage_EF_P1(nbn, nbe, nba, coord, tri, ar, refa, pr.alpha)

print("===== 1) les deux moyennes, uc = 15 °C =====")
print("  d (m)   noeuds   aires")
temps, distances, U = pr.simulation(A, M, F, 15.0, pr.V)
for i in range(len(U)):
    print("%6.0f   %6.2f   %6.2f" % (distances[i], pr.temperature_moyenne(U[i]), moyenne_aire(M, U[i])))

# réglage de la clim si on utilise la moyenne avec les aires
uc = 15.0
temps, distances, U = pr.simulation(A, M, F, uc, pr.V)
while moyenne_aire(M, U[-1]) > pr.objectif:
    uc = round(uc - 0.1, 1)
    temps, distances, U = pr.simulation(A, M, F, uc, pr.V)
print("réglage avec la moyenne en aires : uc = %.1f °C (arrivée : %.2f °C)" % (uc, moyenne_aire(M, U[-1])))

print("\n===== 2) nombre de pas de temps, uc = 15 °C =====")
print("   n   Delta (s)   noeuds   aires   min sur le trajet")
for nb_pas in [5, 10, 20, 50]:
    pr.n = nb_pas # on change le n utilisé par la fonction simulation
    temps, distances, U = pr.simulation(A, M, F, 15.0, pr.V)
    print("%4d   %9.1f   %6.2f   %5.2f   %6.2f" % (nb_pas, temps[1], pr.temperature_moyenne(U[-1]), moyenne_aire(M, U[-1]), np.min(U)))
