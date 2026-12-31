# python3 visualisations.py      (il faut matplotlib : pip install matplotlib)
# A lancer APRES projet_romeo.py 
# Les images sont enregistrées dans le dossier figures/
import os
import numpy as np
import matplotlib.pyplot as plt

# on réutilise les fonctions et les paramètres du solveur
from projet_romeo import (lit_fichier_msh, assemblage_EF_P1, simulation, temperature_moyenne, objectif, uE, uc, V, alpha)

BLEU = "#257de0"
ORANGE = "#f47230"
GRIS = "#666666"

os.makedirs("figures", exist_ok=True)

nbn, nbe, nba, coord, tri, ar, refn, reft, refa = lit_fichier_msh("disque.msh")
triangles = np.array(tri) - 1      

champ = np.loadtxt("resultats/resultats_champ.txt")
x = champ[:, 0] # colonne 0 : x des noeuds
y = champ[:, 1]# colonne 1 : y des noeuds
U = champ[:, 2:] # les autres : U[:, i] = températures aux noeuds à l'instant i

trajet = np.loadtxt("resultats/resultats_trajet.txt")
distances = trajet[:, 1]
moyennes = trajet[:, 2]

essais_uc = np.loadtxt("resultats/resultats_uc.txt", ndmin=2)
essais_V = np.loadtxt("resultats/resultats_V.txt")
essais_alpha = np.loadtxt("resultats/resultats_alpha.txt")

instants = [1, 5, 10]       


def finir(nom):
    #finir une figure (marges) et l'enregistrer dans figures/
    plt.tight_layout()
    plt.savefig("figures/" + nom, dpi=200)
    print("figure enregistrée : figures/" + nom)


def ligne_objectif():
    #tracer la limite de 20 °C à ne pas dépasser
    plt.axhline(objectif, color=GRIS, linestyle="--", label="objectif : %.0f °C" % objectif)


# figure 1 : le maillage
plt.figure(figsize=(6, 6))
plt.triplot(x, y, triangles, color=BLEU, linewidth=0.5)
plt.axis("equal") # même échelle en x et y, sinon le disque est écrasé
plt.xlabel("x (m)")
plt.ylabel("y (m)")
plt.title("Maillage de la section : %d noeuds, %d triangles" % (nbn, nbe))
finir("1_maillage.png")


# figure 2 : la température dans la section, à plusieurs distances de la clim
niveaux = np.linspace(uc, uE, 26)  
fig, axes = plt.subplots(1, 3, figsize=(13, 4.3), layout="constrained")
for k in range(3):
    i = instants[k]
    dessin = axes[k].tricontourf(x, y, triangles, U[:, i], levels=niveaux, cmap="OrRd", extend="both")
    axes[k].set_aspect("equal")
    axes[k].set_axis_off()
    axes[k].set_title("à %.0f m de la clim\nmoyenne : %.1f °C" % (distances[i], moyennes[i]))
fig.colorbar(dessin, ax=axes, label="température (°C)", ticks=[15, 20, 25, 30, 35, 40])
plt.savefig("figures/2_temperature_section.png", dpi=200)
print("figure enregistrée : figures/2_temperature_section.png")


# figure 3 : la température en fonction de la distance au centre du tuyau
r = np.sqrt(x**2 + y**2) # distance de chaque noeud au centre
couleurs = ["#84b9f3", "#257de0", "#0e3d7e"] # de plus en plus foncé quand on avance
plt.figure(figsize=(8, 5))
for k in range(3):
    i = instants[k]
    plt.plot(r*100, U[:, i], ".", color=couleurs[k], label="à %.0f m de la clim" % distances[i])
plt.xlabel("distance au centre du tuyau (cm)")
plt.ylabel("température (°C)")
plt.title("La chaleur entre par le bord, le centre reste froid")
plt.grid(alpha=0.3)
plt.legend()
finir("3_profil_rayon.png")


# figure 4 : la température moyenne pendant le trajet, avant et après réglage de la clim
uc_regle = essais_uc[-1, 0]        
A, M, F = assemblage_EF_P1(nbn, nbe, nba, coord, tri, ar, refa, alpha)
temps, d_regle, U_regle = simulation(A, M, F, uc_regle, V)
moyennes_regle = [temperature_moyenne(u) for u in U_regle]

plt.figure(figsize=(8, 5))
plt.plot(distances, moyennes, "o-", color=ORANGE, label="clim à %.1f °C (sujet)" % uc)
plt.plot(d_regle, moyennes_regle, "o-", color=BLEU, label="clim à %.1f °C (réglée)" % uc_regle)
ligne_objectif()
plt.xlabel("distance à la clim (m)")
plt.ylabel("température moyenne de l'eau (°C)")
plt.title("Réchauffement de l'eau entre la clim et ROMEO")
plt.grid(alpha=0.3)
plt.legend()
finir("4_trajet.png")


# figure 5 : la température à l'arrivée selon le réglage de la clim
plt.figure(figsize=(8, 5))
plt.plot(essais_uc[:, 0], essais_uc[:, 1], color=BLEU, label="moyenne à l'arrivée")
plt.plot(uc_regle, essais_uc[-1, 1], "o", color=BLEU, markersize=9, label="réglage trouvé : uc = %.1f °C" % uc_regle)
ligne_objectif()
plt.xlabel("température de sortie de clim uc (°C)")
plt.ylabel("température moyenne à l'arrivée (°C)")
plt.title("Recherche du réglage de la clim")
plt.grid(alpha=0.3)
plt.legend()
finir("5_reglage_uc.png")


# figure 6 : influence de la vitesse V et de l'isolation alpha (avec uc = 15 °C)
plt.figure(figsize=(12, 4.5))

plt.subplot(1, 2, 1)
plt.plot(essais_V[:, 0], essais_V[:, 1], "o-", color=BLEU)
ligne_objectif()
plt.xlabel("vitesse V (km/h)")
plt.ylabel("température moyenne à l'arrivée (°C)")
plt.title("Plus l'eau va vite, moins elle chauffe")
plt.grid(alpha=0.3)
plt.legend()

plt.subplot(1, 2, 2)
plt.plot(essais_alpha[:, 0], essais_alpha[:, 1], "o-", color=BLEU)
plt.xscale("log") # alpha va de 50 à 13000 : sans échelle log les petits points seraient collés
ligne_objectif()
plt.xlabel("alpha (W/m²/K), échelle log")
plt.ylabel("température moyenne à l'arrivée (°C)")
plt.title("Plus le tuyau est isolé (alpha petit), moins elle chauffe")
plt.grid(alpha=0.3)
plt.legend()
finir("6_influence_V_alpha.png")


plt.show()     
