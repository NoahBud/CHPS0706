Projet CHPS0706 - Refroidissement de l'eau entre la clim et ROMEO
Solveur éléments finis P1 en Python
Noah Budai et [NOM DU BINOME] - M1 CHPS, Université de Reims

------------------------------------------------------------
1. CE QUE FAIT LE PROGRAMME
------------------------------------------------------------
Une clim refroidit de l'eau qui va jusqu'à ROMEO dans un tuyau en inox de 50 m.
Dehors il fait 40 °C, donc l'eau se réchauffe pendant le trajet.
Le programme suit une tranche d'eau (un disque) pendant ce trajet et calcule
sa température moyenne à l'arrivée. Elle doit rester sous 20 °C.

Il fait dans l'ordre :
  1. lecture du maillage
  2. vérification des coefficients élémentaires sur le cas test du TP2
  3. assemblage des matrices A et M et du vecteur F
  4. trajet avec les paramètres du sujet (uc = 15 °C)
  5. recherche de la température uc à laquelle régler la clim
  6. essais avec d'autres vitesses V, puis d'autres alpha
  7. enregistrement des résultats dans des fichiers texte

------------------------------------------------------------
2. FICHIERS
------------------------------------------------------------
  projet_romeo.py   le solveur
  disque.msh        le maillage du disque (945 noeuds)
  disque.ffem       le script FreeFem++ qui crée disque.msh
  README.txt        ce fichier

------------------------------------------------------------
3. UTILISATION
------------------------------------------------------------
Il faut Python 3 avec numpy (pip install numpy).
disque.msh doit être dans le même dossier que projet_romeo.py. Ensuite :

    python3 projet_romeo.py

Tout s'affiche dans le terminal. Le calcul dure environ 15 secondes.

Pas besoin de FreeFem++ : le maillage est fourni. Pour le recréer :

    FreeFem++ disque.ffem

------------------------------------------------------------
4. FICHIERS CREES PAR LE PROGRAMME
------------------------------------------------------------
  resultats_trajet.txt   instant (s), distance (m), température moyenne (°C)
  resultats_uc.txt       uc (°C), moyenne à l'arrivée (°C)
  resultats_V.txt        V (km/h), moyenne à l'arrivée (°C)
  resultats_alpha.txt    alpha, moyenne à l'arrivée (°C)
  resultats_champ.txt    x, y (m), puis la température du noeud à chaque instant

Pour les relire en Python : np.loadtxt("resultats_trajet.txt")

------------------------------------------------------------
5. CHANGER LES PARAMETRES
------------------------------------------------------------
Ils sont tous au début de projet_romeo.py.
  - de réglage : uc (température de clim), V (vitesse), alpha (tuyau)
  - fixés par le sujet : c_eau, K_eau, f, L, uE, n
  - R : si on le change, il faut aussi le changer dans disque.ffem et
    recréer le maillage

------------------------------------------------------------
6. RESULTATS ATTENDUS
------------------------------------------------------------
  uc = 15 °C  ->  23.48 °C à l'arrivée, trop chaud
  uc = 9.7 °C ->  19.98 °C à l'arrivée, objectif atteint

Limites :
  - la moyenne est faite sur les noeuds (formule du sujet), elle dépend donc du
    maillage : avec 50, 100 ou 200 arêtes au bord on trouve uc = 7.8, 9.7 ou
    10.7 °C. Il faut garder le même maillage pour comparer des essais.
  - à partir de V = 1 km/h, quelques noeuds passent sous uc, ce qui est
    impossible en vrai : le maillage est trop grossier pour ce pas de temps.
    L'effet sur la moyenne est faible (environ 0.1 °C)
