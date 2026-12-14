WEAK FACTORS LAB — VERSION 2 — FRESH START
============================
Installation Windows (Python 3.11 ou 3.12 recommandé)
1. Extraire tout le ZIP dans un dossier local (ne pas lancer dans le ZIP).
2. Double-cliquer Install.bat. Internet nécessaire uniquement pour l'installation.
3. Double-cliquer Launch.bat. Le navigateur ouvre http://localhost:8501
   (sinon ouvrir http://127.0.0.1:8501 manuellement).
4. Results affiche immédiatement les résultats déjà disponibles. Alpha=1 par
   défaut. Cocher d'autres alphas et les colonnes facultatives à volonté.
   Les configurations non calculées sont signalées, jamais remplacées par zéro.
5. New simulation permet de choisir les dimensions, alphas, r, rmax, nombre
   de réplications, trimming, niveau, graine, kappa et paramètres Brownian.
   Cliquer Launch / resume simulations pour lancer explicitement le moteur.
   Refresh saved results relit la base et actualise le journal. Le moteur
   indépendant peut continuer pendant que vous consultez les résultats.
   Ne pas éteindre l'ordinateur pendant un calcul si vous souhaitez le finir.
6. Pour calculer toute la grille directement hors Streamlit, double-cliquer
   Run_Full_Grid.bat. Deux processus en parallèle par défaut. Pour interrompre
   ce mode, Ctrl+C dans sa console; relancer la même commande pour reprendre.
   Ne pas lancer deux moteurs simultanément. Le verrou interdit cela.
   Les écritures sont validées par blocs de 100; un bloc non validé peut être
   recalculé, mais les blocs enregistrés ne sont pas recalculés.
7. En ligne de commande depuis le dossier :
   .venv\Scripts\python.exe engine.py --sizes 50 100 --alphas 1 .6 .4 --reps 5000 --workers 2
   .venv\Scripts\python.exe engine.py --help
   .venv\Scripts\python.exe test_lab.py

BASE OFFICIELLE VIDE
====================
Aucun résultat ni valeur critique importés. Le moteur crée data/results.sqlite3
au premier lancement. Lancer Validate.bat après Install.bat : les tests utilisent
un dossier temporaire, jamais la base officielle. Puis Run_Full_Grid.bat calcule
les 56 configurations (280 000 panels, 560 000 sélections). Relancer ce même
fichier après une interruption : seuls les blocs non sauvegardés sont recalculés.
Ne pas effacer data. Ne pas fusionner avec le dossier de la version 1.
Launch.bat ouvre la base sans déclencher de calcul. Pour tout afficher, cocher
les sept alphas dans Results. Sauvegarder le dossier data après arrêt du moteur.

METHODOLOGIE
============
X=N^((alpha-1)/2) F L' + kappa E, F/E iid N(0,1), L iid N(.5,1) généré
une fois par expérience, préfixes des mêmes loadings pour chaque N, aucun
centrage temporel. SeedSequence([seed,N,T]) pour F/E; même panel pour les deux
critères et mêmes F/E pour les alphas. Kappa=sqrt(1.25*r) par défaut (signal/bruit
normalisé en espérance pour alpha=1). r=3 et rmax=8, s0=.5, cstar=2 fixes par
défaut. ICp1 et ICprop reprennent les formules de nos scripts R/Python antérieurs.
PCA: facteurs normalisés Fhat'Fhat/T=I. Wald avec estimateur White à lag zéro,
grille des dates k/T dans [trim,1-trim], moyenne arithmétique sur la grille.
Toutes les valeurs critiques sont recalculées pour les rangs positifs observés,
avec 30 000 tirages et 2 000 subdivisions, graine [cv_seed,r]. Aucune valeur
critique historique n'est importée. La provenance figure dans la table cv.
Pour une nouvelle expérience les paramètres complets déterminent un identifiant;
les résultats de différentes expériences ne sont pas mélangés automatiquement.

C: taille conditionnelle sur les statistiques valides; rhat=0 => statistique
manquante, pas de non-rejet. U: taille de la procédure avec convention explicite
non-rejet si rhat=0. U est indéfinie en cas d'échec numérique de rang positif;
les échecs sont comptés séparément. C est indéfinie si aucune statistique valide
ou si des valeurs critiques requises sont encore absentes. Les diagnostics du
rang (moyenne, correct, zero, RMSE, etc.) gardent toutes les réplications.
La colonne MCSE est en points de pourcentage, conditionnelle au nombre valide,
et ne prend pas en compte l'erreur Monte Carlo des valeurs critiques simulées.
Ne pas conclure qu'un test est performant si sa fréquence d'applicabilité est
faible. Le DGP iid gaussien est un cas particulier (invariance orthogonale);
alpha=.5 et .4 sont exploratoires hors de certaines conditions théoriques.

VALIDATION ET LIMITES
=====================
Tests isolés : dénominateurs conditionnels, tous rangs nuls, échec numérique de
rang positif, export Excel/LaTeX, exécution parallèle et reprise exacte.
La grille officielle n'a pas été exécutée lors de la livraison.
Streamlit n'est pas installé dans l'environnement de création et son installation
n'y était pas disponible; interface et fichiers BAT non testés en exécution
réelle sous Windows. Aucun benchmark complet de la grille jusqu'à 500.
Pas de prétention de réplication exacte de toutes les tables des articles.
Pour publication, effectuer un audit complémentaire indépendant du moteur.

FICHIERS
========
app.py                Interface de lecture et lancement explicite.
engine.py             Simulation, base SQLite, reprise, valeurs critiques.
methods.py            PCA, sélection, statistiques Wald (code antérieur adapté).
presentation.py       Tableaux centrés, exports LaTeX/Excel.
test_lab.py           Tests reproductibles, expériences de test en dossier temporaire.
Install.bat           Installation dans environnement virtuel local.
Launch.bat            Démarrage de l'interface sans calcul Monte Carlo.
Run_Full_Grid.bat     Moteur indépendant, 8 dimensions × 7 alphas × 5000.
requirements.txt      Dépendances Python.
Validate.bat         Tests isolés de la base officielle.
data/                 Base officielle vide au départ.
