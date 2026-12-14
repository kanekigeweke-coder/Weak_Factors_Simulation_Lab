WEAK FACTORS LAB — EXTENSION PUISSANCE A1/A3
===========================================
Installation / mise a jour Windows
1. Fermer Streamlit et attendre la fin de tout calcul en cours (ou interrompre proprement).
2. Sauvegarder le dossier existant, en particulier data/ (SQLite et fichiers associes).
3. Extraire le ZIP au meme emplacement parent que Weak_Factors_Lab_Fresh.
   Accepter le remplacement des fichiers de code. Ne supprimer ni data/ ni .venv/.
   Le ZIP ne contient aucun fichier de base de donnees et ne remplace donc pas vos resultats.
   Installation neuve: extraire dans un dossier neuf et executer Install.bat.
4. Validate_Power.bat : tests temporaires independants, ne modifie pas la base officielle.
5. Run_Power_Grid.bat : uniquement A1 puis A3, 560 000 panels, 1 120 000 selections.
   Les configurations H0 existantes restent intactes; aucune simulation H0 n'est lancee.
   Le script reprend les blocs sauvegardes; ne pas lancer deux moteurs simultanement.
6. Launch.bat : choisir Study / Power A1 ou Power A3, puis Results ou Visualization.
   Cocher les alphas a afficher. La lecture ne relance aucun calcul.
   New simulation permet de choisir un autre b ou c squared et de lancer explicitement
   une experience supplementaire. Ne pas confondre ces nouvelles configurations.
   Dans Visualization, choisir alpha en abscisse et plusieurs alphas dans les filtres.
   Adjacent factor-strength contrasts calcule les differences appariées sur les donnees
   deja sauvegardees; intervalles ponctuels (pas de test simultane de monotonie).

Grille officielle: N=T=50,100,150,200,250,300,450,500; alpha=1,.9,.8,.7,.6,.5,.4;
5000 repetitions par cellule, r=3, rmax=8; A1 b=1, A3 c^2=.75; rupture T/2 inconnue
pour le test, trimming .15, niveau .05, White non centre, PCA sans centrage temporel.
ICp1 (Bai-Ng 2002) et ICprop (Guo-Chen-Tang 2023), s0=.5 et c*=2.
Meme X pour les deux criteres, memes F/E/Lambda pour chaque alpha a N fixe;
les deux DGP principaux utilisent aussi les memes tirages de base. Charge fixe entre
repetitions. A1: Lambda=N(b/2,1), post=Lambda-b; kappa=sqrt(3*(1+b^2/4)).
A3: Lambda=N(.5,1), post=sqrt(c^2)*Lambda; kappa=sqrt(3.75).
Les deux regimes sont multiplies par N^((alpha-1)/2), bruit inchange.
A1: rang cible PCA pleine periode=4 (rang par regime=3); A3: cible=3.
Pour c^2=0 (option), le rang post est zero mais le rang pleine periode reste 3.
P(rhat=0), moyenne, correct, RMSE calcules sur toutes les repetitions.
Puissance conditionnelle sur tests valides; rhat=0 jamais transforme en non-rejet
pour celle-ci. Puissance inconditionnelle optionnelle avec convention de non-rejet
si rhat=0; indéfinie en presence de defaillances numeriques de rang positif.
Valeurs critiques Brownian bridge 30000 tirages, 2000 subdivisions, rang selectionne;
reutilisation uniquement si meme algorithme/seed/rang/grille/niveau/trimming.
Les valeurs critiques ne sont pas calibrees a la taille finie; comparer avec H0.
A1 b different de 1 implique aussi un autre niveau de bruit et moyenne des loadings:
les tailles H0 deja calculees ne constituent alors pas un controle parfaitement apparie.

Limites scientifiques: l'affaiblissement diminue aussi la rupture absolue. Pas de
monotonie garantie; la puissance conditionnelle change de population lorsque rhat=0
varie. Les distorsions de taille influencent les frequences de rejet sous H1.
Alpha <= .5 est exploratoire, non revendique comme couvert par les theoremes actuels.
A1/A3 sont des extensions independantes, non une reproduction certifiee des tableaux HI.
Source: Han-Inoue (2015), Section 3.1, Tables 2A/2C; Guo et al. (2023), (3.5)-(3.7), (4.1).

Tests executes: formules A1/A3, rang equivalent, PCA vs SVD, IC vs reconstruction,
Wald vectorise vs calcul direct, invariance aux signes, reprise parallele, diagnostics
et exports; tests regression H0. Streamlit et Windows non testes dans cet environnement.
Les simulations officielles ne sont pas pre-calculees. Temps non mesure pour la grille.
