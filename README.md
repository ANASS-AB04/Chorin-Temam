# TP4 : méthode de projection de Chorin–Temam

Commandes à lancer depuis la racine du dépôt (FreeFem++ 4.13, Python 3 avec numpy et matplotlib).

Tout en une fois (calculs, figures, tableaux, rapport ; environ 2 h) :

```bash
./tout_lancer.sh                                   # ou : nohup ./tout_lancer.sh > lancement.log 2>&1 &
```

Étape par étape :

```bash
make tests          # tests unitaires : à réussir avant la suite
make -j3 partie2    # calculs de la partie 2 (Chorin-Temam), trois à la fois
make -j3 partie3    # calculs de la partie 3 (schéma couplé, solution manufacturée), sauf le banc de temps
make bench          # temps de calcul : à lancer seul, machine au repos
make figures        # figures (figures/) et tableaux LaTeX (results/tables/)
make rapport        # rapport/rapport.pdf
```

`make` sans argument liste les étapes séparées. Un calcul déjà terminé n'est pas relancé ; on peut donc
interrompre et reprendre. Les sorties sont dans `results/<étiquette>/` (`log.txt` en cas d'échec).

Un calcul seul :

```bash
FreeFem++-nw -v 0 src/cavite.edp -methode 1 -Re 400 -n 64 -dt 0.05 -T 50 -out results/essai
# -methode 0 : Chorin-Temam ; 1 : schéma couplé ; 2 : Chorin-Temam incrémental
```
