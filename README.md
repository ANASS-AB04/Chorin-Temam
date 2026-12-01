# TP4 : méthode de projection de Chorin–Temam

Commandes à lancer depuis la racine du dépôt (FreeFem++ 4.13, Python 3 avec numpy et matplotlib).

```bash
make tests          # tests unitaires : à réussir avant la suite
make -j3 partie2    # tous les calculs de la partie 2, trois à la fois
make figures        # figures et tableaux
make rapport        # rapport/rapport.pdf
```

`make` sans argument liste les étapes séparées. Un calcul déjà terminé n'est pas relancé ; on peut donc
interrompre et reprendre. Les sorties sont dans `results/<étiquette>/` (`log.txt` en cas d'échec).

Un calcul seul :

```bash
FreeFem++-nw -v 0 src/cavite.edp -Re 400 -n 64 -dt 0.01 -T 50 -out results/essai
```
