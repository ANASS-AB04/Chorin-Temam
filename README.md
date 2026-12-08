# TP4 : méthode de projection de Chorin–Temam

Prérequis : FreeFem++ 4.13, Python 3 avec numpy et matplotlib, pdflatex.
Toutes les commandes se lancent depuis ce dossier.

## Tout lancer (environ 2 h)

```bash
./tout_lancer.sh
```

Le script enchaîne les tests, les calculs, le banc de temps, les figures et le rapport.

## Étape par étape

```bash
make tests          # tests unitaires (quelques secondes)
make -j3 partie2    # calculs de la partie 2 (Chorin-Temam)
make -j3 partie3    # calculs de la partie 3 (schéma couplé, solution manufacturée)
make bench          # temps de calcul, à lancer seul
make figures        # figures/ et tableaux results/tables/
make rapport        # rapport/rapport.pdf
```

Un calcul terminé n'est pas relancé. Les résultats sont dans `results/<calcul>/`.

## Un calcul seul

```bash
FreeFem++-nw -v 0 src/cavite.edp -methode 0 -Re 400 -n 64 -dt 0.01 -T 50 -out results/essai
```

`-methode 0` : Chorin–Temam, `1` : schéma couplé.
