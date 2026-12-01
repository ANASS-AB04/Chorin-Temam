# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Projet

TP4 de SN_FEM (ENSEIRB 3A) : méthode de projection de Chorin–Temam (P2/P1) sur la cavité entraînée, en FreeFem++ 4.13 ; post-traitement en Python (numpy, matplotlib) ; rapport LaTeX. Code, commentaires et rapport sont en français. L'énoncé est `TP4_CT.pdf` ; `Plan.md` contient l'analyse mathématique, les choix retenus, la liste des calculs et le plan du rapport (les valeurs marquées **[m]** sont des mesures de prototype, à ne pas recopier dans le rapport).

## Commandes

```bash
make tests          # tests unitaires (~4 s), code de retour 1 si un test échoue
make -j3 partie2    # tous les calculs (infsup, etape3, etude, regul, maillage, fin)
make figures        # scripts/plots.py : figures/ + tableaux ; saute les questions dont les résultats manquent
make rapport        # compile rapport/rapport.tex (deux passes pdflatex)
make                # liste des cibles
```

Un calcul seul (options : `-Re -n -dt -T -tol -regul 0|1 -etape3 1|2|3 -solveur 0|1|2 -out`) :

```bash
FreeFem++-nw -v 0 src/cavite.edp -Re 400 -n 64 -dt 0.01 -T 50 -out results/essai
```

Un calcul Make est « fait » dès que `results/<étiquette>/resume.txt` existe : il n'est pas relancé. Pour en relancer un, supprimer ce fichier (ou le dossier). En cas d'échec, lire `results/<étiquette>/log.txt`. Les étiquettes sont `Re<Re>_n<n>_dt<dt>[_regul|_etape3-<e>]`, et `scripts/plots.py` les relit sous ces noms exacts.

## Architecture

- `src/lib/chorin.idp` : cœur du schéma. Attend des variables définies **avant** l'include (`n, nu, dt, Ulid, regul, etape3, solveur, temam`) ; construit maillage (`square(n,n,flags=3)`, labels 1 bas, 2 droite, 3 couvercle, 4 gauche), espaces, matrices, et la macro `PASCT(F1, F2)` qui fait un pas de temps (étapes 1–3, mise à jour de `u1, u2, w1, w2, p`).
- `src/lib/diag.idp` : diagnostics par formes quadratiques (`forme`, divergences sur Ω et hors coins, glissement, fuite, énergies) ; macro `DIAGNOSTICS`. À inclure après `chorin.idp`.
- `src/lib/params.idp` (lecture `-nom valeur`), `src/lib/export.idp` (`exportTri` pour matplotlib).
- `src/cavite.edp` : boucle en temps (arrêt à `T`, à l'état stationnaire `incr < tol`, ou divergence), exports `hist.txt`, `champs_<k>.txt` (aux `instants`), profils, `divw.txt`, `resume.txt` (une ligne `nom valeur`), et bilan d'énergie sur un pas supplémentaire.
- `src/tests.edp` : réutilise `chorin.idp`/`diag.idp` avec des paramètres de test (énergie, Poisson, projection, paroi, GMRES = LU, ordre en temps sur solution manufacturée).
- `src/infsup.edp` : Q1, constante inf-sup selon `flags` et `n`.
- `scripts/plots.py` : une fonction par question (`q1`…`q6`) ; `scripts/ghia.py` : données de référence Ghia et al. (1982).

## Pièges FreeFem

- Une macro s'arrête au premier `//` : pas de commentaire dans le corps d'une macro.
- `&&` et `||` ne sont **pas** évalués en court-circuit : `i < a.n && a[i] ...` lit quand même `a[i]` hors bornes. Imbriquer les `if`.
- `n` doit être multiple de 8 (les coins exclus des diagnostics font 1/8 de côté).
