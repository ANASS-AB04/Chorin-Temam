# TP4 : méthode de projection de Chorin–Temam, plan

**Organisation.** Ce fichier contient l'analyse, les choix, les calculs à lancer et le plan du rapport. Les calculs sont lancés par toi, sur ta machine. Le rapport est rédigé à partir de tes résultats.

**État d'avancement**

| Partie | Analyse (section 2) | Code | Calculs | Rapport |
|---|---|---|---|---|
| 1 | faite | – | – | **rédigée** (2 pages) |
| 2 | faite | **écrit et testé** (`make tests`) | à lancer : `make -j3 partie2` | après les calculs |
| 3 | faite | **écrit et testé** (`make tests`) | à lancer : `make -j3 partie3`, puis `make bench` seul | après les calculs |

**Notations.** $w = u^{n+1/2}$ (vitesse intermédiaire), $g$ = vitesse imposée au bord, $\Gamma = \partial\Omega$, $\nu = 1/Re$, $\ell = \sqrt{\nu\Delta t}$, CT = Chorin–Temam, $(\cdot,\cdot)$ = produit scalaire $L^2$.

**[m]** = valeur indicative mesurée sur un petit prototype pendant la préparation. Elle sert à justifier un choix et ne doit pas être recopiée dans le rapport : elle sera remplacée par tes résultats. Les temps [m] sont approximatifs, car certains prototypes tournaient en parallèle.

---

## 1. Les trois idées du TP

1. **CT = schéma couplé + erreur de splitting en $O(\Delta t)$.** Algébriquement, c'est une factorisation LU par blocs inexacte du système couplé.
2. **CT est stable pour tout $\Delta t$, mais pas précis pour tout $\Delta t$.** Son état stationnaire dépend de $\Delta t$, et le défaut s'aggrave avec $Re$. Hypothèse à tester : l'erreur dépend surtout du produit $Re\,\Delta t$.
3. **La cavité est singulière aux deux coins supérieurs.** Certaines normes globales, comme $\lVert\nabla\cdot u_h\rVert_{L^2(\Omega)}$, ne tendent pas vers 0 avec $h$ : il faut aussi mesurer hors des coins.

---

## 2. Analyse mathématique

### 2.1 Principe et rôle des trois étapes (partie 1, Q1)

On pose $H = \{v\in L^2(\Omega)^2 : \nabla\cdot v = 0,\ v\cdot n = 0 \text{ sur } \Gamma\}$.

**Décomposition de Helmholtz–Hodge** : $L^2(\Omega)^2 = H \oplus^\perp \nabla H^1(\Omega)$.
*Preuve.* Pour $v\in L^2$, soit $\varphi\in H^1\cap L^2_0$ solution de $(\nabla\varphi,\nabla q) = (v,\nabla q)$ pour tout $q\in H^1$ (Lax–Milgram et Poincaré–Wirtinger). Alors $h = v-\nabla\varphi$ vérifie $(h,\nabla q)=0$ pour tout $q$, c'est-à-dire $\nabla\cdot h = 0$ et $h\cdot n = 0$.

| Étape | Problème | Rôle | Défaut restant |
|---|---|---|---|
| 1 | advection–diffusion sans pression | viscosité, convection, forces, condition $w = g$ | $\nabla\cdot w \ne 0$ |
| 2 | Poisson–Neumann | calcule le potentiel de la projection | $\partial_n p = 0$ artificiel |
| 3 | $u^{n+1} = w-\Delta t\nabla p^{n+1} = P_H w$ | impose $\nabla\cdot u = 0$ et $u\cdot n = 0$ | glissement tangentiel $-\Delta t\,\partial_\tau p$ |

### 2.2 Équation de Poisson et condition aux limites (partie 1, Q2)

- Divergence de l'étape 3 avec $\nabla\cdot u^{n+1} = 0$ : $\Delta p^{n+1} = \frac{1}{\Delta t}\nabla\cdot w$.
- Trace normale de l'étape 3 : $u^{n+1}\cdot n = w\cdot n - \Delta t\,\partial_n p$. Or $w\cdot n = g\cdot n = 0$ (le couvercle glisse tangentiellement) et $u^{n+1}\cdot n = 0$, donc $\partial_n p^{n+1} = 0$.
- Compatibilité : $\int_\Omega \nabla\cdot w = \int_\Gamma w\cdot n = 0$. La pression est unique à une constante près.
- Forme faible : $\Delta t\,(\nabla p,\nabla q) = (w,\nabla q)$. La condition de Neumann est naturelle, et la compatibilité discrète est automatique (prendre $q = 1$).
- Critique : la vraie pression vérifie $\partial_n p = (f+\nu\Delta u)\cdot n$, en général non nul.

### 2.3 Erreur de splitting

En sommant les étapes 1 et 3, avec $w = u^{n+1}+\Delta t\nabla p^{n+1}$ :

$$
\frac{u^{n+1}-u^n}{\Delta t} + (u^n\cdot\nabla)u^{n+1} - \nu\Delta u^{n+1} + \nabla p^{n+1}
= f^{n+1} + \Delta t\left[\nu\nabla\Delta p^{n+1} - (u^n\cdot\nabla)\nabla p^{n+1}\right]
$$

C'est le schéma couplé plus un terme en $O(\Delta t)$. Le premier terme du crochet est un gradient, absorbé par la pression ; le second ne l'est pas et modifie la vitesse.

**Estimations connues** (Guermond–Minev–Shen 2006, th. 3.1, solution régulière) : $O(\Delta t)$ sur la vitesse en $L^2$ ; $O(\Delta t^{1/2})$ sur la vitesse en $H^1$ et la pression en $L^2$.

### 2.4 Couche limite numérique de pression

Comme $\nabla\cdot w = \Delta t\,\Delta p$, la divergence de l'étape 1 donne

$$
-\ell^2\Delta^2 p + \Delta p = \nabla\cdot f - \nabla\cdot((u^n\cdot\nabla)w), \qquad \partial_n p = 0.
$$

C'est une perturbation singulière. Près d'une paroi plane, avec $d$ = distance à la paroi et $p_0$ = pression exacte :

$$
p \approx p_0 + \ell\,(\partial_d p_0)|_\Gamma\, e^{-d/\ell}.
$$

Ordres prédits en $\Delta t$ (calcul formel, loin des coins) :

| | $u$ en $L^2$ | $\nabla w$ en $L^2$ | $p$ en $L^2$ | $p$ en norme max | $p$ à l'intérieur | $\lVert\nabla\cdot w\rVert$ |
|---|---|---|---|---|---|---|
| prédit | 1 | 3/4 | 3/4 | 1/2 | 1 | 3/4 |
| CT **[m]** ($\nu = 0{,}1$, $n = 64$) | 0,95 | 0,79 | 0,77 | 0,43 | 0,99 | 0,78 |

Le schéma couplé, lui, est d'ordre 1 sur $u$ et $p$ **[m]**.

**Piège.** La pression du TP2, $\cos\pi x\cos\pi y$, vérifie $\partial_n p = 0$ et masque ce défaut. Il faut prendre $p = \cos\pi x\sin\pi y$.

### 2.5 État stationnaire et friction numérique

Si $u^{n+1} = u^n$, le terme de splitting ne disparaît pas : la limite de CT dépend de $\Delta t$, celle du couplé non. En testant l'étape 1 par $w$, on obtient le bilan stationnaire

$$
P_{\text{couvercle}} = \underbrace{\nu\lVert\nabla w\rVert^2}_{D_{\text{visq}}} + \underbrace{\Delta t\lVert\nabla p\rVert^2}_{D_{\text{num}}}.
$$

Dans le cœur du tourbillon, en rotation quasi solide, $p = \Omega^2r^2/2$ et $(u\cdot\nabla)\nabla p = \Omega^2u$ : le splitting agit comme une friction $-\Delta t\,\Omega^2u$. Rapportée à l'amortissement visqueux ($\nu\lambda_1$, $\lambda_1\approx52{,}3$), elle pèse de l'ordre de $Re\,\Delta t\,\Omega^2/52$. C'est un ordre de grandeur, pas une estimation d'erreur.

Écart de CT au couplé sur $u_1$, en un point proche de son minimum sur l'axe vertical **[m]** :

| $\Delta t$ | 0,1 | 0,05 | 0,025 | 0,0125 |
|---|---|---|---|---|
| $Re = 100$ ($n = 32$, $y = 0{,}4531$) | 15 % | 9 % | 5 % | 2,7 % |
| $Re = 1000$ ($n = 48$, $y = 0{,}1719$) | 48 % | 32 % | 20 % | 12 % |

À $Re = 1000$, les deux plus petits $\Delta t$ n'étaient pas totalement stationnaires (incrément de 4 à $7\cdot10^{-6}$ à $t = 60$).

### 2.6 Stabilité discrète

Convection sous la forme de Temam : $c(u;w,v) = ((u\cdot\nabla)w,v)+\frac12((\nabla\cdot u)w,v)$. Elle donne $c(u^n;w,w) = \frac12\int_\Gamma |w|^2\,u^n\cdot n = 0$, même si $\nabla\cdot u^n_h\ne0$. Pour $g = 0$ :

1. étape 1 testée par $w$ ;
2. étape 2 : Pythagore, $\lVert w\rVert^2 = \lVert w-\Delta t\nabla p\rVert^2+\Delta t^2\lVert\nabla p\rVert^2$ ;
3. étape 3 : la projection $L^2$ est une contraction.

$$
\lVert u^{n+1}\rVert^2+\Delta t^2\lVert\nabla p^{n+1}\rVert^2+\lVert w-u^n\rVert^2+2\nu\Delta t\lVert\nabla w\rVert^2 \le \lVert u^n\rVert^2+2\Delta t\,(f^{n+1},w)
$$

Aucune condition sur $\Delta t$ ni $h$. La preuve vaut pour $g = 0$ ; avec le couvercle mobile, il faut un relèvement.

### 2.7 Problème couplé (partie 3, Q1 et Q2)

Trouver $u^{n+1}$, égal à $g$ sur $\Gamma$, et $p^{n+1}\in L^2_0$ tels que, pour tout $(v,q)\in H^1_0(\Omega)^2\times L^2_0$ :

$$
\begin{aligned}
\tfrac{1}{\Delta t}(u^{n+1},v)+\nu(\nabla u^{n+1},\nabla v)+c(u^n;u^{n+1},v)-(p^{n+1},\nabla\cdot v) &= \tfrac{1}{\Delta t}(u^n,v)+(f^{n+1},v)\\
-(q,\nabla\cdot u^{n+1}) &= 0
\end{aligned}
$$

- Coercivité : $a(v,v) = \frac{1}{\Delta t}\lVert v\rVert^2+\nu\lVert\nabla v\rVert^2$. Avec l'inf-sup, existence et unicité à chaque pas (Brezzi), pour tout $\Delta t$.
- Erreur attendue, solution régulière, P2/P1 : $O(\Delta t+h^3)$ sur $u$ en $L^2$ ; $O(\Delta t+h^2)$ sur $\nabla u$ et $p$.
- L'état stationnaire discret ne dépend pas de $\Delta t$.
- En pratique, on remplace la seconde équation par $-(q,\nabla\cdot u^{n+1})-\varepsilon(p^{n+1},q) = 0$ avec $\varepsilon = 10^{-10}$ : la matrice devient inversible et la constante de pression est fixée (même méthode qu'aux TP2 et TP3). La divergence faible vaut alors $\varepsilon\lVert p\rVert$, négligeable.

### 2.8 Comparaison des systèmes (partie 3, Q4)

Avec $A = \frac{1}{\Delta t}M+\nu K+C(u^n)$ (par composante), $B = -\mathrm{div}$ et $L$ = laplacien P1–Neumann :

$$
\begin{pmatrix}A&B^T\\B&0\end{pmatrix}
=\begin{pmatrix}A&0\\B&-BA^{-1}B^T\end{pmatrix}\begin{pmatrix}I&A^{-1}B^T\\0&I\end{pmatrix}
$$

CT remplace $A^{-1}$ par $\Delta t M^{-1}$, puis $BM^{-1}B^T$ par $L$ :

$$
AW = R,\qquad LP = \tfrac{1}{\Delta t}BW,\qquad U = W-\Delta t M^{-1}B^TP.
$$

Le résidu vaut $AU+B^TP-R = -\Delta t(\nu K+C)M^{-1}B^TP$ (version discrète du 2.3), et $BU = \Delta t(L-BM^{-1}B^T)P\neq0$ : la projection est approchée.

| Système ($n = 64$) | Inconnues | Propriétés | Change à chaque pas |
|---|---|---|---|
| CT 1 : $A$ | 16 641 (2 seconds membres) | non symétrique, coercive | oui |
| CT 2 : $L$ | 4 225 | symétrique positive, noyau = constantes | non |
| CT 3 : $M$ | 16 641 (2 seconds membres) | symétrique définie positive | non |
| Couplé | 37 507 | non symétrique, indéfinie (point-selle) | oui |

### 2.9 Singularités et énergie

- Aux coins supérieurs, $u_1$ saute de 1 à 0 : $|\nabla u|\sim1/r$ et $p\sim1/r$, donc $u\notin H^1$ et $p\notin L^2$. Pour le couplé à $Re = 100$, $\lVert\nabla\cdot u_h\rVert\approx1$ à $n = 16$ comme à $n = 32$ ; hors coins, elle passe de 0,18 à 0,02 **[m]**.
- Témoin sans singularité : couvercle régularisé $g_1 = 16x^2(1-x)^2$.
- Démarrage (couche de Rayleigh) : $E(t)\approx\frac{2-\sqrt2}{\sqrt\pi}\sqrt{\nu t}$ aux temps courts.
- Temps de relaxation de l'ordre de $Re/52$, soit environ 2, 8 et 19 pour $Re = 100$, 400 et 1000.

---

## 3. Choix numériques justifiés

| Sujet | Choix | Pourquoi |
|---|---|---|
| Maillage | `square(n,n,flags=3)` | aucun triangle n'a ses 3 sommets au bord : $\beta_h^2 = 0{,}192$, contre 0,133 pour l'orientation par défaut (P2/P1, $n = 32$) **[m]** |
| Finesse | $n = 32$ pour les études, $n = 64$ pour les figures | en P2, $n = 64$ donne 129×129 nœuds de vitesse, comme la grille de Ghia |
| Espaces | P2/P1 pour les deux méthodes | inf-sup uniforme (TP2), comparaison à espaces égaux |
| Convection | semi-implicite + terme de Temam | système linéaire, stabilité du 2.6 |
| Coins supérieurs | $u = 0$ (parois imposées en dernier) | $g\cdot n = 0$ exactement, donc Poisson compatible |
| Étape 3 | projection $L^2$ sur P2 avec seulement $u\cdot n = 0$ | analogue discret de $H$ ; divergence faible 0,145, contre 0,39 sans condition et 0,53 par interpolation nodale ($Re = 100$, $n = 32$, $\Delta t = 0{,}02$) **[m]** |
| Constante de $p$ | $+10^{-10}(p,q)$, puis retrait de la moyenne | Poisson : second membre orthogonal aux constantes, perturbation négligeable |

### Solveurs

| Système | Choix | Justification ($n = 64$, **[m]**) | Alternatives écartées |
|---|---|---|---|
| CT 1 | **GMRES + Jacobi** si $\nu\Delta t/h^2\le1$ et $\Delta t/h\le4$, sinon **LU UMFPACK** | $A$ est dominée par $M/\Delta t$ donc bien conditionnée : 0,02 à 0,05 s, contre 0,15 à 0,18 s pour la LU ($\Delta t\le0{,}01$) | CG : $A$ non symétrique. GMRES à grand $\Delta t$ : plus de gain |
| CT 2 | **LU UMFPACK factorisée une fois** | matrice constante : 0,7 ms par résolution | CG–Jacobi : 12 ms ($\kappa\sim h^{-2}$). CHOLMOD absent de ton FreeFem |
| CT 3 | **LU UMFPACK factorisée une fois** | matrice constante : 7 ms par composante | CG–Jacobi : temps égal. Condensation de masse impossible en P2 ($\int\varphi_{\text{sommet}} = 0$) |
| Couplé | **LU UMFPACK à chaque pas**, espace composite `[P2,P2,P1]` | robuste pour une matrice indéfinie : environ 1 s | assemblage par blocs : 1,3 à 1,8 s. MUMPS : temps comparable. CG : matrice indéfinie |

### Pas de temps, arrêt et indicateurs

- CT : $\Delta t\in\{0{,}04;\ 0{,}02;\ 0{,}01;\ 0{,}005\}$ à $n = 32$, et $\Delta t = 0{,}01$ à $n = 64$.
- Couplé : $\Delta t = 0{,}04$ et $0{,}02$ à $n = 32$ (comparaison à $\Delta t$ égal), $0{,}05$ à $n = 64$ (états stationnaires). Pour l'étude en maillage, seul l'état stationnaire compte : $\Delta t = 0{,}5$, jusqu'à $n = 128$.
- $T = 20$, 50, 100 pour $Re = 100$, 400, 1000. Noter à la fin l'incrément $\lVert w^{n+1}-w^n\rVert/\Delta t$ : c'est lui qui dit si l'état est stationnaire.
- Divergence, pour $w$ et pour $u^{n+1}$ : faible $\lVert\Pi_h\nabla\cdot u\rVert$ ; élémentaire sur $\Omega$ ; élémentaire hors des deux carrés de côté 1/8 aux coins supérieurs.

---

## 4. Code

### 4.1 Partie 2 : écrit et testé

```
Chorin-Temam/
├── Makefile   README.md   Plan.md
├── src/
│   ├── lib/params.idp     options de la ligne de commande (repris du TP3)
│   ├── lib/chorin.idp     maillage, espaces, matrices, un pas de CT (macro PASCT)
│   ├── lib/diag.idp       énergie, divergences, glissement, dissipations, fonction de courant
│   ├── lib/export.idp     export d'un champ par triangle (repris du TP2)
│   ├── cavite.edp         programme principal (Q2 à Q6)
│   ├── tests.edp          tests unitaires (section 6)
│   └── infsup.edp         constante inf-sup selon le maillage (Q1)
├── scripts/plots.py, ghia.py   figures et tableaux, données de Ghia (table I)
└── rapport/rapport.tex
```

Options de `cavite.edp` : `-Re -n -dt -T -tol -regul 0|1 -etape3 1|2|3 -solveur 0|1|2 -out`.
Sorties par calcul : `hist.txt` (évolution), `champs_<k>.txt` et `instants.txt` (instantanés), `profil_u.txt`,
`profil_v.txt`, `divw.txt`, `resume.txt` (valeurs finales et temps par pas), `log.txt`.

### 4.2 Partie 3 : écrit et testé

| Fichier | Rôle |
|---|---|
| `src/lib/couple.idp` | un pas du schéma couplé (macro `PASCOUPLE`) : espace composite `[P2,P2,P1]`, LU UMFPACK, $-\varepsilon(p,q)$ avec $\varepsilon = 10^{-10}$ ; copie $u$ dans $w$ pour que `diag.idp` serve tel quel ; macro `PAS` qui choisit la méthode |
| `src/lib/chorin.idp` | ajout de la variante incrémentale (`-methode 2`) : $-\nabla p^n$ à l'étape 1, incrément $\varphi$ aux étapes 2 et 3 |
| `src/cavite.edp` | option `-methode 0` (CT), `1` (couplé), `2` (incrémental) ; mêmes sorties ; bilan d'énergie avec le terme de pression |
| `src/mms.edp` | solution manufacturée (2.4) : ordres en temps (`-mode 0`, $n = 64$, $\Delta t = 0{,}1$ à $0{,}00625$) et en espace (`-mode 1`, stationnaire, un maillage par exécution) |
| `src/bench.edp` | temps par pas (assemblage, étape 1 ou système couplé, étapes 2 et 3) et tailles des systèmes, pour CT–LU, CT–GMRES et couplé |
| `src/solveurs.edp` | GMRES préconditionné par blocs (Cahouet–Chabard) : produits matrice–vecteur pour $n = 16, 32, 64$ |
| `src/tests.edp` | ajouts : patch du couplé ($3\cdot10^{-11}$), divergence faible du couplé ($9\cdot10^{-12}$), état stationnaire de la variante incrémentale identique au couplé ($2\cdot10^{-12}$) |
| `scripts/plots.py` | figures `p3_*.png`, tableaux `results/tables/*.tex`, courbes du couplé ajoutées aux figures de la partie 2 |

### 4.3 Pièges FreeFem rencontrés
- GMRES donne `nan` si le résidu initial est nul (seconde composante au premier pas). Le code calcule d'abord le résidu et ne lance GMRES que s'il dépasse la tolérance ; critère d'arrêt absolu (`eps<0`).
- Une macro sans argument s'appelle sans parenthèses (`DIAGNOSTICS`, pas `DIAGNOSTICS()`), et elle s'arrête au premier `//`.
- Une `func string` qui renvoie un élément de `ARGV` plante (« Strange catch exception ») : lire l'option directement dans la boucle.
- `1 - vecteur` n'existe pas : écrire `v = 1; v -= m;`.
- Pour un espace composite, `x[]` est le vecteur complet.
- Les `func` compliquées évaluées à chaque point de quadrature rendent l'assemblage très lent : précalculer les seconds membres.

---

## 5. Calculs à lancer (par toi)

Depuis `Chorin-Temam/`. Un calcul terminé n'est pas relancé ; en cas d'échec, voir `results/<nom>/log.txt`.

### 5.1 Partie 2 (prêt)

| Commande | Question | Contenu | CPU estimé |
|---|---|---|---|
| `make tests` | – | tests unitaires | 4 s |
| `make infsup` | Q1 | $\beta_h$ pour `flags` = 0, 1, 3 ; maillages $n = 8$ | < 1 min |
| `make -j3 etape3` | Q2 | trois variantes de l'étape 3 ($Re = 100$, $n = 32$, $\Delta t = 0{,}02$) | 3 min |
| `make -j3 etude` | Q4, Q5, Q6 | $n = 32$, $Re = 100, 400, 1000$, quatre $\Delta t$ | 40 min |
| `make -j3 regul` | Q5 | couvercle régularisé, $Re = 100$, quatre $\Delta t$ | 5 min |
| `make -j3 fin` | Q3, Q4 | $n = 64$, $\Delta t = 0{,}01$, trois $Re$ | 45 min |
| `make -j3 maillage` | Q4 | $Re = 100$, $\Delta t = 0{,}01$, $n = 16, 32, 48, 64$ | 4 min après les deux précédentes |
| `make figures` | toutes | figures et tableaux | 1 min |

En une fois : `make -j3 partie2` (environ 1 h 30 de CPU, soit 40 min à trois en parallèle), puis `make figures`.

### 5.2 Partie 3 (prêt)

| Commande | Question | Contenu | CPU estimé |
|---|---|---|---|
| `make -j3 couple` | Q3, Q5, Q6, Q7 | couplé $n = 32$, $\Delta t = 0{,}04$ et $0{,}02$ ; $n = 64$, $\Delta t = 0{,}05$ ; trois $Re$ ; couvercle régularisé | 2 h |
| `make -j3 maillage3` | Q7 | couplé stationnaire, $Re = 100$, $n = 16, 32, 48, 64, 128$, $\Delta t = 0{,}5$ | 20 min |
| `make -j3 mms` | Q7 | ordres en temps et en espace, deux méthodes (14 calculs) | 20 min |
| `make solveurs` | Q9 | facultatif : préconditionneur par blocs | 2 min |
| `make -j3 incr` | conclusion | facultatif : variante incrémentale, $Re = 1000$, $n = 32$ | 10 min |
| `make bench` | Q8, Q9 | temps par pas, $n = 16$ à 128 : **seul sur la machine, après tout le reste** | 10 min |

En une fois : `make -j3 partie3` (tout sauf `bench`, environ 2 h 50 de CPU, soit 1 h à trois en parallèle), puis `make bench`, puis `make figures`.

**À me donner pour le rapport** : la sortie de `make figures`, `results/` et `figures/`.

---

## 6. Vérifications

| Test | Critère | État |
|---|---|---|
| Inégalité d'énergie du 2.6, $g = 0$, $\Delta t = 0{,}1$ ; 1 ; 10 | jamais violée | dans `tests.edp`, réussi |
| Poisson : somme du second membre | $<10^{-11}$ | idem |
| Projection : $\max\lvert(w-\Delta t\nabla p,\nabla q)\rvert$ | $<10^{-10}$ | idem |
| Paroi : $\lVert u^{n+1}\cdot n\rVert_\Gamma$ | $<10^{-12}$ | idem |
| GMRES et LU donnent la même solution | écart $<10^{-7}$ | idem |
| Solution manufacturée stationnaire, ordre en $\Delta t$ | entre 0,7 et 1,2 | idem |
| Bilan $P = D_{\text{visq}}+D_{\text{num}}$ au stationnaire | écart relatif $<10^{-3}$ | affiché par `make figures` |
| Patch du couplé : $u = (y^2,x^2)$, $p = x+y-1$ | erreur $<10^{-9}$ | dans `tests.edp`, réussi |
| Couplé : divergence faible | $<10^{-8}$ | dans `tests.edp`, réussi |
| Variante incrémentale : même état stationnaire que le couplé | écart $<10^{-6}$ | dans `tests.edp`, réussi |
| Ordres de la solution manufacturée | ceux du 2.4 ; 3, 2, 2 en espace pour le couplé | affichés par `make figures` |
| Couplé, $Re = 1000$ | $E\approx0{,}0445$ (Bruneau–Saad, via Notus) | tableau `validation_couple.tex` |

Ghia : `scripts/ghia.py` contient la table I (transcription en ligne, à contrôler dans l'article). La table II n'a pas été vérifiée : pour afficher les points sur $u_2$, créer `scripts/ghia_v.txt` (colonnes $x$, $Re = 100$, 400, 1000). Valeur suspecte à exclure : $v$ à $Re = 400$, $x = 0{,}9063$.

---

## 7. Plan du rapport

**Format** : simple et court, 10 à 11 pages, 10 figures, 7 petits tableaux. Les 17 questions sont traitées dans l'ordre de l'énoncé.

**Règles**
- Par question : réponse en 3 à 8 lignes, puis une figure ou un tableau si nécessaire.
- Par figure : citée dans le texte, légende complète (méthode, $Re$, $n$, $\Delta t$, sens des courbes), puis commentaire de 2 ou 3 phrases : ce qu'on voit, pourquoi, conclusion.
- Les commentaires sont rédigés **d'après tes résultats**. La colonne « À commenter » indique ce qu'il faudra regarder, pas la conclusion.
- Couleurs : bleu pour CT, orange pour le couplé, dégradé de bleus pour $Re$ ou $\Delta t$ ; symboles creux pour Ghia.

### 7.1 Couverture de l'énoncé

| Question | Réponse | Figure / tableau | Données | État |
|---|---|---|---|---|
| P1 Q1 | Helmholtz, rôle des étapes, équation de découpage | T1, F0 (schéma) | – | rédigée |
| P1 Q2 | Poisson, Neumann, compatibilité, couche limite | – | – | rédigée |
| P2 Q1 | maillage `flags=3`, P2/P1 | F1 | `infsup` | à rédiger |
| P2 Q2 | formes faibles, extrait de code, choix de l'étape 3, solveurs | T2 | `etape3`, `resume.txt` | à rédiger |
| P2 Q3 | champs et lignes de courant à $t = 1, 5, 10, 50$ | F2 | `fin` | à rédiger |
| P2 Q4 | influence de $Re$, $\Delta t$, $h$ | F3, F4, F5 | `fin`, `etude`, `maillage` | à rédiger |
| P2 Q5 | divergence de $w$ et de $u^{n+1}$ | F6, T3 | `etude`, `regul` | à rédiger |
| P2 Q6 | énergie cinétique | F7 | `etude` | à rédiger |
| P3 Q1 | formulation variationnelle (2.7) | – | – | à rédiger |
| P3 Q2 | P2/P1, inf-sup (renvoi à F1) | – | – | à rédiger |
| P3 Q3 | extrait de code, patch, comparaison à Ghia et Bruneau–Saad | F4 (courbes du couplé), T7 | `couple` | à rédiger |
| P3 Q4 | LU inexacte (2.8) | T4 | – | à rédiger |
| P3 Q5 | solutions des deux méthodes pour trois $Re$ | F8 | `fin`, `couple` | à rédiger |
| P3 Q6 | incompressibilité comparée | T3 (lignes du couplé) | `couple` | à rédiger |
| P3 Q7 | influence de $\Delta t$ et de $h$ pour chaque méthode | F9, F5 et F7 (courbes du couplé) | `mms`, `couple`, `maillage3` | à rédiger |
| P3 Q8 | temps de calcul, avantages et inconvénients | F10, T6 | `bench`, `mms` | à rédiger |
| P3 Q9 | complexité et stratégies | T4 (tailles), T5 | `bench`, `solveurs` | à rédiger |

### 7.2 Plan détaillé

- **Introduction et partie 1 (2 pages, rédigées)** : équations, notations ; Q1 avec T1 et F0 ; Q2.
- **Partie 2 (4 pages)** : une sous-section par question, comme dans le tableau 7.1.
- **Partie 3 (4 pages)** : idem. Q8 se termine par T6, Q9 par T5.
- **Conclusion (¼ page)** : coût, précision, recommandation ; une phrase sur la variante incrémentale, dont l'état stationnaire est celui du couplé.

### 7.3 Figures

| N° | Fichier | Légende | À commenter |
|---|---|---|---|
| **F0** | dans `rapport.tex` | Un pas de temps dans $L^2(\Omega)^2$ : l'étape 1 fait sortir de $H$, les étapes 2 et 3 y ramènent par projection orthogonale. | fait |
| **F1** | `q1_maillage.png` | Maillages `square(8,8)` : orientation par défaut (gauche, triangles à trois sommets au bord en orange) et `flags=3` (droite) ; $\beta_h^2$ de P2/P1 dans les titres. | Effet des triangles de coin ; choix retenu. |
| **F2** | `q3_champs.png` | CT, $Re = 400$, $n = 64$, $\Delta t = 0{,}01$. Haut : module de la vitesse et lignes de courant (gris : $\psi<0$, rouge : $\psi>0$). Bas : pression, échelle symlog. $t = 1, 5, 10$ et instant final. | Formation et déplacement du tourbillon, tourbillons de coin, pression aux coins supérieurs. |
| **F3** | `q4_reynolds.png` | Lignes de courant à l'instant final, CT, $n = 64$, $\Delta t = 0{,}01$, $Re = 100, 400, 1000$ ; point : centre du tourbillon (coordonnées et $\psi_{\min}$ dans les titres). | Position du centre (comparer à Ghia), taille des tourbillons secondaires. |
| **F4** | `q4_ghia.png` | Profils $u_1(0{,}5 ; y)$ et $u_2(x ; 0{,}5)$, $n = 64$, trois $Re$. Bleu : CT ($\Delta t = 0{,}01$) ; symboles : Ghia. Partie 3 : couplé ($\Delta t = 0{,}05$) en orange. | Accord avec Ghia selon $Re$ ; écart de CT ; le couplé passe-t-il par les points ? |
| **F5** | `q4_dt_h.png` | (a) $u_1(0{,}5 ; y)$ à $Re = 1000$, $n = 32$, quatre $\Delta t$, et Ghia. (b) $E(T)$ en fonction de $\Delta t$, trois $Re$ ; tirets : référence à $Re = 1000$. (c) $\min_y u_1(0{,}5 ; y)$ en fonction de $h$, $Re = 100$, $\Delta t = 0{,}01$. Partie 3 : couplé (orange) dans (b) et (c). | Sens de l'effet de $\Delta t$ ; le couplé dépend-il de $\Delta t$ ? plateau en $h$ pour CT ? |
| **F6** | `q5_divergence.png` | CT, $Re = 100$, $n = 32$. (a) $\lvert\nabla\cdot u^{n+1/2}\rvert$ à l'état final, $\Delta t = 0{,}01$, échelle log. (b) Divergence faible et divergence hors coins au cours du temps, pour $u^{n+1/2}$ et $u^{n+1}$. (c) $\lVert\nabla\cdot u^{n+1/2}\rVert$ hors coins en fonction de $\Delta t$, couvercles constant et régularisé, pente 3/4. | Où est la divergence (coins, parois) ? effet de l'étape 3 ; ordre observé et prédit (2.4). |
| **F7** | `q6_energie.png` | (a) $E(t)$, $n = 32$, $\Delta t = 0{,}005$, trois $Re$. (b) Démarrage en échelle log, avec la loi $0{,}33\sqrt{\nu t}$. (c) $Re = 1000$ : quatre $\Delta t$ et référence stationnaire. Partie 3 : couplé en orange. | Trois régimes ; temps d'établissement selon $Re$ ; énergie finale trop faible pour les grands $\Delta t$, et lien avec $D_{\text{num}}$. |
| **F8** | `p3_comparaison.png` | CT ($\Delta t = 0{,}01$) et couplé ($\Delta t = 0{,}05$), $n = 64$ ; une ligne par $Re$ (100, 400, 1000) : lignes de courant superposées, $\lvert u_{CT}-u_{\text{couplé}}\rvert$, pression sur l'axe $y = 0{,}5$. | Où sont les écarts (coins, couvercle, cœur du tourbillon) ? évolution avec $Re$. |
| **F9** | `p3_ordres.png` | (a) Solution manufacturée, $\nu = 0{,}1$, $n = 64$ : erreurs sur $u$ et $p$ en fonction de $\Delta t$, CT (bleu) et couplé (orange), pentes 1 et 3/4. (b) Erreurs en fonction de $h$ à l'état stationnaire : couplé, CT à $\Delta t = 0{,}01$ et $0{,}0025$, pentes 3 et 2. (c) Cavité, $n = 32$ : écart relatif de CT au couplé sur $E$ en fonction de $Re\,\Delta t$. | Ordres observés et prédits (2.4) ; plateau de CT fixé par $\Delta t$ ; les trois $Re$ se regroupent-ils ? |
| **F10** | `p3_couts.png` | (a) Temps par pas en fonction du nombre d'inconnues, $Re = 1000$, $\Delta t = 0{,}01$ : CT–LU, CT–GMRES, couplé ; pentes $N$ et $N^{3/2}$. (b) Répartition du temps d'un pas à $n = 64$. (c) Erreur de la solution manufacturée en fonction du temps CPU estimé (nombre de pas × temps par pas mesuré). | Quelle méthode gagne à $\Delta t$ égal ? à précision égale ? quelle étape domine ? |

### 7.4 Tableaux
- **T1** (fait) : les trois étapes.
- **T2** : variantes de l'étape 3 (`etape3.tex`), et dans le texte les solveurs retenus avec le temps par pas (`resume.txt`).
- **T3** : divergence faible, sur $\Omega$ et hors coins ; CT ($w$ et $u^{n+1}$), puis couplé en partie 3 ; couvercles constant et régularisé. Généré dans `results/tables/divergence.tex`.
- **T4** : systèmes linéaires des deux méthodes : taille, nnz, propriétés, solveur (`systemes.tex`).
- **T5** : complexité et stratégies : exposants mesurés (`complexite.tex`), itérations du préconditionneur par blocs (`solveurs.tex`) ; dans le texte, LU en $O(N^{3/2})$ en 2D et $O(N^2)$ en 3D, multigrille, Uzawa.
- **T6** : avantages et inconvénients des deux approches (rédigé à la main).
- **T7** : validation du couplé à $Re = 1000$ (`validation_couple.tex`).

---

## 8. Références

1. [Guermond, Minev, Shen, *An overview of projection methods for incompressible flows*, CMAME 195 (2006)](https://people.tamu.edu/~guermond/PUBLICATIONS/guermond_minev_shen_CMAME_2006.pdf)
2. Ghia, Ghia, Shin, *J. Comput. Phys.* 48 (1982) : [transcription de la table I](https://gist.github.com/ivan-pi/3e9326d18a366ffe6a8e5bfda6353219), [discussion de la valeur suspecte à Re = 400](https://www.cfd-online.com/Forums/main/88848-lid-driven-cavity-flow-re400-print.html)
3. Bruneau, Saad, *Computers & Fluids* 35 (2006) : [valeurs reprises par Notus](https://doc.notus-cfd.org/d3/d8c/group__doc__validation__driven__cavity.html)
4. À consulter, cités de mémoire : Chorin (1968), Temam (1969), Rannacher (1992), E et Liu (1995), Cahouet et Chabard (1988).
