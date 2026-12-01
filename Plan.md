# TP4 : méthode de projection de Chorin–Temam, plan

**Organisation.** Ce fichier contient l'analyse, les choix, les calculs à lancer et le plan du rapport. Les calculs sont lancés par toi, sur ta machine. Le rapport sera rédigé ensuite, à partir de tes résultats.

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
| CT 1 | **GMRES + Jacobi** si $\nu\Delta t/h^2\le1$, sinon **LU UMFPACK** | $A$ est dominée par $M/\Delta t$ donc bien conditionnée : 0,02 à 0,05 s, contre 0,15 à 0,18 s pour la LU ($\Delta t\le0{,}01$) | CG : $A$ non symétrique. GMRES à grand $\Delta t$ : plus de gain |
| CT 2 | **LU UMFPACK factorisée une fois** | matrice constante : 0,7 ms par résolution | CG–Jacobi : 12 ms ($\kappa\sim h^{-2}$). CHOLMOD absent de ton FreeFem |
| CT 3 | **LU UMFPACK factorisée une fois** | matrice constante : 7 ms par composante | CG–Jacobi : temps égal. Condensation de masse impossible en P2 ($\int\varphi_{\text{sommet}} = 0$) |
| Couplé | **LU UMFPACK à chaque pas**, espace composite `[P2,P2,P1]` | robuste pour une matrice indéfinie : environ 1 s | assemblage par blocs : 1,3 à 1,8 s. MUMPS : temps comparable. CG : matrice indéfinie |

### Pas de temps, arrêt et indicateurs

- CT : $\Delta t\in\{0{,}04;\ 0{,}02;\ 0{,}01;\ 0{,}005\}$. Couplé : 0,02 pour la comparaison à $\Delta t$ égal, 0,05 pour les états stationnaires.
- $T = 20$, 50, 100 pour $Re = 100$, 400, 1000. Noter à la fin l'incrément $\lVert w^{n+1}-w^n\rVert/\Delta t$ : c'est lui qui dit si l'état est stationnaire.
- Divergence, pour $w$ et pour $u^{n+1}$ : faible $\lVert\Pi_h\nabla\cdot u\rVert$ ; élémentaire sur $\Omega$ ; élémentaire hors des deux carrés de côté 1/8 aux coins supérieurs.

---

## 4. Programmes à écrire

Aucun code n'est encore écrit. Arborescence prévue :

```
TP4/
├── Plan.md   Makefile
├── src/
│   ├── lib/      params.idp (TP3)  export.idp (TP2)  commun.idp  chorin.idp  couple.idp  diag.idp
│   ├── tests.edp      tests unitaires (section 6)
│   ├── infsup.edp     beta_h selon le maillage (repris de TP2/exo2_infsup.edp)
│   ├── cavite.edp     programme principal : -methode ct|couple -Re -n -dt -T -couvercle
│   ├── mms.edp        solution manufacturée : ordres en temps et en espace
│   └── bench.edp      temps de calcul par pas
├── scripts/plots.py
├── results/   figures/   rapport/
```

Pas de temps de Chorin–Temam :

```freefem
matrix A = vA(Uh, Uh, tgv=-1);                  // M/dt + nu K + C(u^n)
// b1 = M u1^n / dt + F1, valeurs de bord imposees ; idem b2
w1[] = A^-1*b1;  w2[] = A^-1*b2;                // etape 1
real[int] d = Dx*w1[]; real[int] d2 = Dy*w2[]; d += d2; d *= 1./dt;
p[] = L^-1*d;                                   // etape 2
real[int] r1 = Gx*p[]; r1 *= -dt; r1 .*= libre1;
real[int] e1 = Mn1^-1*r1; u1[] = w1[]; u1[] += e1;   // etape 3, idem u2
```

**Solution manufacturée** : $u = \cos t\,(\sin^2\pi x\sin2\pi y,\ -\sin2\pi x\sin^2\pi y)$, $p = \cos t\cos\pi x\sin\pi y$, $\nu = 0{,}1$. Le second membre $f$ est séparable en temps : on précalcule trois vecteurs au lieu de réassembler à chaque pas.

**Pièges FreeFem**
- GMRES donne `nan` si le résidu initial est nul : utiliser la LU au premier pas. Prendre `eps<0` (critère absolu).
- `1 - vecteur` n'existe pas. Une macro s'arrête au premier `//`.
- Pour un espace composite, `p[]` est le vecteur complet.
- Les `func` compliquées rendent l'assemblage très lent.

---

## 5. Calculs à lancer (par toi)

Les commandes existeront une fois le code écrit. Durées estimées à partir des prototypes.

| Ordre | Commande | Contenu | Durée | Sert à |
|---|---|---|---|---|
| 1 | `make tests` | tests de la section 6 | 1 min | à réussir avant la suite |
| 2 | `make infsup` | $\beta_h$ pour `flags` = 0, 1, 3 | 1 min | F1 |
| 3 | `make mms` | ordres en temps et en espace | 20 min | F8, F9 |
| 4 | `make etude` | $n = 32$, $Re = 100, 400, 1000$ : CT (4 $\Delta t$), couplé ($\Delta t = 0{,}02$) | 1 h 30 | F5, F6, T3 |
| 5 | `make regul` | couvercle régularisé, $Re = 100$, $n = 32$, CT (4 $\Delta t$) et couplé | 10 min | T3 |
| 6 | `make fin` | $n = 64$ : CT ($\Delta t = 0{,}01$), couplé ($\Delta t = 0{,}05$), les trois $Re$ | 2 h 15 | F2, F3, F4, F7 |
| 7 | `make maillage` | $Re = 100$, $n = 16, 32, 64$ ; référence couplée $n = 128$, $\Delta t = 0{,}5$ | 20 min | F5 |
| 8 | `make bench` | temps par pas, $n = 16$ à 128, **seul sur la machine** | 15 min | F9, T2, T5 |
| 9 | `make figures` | toutes les figures | 1 min | rapport |

Les lignes 4 à 7 peuvent tourner en parallèle (3 processus au plus). **À me donner pour le rapport** : `results/`, `figures/` et les messages d'erreur éventuels.

---

## 6. Vérifications

| Test | Critère |
|---|---|
| Patch du couplé : $u = (y^2,x^2)$, $p = x+y-1$ | erreur $<10^{-9}$ |
| Inégalité d'énergie du 2.6, $g = 0$, $\Delta t = 0{,}1$ ; 1 ; 10 | jamais violée |
| Poisson : somme du second membre | $<10^{-12}$ |
| Couplé : divergence faible | $<10^{-8}$ |
| GMRES et LU donnent la même solution | écart $<10^{-7}$ |
| Ordres de la solution manufacturée | ceux du 2.4 ; 3, 2, 2 en espace pour le couplé |
| Bilan $P = D_{\text{visq}}+D_{\text{num}}$ au stationnaire | écart relatif $<10^{-3}$ |
| Couplé, $Re = 1000$ | $E\approx0{,}0445$ (Bruneau–Saad, via Notus) |

Profils de Ghia : recopier les tables de l'article. La table I est transcrite en ligne (référence [2]), mais je n'ai pas pu vérifier la table II. Valeurs suspectes à exclure : $u$ à $Re = 3200$, $y = 0{,}4531$ ; $v$ à $Re = 400$, $x = 0{,}9063$.

---

## 7. Plan du rapport

**Format** : simple et court, 8 à 10 pages, 9 figures, 5 petits tableaux. Les 17 questions sont traitées dans l'ordre de l'énoncé.

**Règles**
- Par question : réponse en 3 à 8 lignes, puis une figure ou un tableau si nécessaire.
- Par figure : citée dans le texte, légende complète (méthode, $Re$, $n$, $\Delta t$, sens des courbes), puis commentaire de 2 ou 3 phrases : ce qu'on voit, pourquoi, conclusion.
- Les commentaires seront rédigés **d'après tes résultats**. La colonne « À commenter » indique ce qu'il faudra regarder, pas la conclusion.

### Introduction (¼ page)
Objectif, cavité, $Re = 1/\nu$, les deux méthodes, outils.

### 1. Méthode de projection (1 page)
- **Q1.** Helmholtz en 4 lignes et tableau **T1** des trois étapes (2.1).
- **Q2.** Poisson, Neumann, compatibilité, remarque sur $\partial_n p = 0$ (2.2).

### 2. Mise en œuvre (4 pages)
- **Q1.** Maillage et espaces (4 lignes) : F1.
- **Q2.** Trois formes faibles, extrait de code, tableau **T2** des solveurs.
- **Q3.** Champs à différents instants : F2.
- **Q4.** Influence de $Re$ (F3, F4), de $\Delta t$ et de $h$ (F5).
- **Q5.** Divergence : tableau **T3**, partie CT.
- **Q6.** Énergie cinétique : F6.

### 3. Comparaison avec le couplé (4 pages)
- **Q1.** Formulation variationnelle (2.7).
- **Q2.** P2/P1 et inf-sup (3 lignes).
- **Q3.** Extrait de code, validation par le patch et par Ghia (renvoi à F4).
- **Q4.** LU inexacte (5 lignes) et tableau **T4** des systèmes (2.8).
- **Q5.** Solutions des deux méthodes : F7.
- **Q6.** Incompressibilité : T3, comparaison des deux méthodes.
- **Q7.** Influence de $\Delta t$ et de $h$ : F8, renvoi à F5.
- **Q8.** Temps de calcul, avantages et inconvénients : F9 et 5 lignes.
- **Q9.** Complexité et stratégies : tableau **T5** (exposants mesurés ; LU en $O(N^{3/2})$ en 2D et $O(N^2)$ en 3D ; GMRES, multigrille, Cahouet–Chabard, Uzawa).

### Conclusion (¼ page)
Trois points : coût, précision, recommandation. Une phrase de perspective sur la variante incrémentale (ajouter $\nabla p^n$ à l'étape 1), dont l'état stationnaire est celui du couplé.

### Figures

| N° | Légende | À commenter |
|---|---|---|
| **F1** | Maillages `square(8,8)` : orientation par défaut (gauche, triangles ayant leurs trois sommets au bord en orange) et `flags=3` (droite). $\beta_h^2$ indiqué pour chacun. | Effet des triangles de coin sur $\beta_h$ ; choix retenu. |
| **F2** | CT, $Re = 400$, $n = 64$, $\Delta t = 0{,}01$. Haut : module de la vitesse et lignes de courant. Bas : pression (échelle symlog). $t = 1, 5, 10, 50$. | Formation et déplacement du tourbillon, tourbillons de coin, pression aux coins. |
| **F3** | Lignes de courant à $t = T$, CT, $n = 64$, $\Delta t = 0{,}01$, $Re = 100, 400, 1000$. Gris : $\psi<0$ ; rouge : $\psi>0$ ; point : centre du tourbillon. | Position du centre, taille des tourbillons secondaires. |
| **F4** | Profils $u_1(0{,}5 ; y)$ et $u_2(x ; 0{,}5)$ pour les trois $Re$, $n = 64$. Bleu : CT ($\Delta t = 0{,}01$) ; orange : couplé ($\Delta t = 0{,}05$) ; symboles : Ghia. | Accord avec Ghia selon $Re$ ; écart de CT. |
| **F5** | (a) Écart relatif de CT au couplé sur $E(T)$ en fonction de $Re\,\Delta t$, $n = 32$, une courbe par $Re$, pente 1 en tirets. (b) Erreur sur $u_1$ en fonction de $h$, $Re = 100$, CT ($\Delta t = 0{,}01$) et couplé ; référence couplée $n = 128$. | Les courbes de (a) se regroupent-elles ? Ordre ? Plateau de CT en (b) ? |
| **F6** | (a) $E(t)$, $n = 32$, $\Delta t = 0{,}02$, trois $Re$ : CT (bleu), couplé (orange) ; tirets gris : loi de Rayleigh. (b) $Re = 1000$ : CT pour les quatre $\Delta t$ et couplé. | Démarrage, saturation, effet de $\Delta t$, lien avec $D_{\text{num}}$. |
| **F7** | CT ($\Delta t = 0{,}01$) et couplé ($\Delta t = 0{,}05$), $n = 64$, $Re = 100$ (haut) et 1000 (bas) : lignes de courant superposées, $\lvert u_{CT}-u_{\text{couplé}}\rvert$, pression sur l'axe $y = 0{,}5$. | Où sont les écarts (coins, couvercle, cœur) ? Évolution avec $Re$. |
| **F8** | Solution manufacturée, $\nu = 0{,}1$. (a) Erreurs en fonction de $\Delta t$ : $u$ et $p$ en $L^2$, CT (bleu) et couplé (orange), pentes 1 et 3/4. (b) Erreurs en fonction de $h$. | Ordres observés et prédits (2.4) ; niveau d'erreur de chaque méthode. |
| **F9** | (a) Temps par pas en fonction du nombre d'inconnues : CT–LU, CT–GMRES, couplé. (b) Erreur de la solution manufacturée en fonction du temps CPU total. | Quelle méthode gagne à $\Delta t$ égal ? à précision égale ? |

### Tableaux
- **T1** : les trois étapes. **T2** : solveurs et temps mesurés. **T4** : systèmes linéaires.
- **T3** : divergence faible, élémentaire et hors coins ; CT ($w$ et $u^{n+1}$) et couplé ; couvercles constant et régularisé.
- **T5** : complexité et stratégies.

---

## 8. Références

1. [Guermond, Minev, Shen, *An overview of projection methods for incompressible flows*, CMAME 195 (2006)](https://people.tamu.edu/~guermond/PUBLICATIONS/guermond_minev_shen_CMAME_2006.pdf)
2. Ghia, Ghia, Shin, *J. Comput. Phys.* 48 (1982) : [transcription de la table I](https://gist.github.com/ivan-pi/3e9326d18a366ffe6a8e5bfda6353219), [discussion de la valeur suspecte à Re = 400](https://www.cfd-online.com/Forums/main/88848-lid-driven-cavity-flow-re400-print.html)
3. Bruneau, Saad, *Computers & Fluids* 35 (2006) : [valeurs reprises par Notus](https://doc.notus-cfd.org/d3/d8c/group__doc__validation__driven__cavity.html)
4. À consulter, cités de mémoire : Chorin (1968), Temam (1969), Rannacher (1992), E et Liu (1995), Cahouet et Chabard (1988).
