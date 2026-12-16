# Problème à N corps 2D : méthode Particle-Mesh

Simulation en C++ d'un système isolé de N corps en 2D soumis à la gravitation, avec la méthode Particle-Mesh. Le potentiel est calculé sur un maillage triangulaire par volumes finis, puis appliqué à chaque corps.

<p align="center">
  <img src="figures/systeme_solaire/RK4/animation.gif" width="500" alt="Animation de la configuration systeme solaire">
</p>

## Description du problème

On suit $N$ corps ponctuels de masses $m_i$, de positions $\mathbf{x}_i(t)$ et de vitesses $\mathbf{v}_i(t)$ dans le plan. Chaque corps n'est soumis qu'à la gravité créée par les autres :

$$
\frac{d\mathbf{x}_i}{dt} = \mathbf{v}_i, \qquad
\frac{d\mathbf{v}_i}{dt} = \mathbf{g}(\mathbf{x}_i) = -\nabla\phi(\mathbf{x}_i), \qquad i = 1, \dots, N
$$

Le potentiel $\phi$ est relié à la densité de masse $\rho$ par l'équation de Poisson :

$$
\Delta\phi = 4\pi G\rho, \qquad \rho(\mathbf{x}) = \sum_{i=1}^{N} m_i\,\delta(\mathbf{x} - \mathbf{x}_i)
$$

<p align="center">
  <img src="figures/binaire/potentiel_0.png" width="500" alt="Potentiel gravitationnel d'un système binaire">
  <br><em>Potentiel φ calculé sur le maillage pour le système binaire à t = 0.</em>
</p>

En 2D, la solution de cette équation pour une masse ponctuelle $m$ est

$$
\phi(r) = 2Gm\ln r
$$

La force entre deux corps vaut donc

$$
\|\mathbf{F}_{ij}\| = \frac{2G\,m_i m_j}{r_{ij}}
$$

Elle décroît en $1/r$ (en $1/r^2$ en 3D). Sur une orbite circulaire, la vitesse ne dépend donc pas du rayon, et les périodes simulées diffèrent de celles du système réel.

Le système est isolé : il ne subit aucune force extérieure, et loin des corps le potentiel est celui de la masse totale. Le calcul se fait sur le carré $[-5, 5]^2$, avec des conditions au bord qui reproduisent ce comportement.

Le problème continu conserve l'énergie, la quantité de mouvement et le moment cinétique :

$$
E = \sum_i \frac{1}{2} m_i \|\mathbf{v}_i\|^2 + \sum_{i<j} 2G\,m_i m_j \ln r_{ij}, \qquad
\mathbf{P} = \sum_i m_i \mathbf{v}_i, \qquad
L_z = \sum_i m_i \,(x_i v_{y,i} - y_i v_{x,i})
$$

Comme $\mathbf{P}$ est constant, le centre de masse se déplace en ligne droite à vitesse constante. Le code calcule ces quantités à chaque pas de temps à partir des corps (sans passer par le maillage), ce qui permet de comparer la précision des schémas.

<p align="center">
  <img src="figures/binaire/comparaison_invariants.png" width="800" alt="Comparaison des invariants selon le schéma en temps">
  <br><em>Écart des invariants au cours du temps pour le système binaire : Euler explicite dérive, RK3, RK4 et leapfrog restent proches de 0.</em>
</p>

La somme directe des forces sur toutes les paires coûte de l'ordre de $N^2$ opérations par pas de temps. Avec la méthode Particle-Mesh, une seule équation de Poisson sur le maillage donne le champ de tous les corps à la fois, et on lit ensuite ce champ à la position de chaque corps.

## Discrétisation par volumes finis

Le domaine est découpé en triangles $T_i$ d'aire $|T_i|$ et de centre $\mathbf{c}_i$ (le barycentre). L'inconnue est une valeur $\phi_i$ par triangle. On intègre l'équation de Poisson sur chaque triangle et on applique le théorème de la divergence :

$$
\int_{T_i} \Delta\phi \, dx = \sum_{\sigma \subset \partial T_i} \int_\sigma \nabla\phi\cdot\mathbf{n}_\sigma \, ds = 4\pi G \rho_i |T_i|
$$

où $\mathbf{n}_\sigma$ est la normale sortante à l'arête $\sigma$ et $\rho_i$ la densité, constante sur $T_i$.

Le flux à travers une arête $\sigma$ de longueur $|\sigma|$, entre les triangles $T_i$ et $T_j$, est approché par un flux à deux points (schéma `Centered`) :

$$
\int_\sigma \nabla\phi\cdot\mathbf{n}_\sigma \, ds \approx |\sigma| \, \frac{\phi_j - \phi_i}{d_\sigma}, \qquad d_\sigma = (\mathbf{c}_j - \mathbf{c}_i)\cdot\mathbf{n}_\sigma
$$

On obtient un système linéaire $K\phi = b$ avec une ligne par triangle. La matrice $K$ est symétrique définie positive et ne dépend que du maillage : elle est factorisée une seule fois au début (`SimplicialLDLT` d'Eigen), puis chaque pas de temps ne demande qu'une résolution.

Pour construire la densité, la masse d'un corps est d'abord partagée entre les 3 sommets de son triangle avec ses coordonnées barycentriques $\lambda_k$. La part du sommet $k$ est ensuite répartie sur les triangles qui l'entourent, proportionnellement à leur aire :

$$
\rho_T \mathrel{+}= \frac{m_p \, \lambda_k}{3 \, |A_k|}
$$

où $|A_k|$ est la somme des aires des triangles autour du sommet $k$. La masse totale est conservée et la densité varie continûment quand le corps passe d'un triangle à l'autre.

Le champ est ensuite calculé dans chaque triangle par la formule de Green-Gauss, avec sur chaque arête la moyenne de $\phi$ des deux côtés :

$$
\mathbf{g}_i = -\frac{1}{|T_i|} \sum_{\sigma \subset \partial T_i} \phi_\sigma \, |\sigma| \, \mathbf{n}_\sigma
$$



## Conditions aux limites

Le système est isolé, mais le calcul se fait sur un domaine borné. On impose donc sur chaque arête de bord $\sigma$ une condition de Dirichlet : la valeur au milieu $\mathbf{x}_\sigma$ de l'arête est le potentiel créé dans le vide par toute la masse du maillage,

$$
\phi(\mathbf{x}_\sigma) = \sum_T 2G \, \rho_T |T| \, \ln \|\mathbf{x}_\sigma - \mathbf{c}_T\|
$$

Ces valeurs sont recalculées à chaque pas de temps, puisque les corps bougent. Dans le flux d'une arête de bord, $\phi_j$ est remplacé par cette valeur et $d_\sigma$ devient la distance du centre du triangle au milieu de l'arête. Ce terme passe au second membre, donc la matrice $K$ ne change pas.

Les corps n'ont pas de condition au bord : un corps qui sort du maillage n'est plus compté dans la densité, et le programme affiche un avertissement.

## Conditions initiales

Les conditions initiales sont dans le fichier de configuration `.toml` :

- `M_0` : la masse de chaque corps ;
- `X_0` : la position initiale $[x, y]$ de chaque corps ;
- `V_0` : la vitesse initiale $[v_x, v_y]$ de chaque corps ;
- `G` : la constante de gravitation ;
- `periode` : la période caractéristique du système, qui fixe la durée simulée avec `n_periodes`.

Dans les configurations fournies, sauf `test`, le centre de masse est placé à l'origine et la quantité de mouvement totale est nulle (aux arrondis des données près), pour que le système reste au milieu du domaine.

## Calcul de la gravité, étape par étape

À chaque évaluation de la gravité, `System` enchaîne :

1. Dépôt de masse : chaque corps est localisé dans un triangle, et sa masse est répartie sur les triangles voisins avec ses coordonnées barycentriques. On obtient une densité ρ constante par triangle.
2. Conditions au bord : le système est isolé, donc au milieu de chaque arête de bord on impose le potentiel créé par toute la masse du domaine.
3. Poisson : on résout Δφ = 4πGρ par volumes finis avec un flux à deux points. La matrice ne dépend que du maillage, elle est factorisée une seule fois (LDLᵀ creuse d'Eigen).
4. Champ : g = −∇φ est calculé dans chaque triangle, puis moyenné aux nœuds.
5. Accélération : le champ est interpolé à la position de chaque corps, avec les mêmes poids que pour le dépôt. On retire le champ qu'un corps crée sur lui-même à cause du maillage.

Les positions et vitesses sont ensuite avancées par l'un des schémas en temps : Euler explicite, RK3, RK4 ou leapfrog.

## Structure du projet

```
.
├── src/   # Main, Parameter, Mesh, Scheme, System, TimeScheme
├── include/   # En-têtes
├── inputs/
│   ├── numerique/  # Maillage et pas de temps
│   ├── configurations/   # Systèmes physiques 
│   └── maillages/   # Maillages Gmsh du carré [-5, 5]²
├── gnuplot/   # Scripts de tracé
├── resultats/     # Résultats de la simulation (.dat)
├── figures/    # Images et animations
├── libraries/   # Eigen et toml11
├── CMakeLists.txt
├── README.md
└── GIT_GID.md
```

Le rôle des classes :

- `Parameters` lit les deux fichiers `.toml`.
- `Mesh` lit le maillage Gmsh et construit les triangles, les arêtes et les nœuds.
- `Scheme` donne le flux à travers une arête pour Poisson. Seul `Centered` est implémenté pour l'instant, mais `Scheme` est une classe abstraite : un autre flux s'ajoute en écrivant une nouvelle classe fille.
- `System` contient les corps et les champs sur le maillage, enchaîne les 5 étapes ci-dessus et calcule les invariants.
- `TimeScheme` fait avancer le système d'un pas de temps (Euler explicite, RK3, RK4 et leapfrog).

## Compilation

Eigen et toml11 doivent être dans `libraries/eigen` et `libraries/toml/toml11`.

```bash
rm -rf build
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release   # ou Debug
cmake --build build -j 4
```

L'exécutable `nbody` est placé à la racine du projet.

## Exécution

Le programme se lance depuis la racine du projet avec deux fichiers en argument : la discrétisation (maillage, pas de temps, schémas), puis le système physique.

```bash
./nbody inputs/numerique/moyen.toml inputs/configurations/binaire.toml
```

Les configurations fournies sont `binaire`, `terre_lune`, `etoile_planete`, `lagrange`, `troyen`, `anneau`, `systeme_solaire` et `test`. La durée simulée vaut `n_periodes` fois la période indiquée dans la configuration, sauf si `t_final` est donné.

<p align="center">
  <img src="figures/anneau/RK4/animation.gif" width="400" alt="Animation de la configuration en anneau">
  <img src="figures/lagrange/RK4/animation.gif" width="400" alt="Animation de la configuration de Lagrange">
  <br><em>Mouvement des corps pour la configuration en anneau (à gauche) et pour trois corps en triangle équilatéral (à droite).</em>
</p>

Les résultats sont écrits dans `resultats/<configuration>/<schéma en temps>/` :

- `maillage.dat` : le maillage ;
- `positions.dat` : une ligne `t x1 y1 x2 y2 ...` par pas de temps ;
- `invariants.dat` : une ligne `t Ec Ep E Px Py Lz xG yG` par pas de temps ;
- `champ_0.dat`, `corps_0.dat`, `triangles_0.dat` : potentiel, champ et corps à t = 0.

## Visualisation

Les scripts se lancent depuis la racine du projet. Ils lisent un dossier de `resultats/` et écrivent dans le dossier correspondant de `figures/`.

```bash
gnuplot -e "dossier='resultats/binaire/leapfrog'" gnuplot/trajectoires.gp
gnuplot -e "dossier='resultats/binaire/leapfrog'; saut=5" gnuplot/animation.gp
gnuplot -e "dossier='resultats/binaire/leapfrog'" gnuplot/invariants.gp
gnuplot -e "config='binaire'" gnuplot/comparaison_invariants.gp
gnuplot gnuplot/potentiel.gp
gnuplot gnuplot/norme_champ.gp
gnuplot gnuplot/vecteurs_champ.gp
```

`animation.gp` produit un gif des corps en mouvement. `comparaison_invariants.gp` superpose, pour les quatre schémas en temps, les écarts d'énergie, de moment cinétique et de quantité de mouvement.

## Auteur

PIGEAT Alexis
