# Problème à N corps 2D : méthode Particle-Mesh

Simulation en C++ d'un système isolé de N corps en 2D soumis à la gravitation, avec la méthode **Particle-Mesh (PM)**.

## Principe

À chaque pas de temps :

1. **Dépôt de masse** : la masse des particules est projetée sur une grille cartésienne pour obtenir la densité ρ.
2. **Résolution de Poisson** : on résout ΔΦ = 4πGρ sur la grille par volumes finis.
3. **Champ de gravité** : on calcule **g** = −∇Φ aux nœuds de la grille.
4. **Interpolation** : le champ est interpolé à la position de chaque particule.
5. **Intégration temporelle** : les vitesses et les positions des particules sont mises à jour.

Le système est **isolé** : les conditions aux limites sont choisies en conséquence.

## Structure du projet

```
.
├── src/          # Sources C++
├── include/      # En-têtes
├── libraries/
    ├── toml/    
    ├── eigen/
├── inputs/       # Fichiers .toml utilisés
├── CMakeLists.txt
└── README.md
```

## Compilation

```bash
mkdir build && cd build
cmake ..
make
```

## Exécution

```bash
./nbody
```

## Visualisation

La simulation produit un rendu animé des N corps en mouvement.

## Auteur

PIGEAT Alexis
