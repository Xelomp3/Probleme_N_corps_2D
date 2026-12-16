#pragma once

#include <vector>
#include <iostream>
#include <string>
#include <Eigen/Dense>
#include <Eigen/Sparse>

#include "Parameter.h"
#include "Mesh.h"


class System
{
    private:

    // Les corps
    int _nb_corps;                  // Nombre de corps
    Eigen::Matrix2Xd _X;            // Positions (une colonne par corps)
    Eigen::Matrix2Xd _V;            // Vitesses
    Eigen::VectorXd _M;             // Masses
    Eigen::Matrix2Xd _A;            // Accélérations dues à la gravité
    vector<int> _triangle_corps;    // Triangle qui contient chaque corps (-1 si hors du maillage)

    // Les champs sur le maillage (une valeur par triangle)
    double _G;                      // Constante de gravitation
    Eigen::VectorXd _rho;           // Densité de masse
    Eigen::VectorXd _phi;           // Potentiel gravitationnel
    Eigen::Matrix2Xd _g;            // Champ de gravité g = -grad(phi)
    Eigen::VectorXd _phi_bord;      // Potentiel imposé au milieu de chaque arête de bord (0 pour les arêtes intérieures)

    // Solveur de Poisson : la matrice ne dépend que du maillage, on la factorise une seule fois
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> _solveur;

    // Champ qu'une masse unité crée sur elle-même dans chaque triangle (calculé seulement si besoin)
    Eigen::Matrix2Xd _champ_propre;
    vector<bool> _champ_propre_calcule;

    void construire_matrice(const Mesh& mesh);                                              // Assemble et factorise -lap
    Eigen::Vector2d champ_triangle(const Mesh& mesh, const Eigen::VectorXd& phi,
                                   const Eigen::VectorXd& phi_bord, int i) const;           // g = -grad(phi) dans le triangle i
    Eigen::Vector2d champ_propre(const Mesh& mesh, int t);                                  // Champ d'une masse unité sur elle-même dans t

    public:

    // Constructeur
    System(const Parameters& params, const Mesh& mesh);

    // Étapes du calcul de la gravité à un instant t
    int localiser(const Mesh& mesh, double x, double y) const;   // Triangle qui contient le point (x, y)
    void calculer_densite(const Mesh& mesh);                     // 1. Dépôt de masse
    void calculer_bord(const Mesh& mesh);                        // 2. Potentiel imposé sur le bord
    void resoudre_poisson(const Mesh& mesh);                     // 3. Résolution de lap(phi) = 4 pi G rho
    void calculer_champ(const Mesh& mesh);                       // 4. g = -grad(phi) dans chaque triangle
    void calculer_acceleration(const Mesh& mesh);                // 5. Accélération de chaque corps
    void calculer_gravite(const Mesh& mesh);                     // Enchaîne les 5 étapes

    // Getters
    int get_nb_corps() const;
    double phi(int i) const;                    // Valeur de phi dans le triangle i
    double phi_bord(int i_arete) const;         // Valeur de phi imposée sur l'arête de bord i_arete
    Eigen::Vector2d get_position(int p) const;
    Eigen::Vector2d get_vitesse(int p) const;
    Eigen::Vector2d get_acceleration(int p) const;
    Eigen::Matrix2Xd get_positions() const;      // Positions de tous les corps
    Eigen::Matrix2Xd get_vitesses() const;
    Eigen::Matrix2Xd get_accelerations() const;

    // Setters (utilisés par les schémas en temps)
    void set_positions(const Eigen::Matrix2Xd& X);
    void set_vitesses(const Eigen::Matrix2Xd& V);

    // Affichage
    void afficher(ostream& sortie = cout) const;

    // Sauvegarde des champs (champ_n.dat) et des corps (corps_n.dat) dans le dossier
    void sauvegarder(const Mesh& mesh, const string& dossier, int n) const;

    // Écrit une ligne "t x1 y1 x2 y2 ..." dans le fichier des positions
    void ecrire_positions(ostream& sortie, double t) const;

    // Invariants du problème continu (calculés à partir des corps, pas du maillage)
    double energie_cinetique() const;            // Ec = somme 1/2 m v^2
    double energie_potentielle() const;          // Ep = somme_{i<j} 2 G mi mj ln(rij)  (gravité 2D)
    Eigen::Vector2d quantite_mouvement() const;  // P = somme m v
    double moment_cinetique() const;             // Lz = somme m (x vy - y vx)
    Eigen::Vector2d centre_masse() const;        // xG = somme m x / somme m

    // Écrit une ligne "t Ec Ep E Px Py Lz xG yG" dans le fichier des invariants
    void ecrire_invariants(ostream& sortie, double t) const;
};
