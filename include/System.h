#pragma once

#include <vector>
#include <map>
#include <string>
#include <iostream>
#include <Eigen/Dense>
#include <Eigen/Sparse>

#include "Parameter.h"
#include "Mesh.h"

using namespace std;


class System
{
    private:

    // Les corps (une colonne par corps)
    int _nb_corps;
    double _G;
    Eigen::Matrix2Xd _X;            // Positions
    Eigen::Matrix2Xd _V;            // Vitesses
    Eigen::Matrix2Xd _A;            // Accélérations
    Eigen::VectorXd _M;             // Masses
    vector<int> _triangle_corps;    // Triangle où se trouve chaque corps (-1 si hors du maillage)
    Eigen::Matrix3Xd _lambda;       // Coordonnées barycentriques de chaque corps dans son triangle

    // Les champs (une valeur par triangle)
    Eigen::VectorXd _rho;           // Densité
    Eigen::VectorXd _phi;           // Potentiel
    Eigen::Matrix2Xd _g;            // Champ de gravité

    // Solveur direct d'Eigen pour K phi = b (K symétrique définie positive)
    Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> _solveur;

    // _champ_propre[(k, l)] = champ sur le noeud k créé par une masse 1 posée sur le noeud l
    map<pair<int, int>, Eigen::Vector2d> _champ_propre;


    void construire_matrice(const Mesh& mesh);

    // Où est un point dans le maillage ?
    Eigen::Vector3d coordonnees_barycentriques(const Mesh& mesh, int t, double x, double y) const;
    int localiser(const Mesh& mesh, double x, double y) const;

    // Les étapes du calcul de la gravité
    void deposer_masse(const Mesh& mesh, int noeud, double masse, Eigen::VectorXd& rho) const;
    void calculer_densite(const Mesh& mesh);
    Eigen::VectorXd calculer_bord(const Mesh& mesh, const Eigen::VectorXd& rho) const;
    Eigen::VectorXd resoudre_poisson(const Mesh& mesh, const Eigen::VectorXd& rho,
                                     const Eigen::VectorXd& phi_bord) const;
    Eigen::Matrix2Xd calculer_champ(const Mesh& mesh, const Eigen::VectorXd& phi,
                                    const Eigen::VectorXd& phi_bord) const;
    Eigen::Vector2d champ_noeud(const Mesh& mesh, const Eigen::Matrix2Xd& g, int noeud) const;
    void calculer_champ_propre(const Mesh& mesh, int l);
    void calculer_acceleration(const Mesh& mesh);

    public:

    System(const Parameters& params, const Mesh& mesh);

    // Calcule l'accélération de tous les corps à leur position actuelle
    void calculer_gravite(const Mesh& mesh);

    // Utilisés par les schémas en temps
    Eigen::Matrix2Xd get_positions() const;
    Eigen::Matrix2Xd get_vitesses() const;
    Eigen::Matrix2Xd get_accelerations() const;
    void set_positions(const Eigen::Matrix2Xd& X);
    void set_vitesses(const Eigen::Matrix2Xd& V);

    // Sorties
    void afficher() const;
    void sauvegarder(const Mesh& mesh, const string& dossier) const;
    void ecrire_positions(ostream& sortie, double t) const;
    void ecrire_invariants(ostream& sortie, double t) const;
};
