#pragma once

#include <string>
#include <Eigen/Dense>

using namespace std;


// Paramètres de la simulation, lus dans deux fichiers .toml :
//   - le fichier numérique : maillage, pas de temps, schéma en temps
//   - le fichier configuration : les corps et la constante G
class Parameters
{
    public:

    // Fichier numérique
    string mesh_file;                        // Fichier du maillage (Gmsh)
    double dt;                               // Pas de temps
    double t_final;                          // Temps final
    string time_scheme = "leapfrog";         // EulerExplicit, RK3, RK4 ou leapfrog

    // Fichier configuration
    double G = 1.0;                          // Constante de gravitation
    Eigen::Matrix2Xd X_0, V_0;               // Positions et vitesses initiales (une colonne par corps)
    Eigen::VectorXd M;                       // Masses

    // Déduits des deux fichiers
    int n_iterations;
    int n_bodies;
    string results_dir;                      // resultats/v2/<configuration>/<schéma en temps>

    void read_from_files(const string& fichier_numerique, const string& fichier_configuration);
    void print() const;
};
