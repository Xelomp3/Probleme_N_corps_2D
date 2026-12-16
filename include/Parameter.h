/**
 * Une classe qui stocke les différents paramètres du code de calcul.
 * Ils sont lus dans deux fichiers .toml :
 *   - le fichier numérique     : maillage en espace et en temps (mesh, dt, durée, schéma en temps)
 *   - le fichier configuration : le système physique (G, corps, période caractéristique)
**/

#ifndef _PARAMETERS_H
#define _PARAMETERS_H

#include <string>
#include <iostream>
#include <Eigen/Dense>
#include <toml11/single_include/toml.hpp>

class Parameters
{
   public:
   // --- Fichier numérique (espace-temps) ---
   std::string mesh_file;               // Nom du fichier de maillage (Gmsh)
   double dt;                           // Pas de temps
   double t_final;                      // Temps final (donné, ou n_periodes * periode)
   double n_periodes = 0.0;             // Durée en nombre de périodes (0 si t_final est donné)
   std::string time_scheme = "EulerExplicit"; // Nom du schéma en temps (EulerExplicit, RK3, RK4 ou leapfrog)

   // --- Fichier configuration (système physique) ---
   std::string nom;                     // Nom de la configuration (nom du fichier sans extension)
   double G = 1.0;                      // Constante de gravitation
   double periode = 0.0;                // Temps caractéristique du système (0 si non donné)
   Eigen::Matrix2Xd X_0, V_0;           // Conditions initiales de position et de vitesse
   Eigen::VectorXd M;                   // Condition initiale de masse

   std::string scheme_name = "Centered"; // Nom du schéma pour le flux de Poisson (Centered)

   // Attributs calculés automatiquement :
   std::string results_dir;             // Dossier où sont écrits les .dat : resultats/<nom>/<schéma>
   int n_iterations;                    // Nombre d'itérations
   int n_bodies;                        // Nombre de corps

   // Construit les paramètres à partir des deux fichiers
   void read_from_files( const std::string & fichier_numerique, const std::string & fichier_configuration );
   // Affiche le contenu de la classe vers l'output (par défaut : std::cout), comme par exemple un fichier.
   void print( std::ostream & output = std::cout ) const;

   // Doit être appelé pour mettre à jour le nombre d'itérations si dt ou t_final a été modifié
   void update_n_iterations();

   toml::value toml_numerique;          // Les structures de données lues par toML pour utilisation ultérieure
   toml::value toml_configuration;
};

#endif
