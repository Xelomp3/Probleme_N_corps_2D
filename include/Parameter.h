/**
 * Une classe qui stocke les différents paramètres du code de calcul.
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
   double t_final;                      // Temps final
   double dt;                           // Pas de temps
   std::string output;                  // Nom du fichier de sortie 
   Eigen::Matrix2Xd X_0, V_0;           // Conditions initiales de position et de vitesse
   Eigen::VectorXd M;                   // Condition initiale de masse
   std::string mode;                    // Mode d'exécution
   bool save_exact;                     // Écrit aussi la solution exacte dans le fichier de sortie
   std::string mesh_file;               // Nom du fichier de maillage (Gmsh)
   double G = 1.0;                      // Constante de gravitation
   std::string results_dir = "resultats"; // Dossier où sont écrits les .dat


   std::string scheme_name;             // Nom du schéma de discrétisation
   std::string time_scheme = "EulerExplicit"; // Nom du schéma en temps (EulerExplicit ou RK3)

   // Attributs calculés automatiquement :
   int n_iterations;                    // Nombre d'itérations
   int n_bodies;                        // Nombre de corps
   bool save_output;                    // Enregistrement du fichier de sortie

   // Construit les paramètres à partir du nom de fichier
   void read_from_file( const std::string & filename );
   // Affiche le contenu de la classe vers l'output (par défaut : std::cout), comme par exemple un fichier.
   void print( std::ostream & output = std::cout ) const;

   // Doit être appelé pour mettre à jour le nombre d'itérations si dt ou t_final a été modifié
   void update_n_iterations();

   toml::value tomlfile;        // La structure de données lue par toML pour utilisation ultérieure
};

#endif