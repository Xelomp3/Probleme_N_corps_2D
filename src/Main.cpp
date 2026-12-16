#include "../include/Parameter.h"
#include "../include/Mesh.h"
#include "../include/System.h"
#include "../include/TimeScheme.h"

#include <string>
#include <iostream>
#include <filesystem>
#include <fstream>


using namespace std;



int main( int argc, char ** argv )
{
	// Arguments du programme
	if (argc!=3) 
	{
		cerr << "usage: " << argv[0] << " <numerique.toml> <configuration.toml>" << endl;
		cerr << "  ex : " << argv[0] << " inputs/numerique/moyen.toml inputs/configurations/binaire.toml" << endl;
		exit(-1);
	}
	const string fichier_numerique     = argv[1];   // Maillage en espace et en temps
	const string fichier_configuration = argv[2];   // Système physique (corps, G)


	// Lecture des paramètres
	Parameters params;
	params.read_from_files( fichier_numerique, fichier_configuration );
    params.print(); 

	// Lecture du maillage
	Mesh mesh(params.mesh_file);
	cout << "# Maillage : " << mesh.get_nb_nodes() << " noeuds, "
	     << mesh.get_nb_triangles() << " triangles, "
	     << mesh.get_nb_edges() << " arêtes" << endl;

	// Création du système et calcul de la gravité à t = 0
	System system(params, mesh);
	system.calculer_gravite(mesh);
	system.afficher();

	// Sauvegarde de l'état initial pour gnuplot
	filesystem::create_directories(params.results_dir);
	mesh.sauvegarder(params.results_dir + "/maillage.dat");
	system.sauvegarder(mesh, params.results_dir, 0);

	// Fichier des positions : une ligne par pas de temps
	ofstream fichier_positions(params.results_dir + "/positions.dat");
	fichier_positions << "# t x1 y1 x2 y2 ...\n";
	system.ecrire_positions(fichier_positions, 0.0);

	// Fichier des invariants : une ligne par pas de temps
	ofstream fichier_invariants(params.results_dir + "/invariants.dat");
	fichier_invariants << "# t Ec Ep E Px Py Lz xG yG\n";
	system.ecrire_invariants(fichier_invariants, 0.0);

	// Boucle en temps
	TimeScheme * schema = get_time_scheme(params);

	for (int n = 1; n <= params.n_iterations; ++n)
	{
		schema->avancer(system, mesh, params.dt);
		system.ecrire_positions(fichier_positions, n * params.dt);
		system.ecrire_invariants(fichier_invariants, n * params.dt);
	}

	// Gravité aux positions finales (pour l'affichage)
	system.calculer_gravite(mesh);
	cout << "# État final (t = " << params.t_final << ")" << endl;
	system.afficher();

	delete schema;

	cout << "# Résultats écrits dans " << params.results_dir << "/" << endl;

	return 0;
}
