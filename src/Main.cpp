#include <iostream>
#include <fstream>
#include <string>
#include <filesystem>

#include "../include/Parameter.h"
#include "../include/Mesh.h"
#include "../include/System.h"
#include "../include/TimeScheme.h"

using namespace std;



int main(int argc, char ** argv)
{
    if (argc != 3)
    {
        cerr << "usage : " << argv[0] << " <numerique.toml> <configuration.toml>" << endl;
        return 1;
    }

    // Lecture des données
    Parameters params;
    params.read_from_files(argv[1], argv[2]);
    params.print();

    Mesh mesh(params.mesh_file);
    cout << "# Triangles        : " << mesh.get_nb_triangles() << endl;

    // État initial
    System system(params, mesh);
    system.calculer_gravite(mesh);
    cout << "# État initial" << endl;
    system.afficher();

    // Fichiers de sortie
    filesystem::create_directories(params.results_dir);
    mesh.sauvegarder(params.results_dir + "/maillage.dat");
    system.sauvegarder(mesh, params.results_dir);

    ofstream fichier_positions(params.results_dir + "/positions.dat");
    ofstream fichier_invariants(params.results_dir + "/invariants.dat");
    fichier_positions  << "# t x1 y1 x2 y2 ...\n";
    fichier_invariants << "# t Ec Ep E Px Py Lz xG yG\n";
    system.ecrire_positions(fichier_positions, 0.0);
    system.ecrire_invariants(fichier_invariants, 0.0);

    // Boucle en temps
    TimeScheme * schema = get_time_scheme(params.time_scheme);

    for (int n = 1; n <= params.n_iterations; ++n)
    {
        schema->avancer(system, mesh, params.dt);
        system.ecrire_positions(fichier_positions, n * params.dt);
        system.ecrire_invariants(fichier_invariants, n * params.dt);
    }

    delete schema;

    // État final (on recalcule la gravité aux dernières positions)
    system.calculer_gravite(mesh);
    cout << "# État final" << endl;
    system.afficher();

    return 0;
}
