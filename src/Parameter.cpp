#include "../include/Parameter.h"
#include <toml11/single_include/toml.hpp>
#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>

void Parameters::read_from_file( const std::string & filename )
{
    this->tomlfile = toml::parse(filename, toml::spec::v(1,1,0));

    // Récupère chaque paramètre
    if (this->tomlfile.contains("t_final")) {
        this->t_final = toml::find<double>(this->tomlfile, "t_final");
    }
    if (this->tomlfile.contains("dt")) {
        this->dt = toml::find<double>(this->tomlfile, "dt");
    }
    if (this->tomlfile.contains("output")) {
        this->output = toml::find<std::string>(this->tomlfile, "output");
    }
    if (this->tomlfile.contains("mode")) {
        this->mode = toml::find<std::string>(this->tomlfile, "mode");
    }
    if (this->tomlfile.contains("X_0")) {
        // Lecture en liste de paires (x, y), puis copie colonne par colonne
        auto X0_vec = toml::find<std::vector<std::array<double, 2>>>(this->tomlfile, "X_0");
        this->X_0.resize(2, X0_vec.size());
        for (std::size_t i = 0; i < X0_vec.size(); ++i) {
            this->X_0.col(i) << X0_vec[i][0], X0_vec[i][1];
        }
    }
    if (this->tomlfile.contains("V_0")) {
        // Lecture en liste de paires (x, y), puis copie colonne par colonne
        auto V0_vec = toml::find<std::vector<std::array<double, 2>>>(this->tomlfile, "V_0");
        this->V_0.resize(2, V0_vec.size());
        for (std::size_t i = 0; i < V0_vec.size(); ++i) {
            this->V_0.col(i) << V0_vec[i][0], V0_vec[i][1];
        }
    }
    if (this->tomlfile.contains("M_0")) {
            // toml11 ne lit pas directement un VectorXd : passage par un std::vector + Map
            std::vector<double> M0_vec = toml::find<std::vector<double>>(this->tomlfile, "M_0");
            this->M = Eigen::VectorXd::Map(M0_vec.data(), M0_vec.size() );
    }
    if (this->tomlfile.contains("mesh")) {
        this->mesh_file = toml::find<std::string>(this->tomlfile, "mesh");
    }
    if (this->tomlfile.contains("G")) {
        this->G = toml::find<double>(this->tomlfile, "G");
    }
    if (this->tomlfile.contains("results_dir")) {
        this->results_dir = toml::find<std::string>(this->tomlfile, "results_dir");
    }
    if (this->tomlfile.contains("time_scheme")) {
        this->time_scheme = toml::find<std::string>(this->tomlfile, "time_scheme");
    }
    if (this->tomlfile.contains("exact")) {
        this->save_exact = toml::find<bool>(this->tomlfile, "exact");
    }

    // Vérification de la cohérence des paramètres
    if (this->dt < 1e-12) {
        std::cerr << "dt ne peut pas être si petit ! " << this->dt << std::endl;
        exit(-2);
    }
    if (this->t_final < this->dt) {
        std::cerr << "t_final doit être >= dt ! " << this->t_final << std::endl;
        exit(-2);
    }
    if (this->mesh_file=="") {
        std::cerr << "Le fichier de maillage (mesh) doit être défini !" << std::endl;
        exit(-2);
    }
    if (this->X_0.size()==0) {
        std::cerr << "La condition initiale de position doit être définie !" << std::endl;
        exit(-2);
    }

    // Traitement des paramètres déduits :
    this->update_n_iterations();
    this->n_bodies = this->X_0.cols();

    if (this->output!="") {
        this->save_output = true;
    }
}

void Parameters::print( std::ostream & output ) const
{
    const std::string ligne_double = "# " + std::string(58, '=');
    const std::string ligne_simple = "# " + std::string(58, '-');

    // Sauvegarde du format du flux pour le restaurer à la fin
    const std::ios_base::fmtflags flags_init = output.flags();
    const std::streamsize prec_init = output.precision();

    output << ligne_double << "\n";
    output << "#   PARAMÈTRES DE LA SIMULATION\n";
    output << ligne_double << "\n";
    output << "#   Temps final          : " << this->t_final << "\n";
    output << "#   Pas de temps         : " << this->dt << "\n";
    output << "#   Nombre d'itérations  : " << this->n_iterations << "\n";
    output << "#   Schéma en temps      : " << this->time_scheme << "\n";
    output << "#   Mode                 : " << this->mode << "\n";
    output << "#   Maillage             : " << this->mesh_file << "\n";
    output << "#   Constante G          : " << this->G << "\n";
    output << "#   Dossier résultats    : " << this->results_dir << "\n";
    output << "#   Fichier de sortie    : "
           << (this->save_output ? this->output : "aucun") << "\n";

    output << ligne_simple << "\n";
    output << "#   CONDITIONS INITIALES (" << this->n_bodies << " corps)\n";
    output << ligne_simple << "\n";
    output << "#   Corps |        x |        y |       vx |       vy |    masse\n";
    output << "#   ------+----------+----------+----------+----------+---------\n";

    // Écrit une cellule du tableau, ou "-" si la donnée n'existe pas
    auto cellule = [&output](bool presente, double valeur) {
        output << " | " << std::setw(8);
        if (presente) output << valeur;
        else          output << "-";
    };

    output << std::fixed << std::setprecision(3);
    for (int i = 0; i < this->n_bodies; ++i) {
        const bool a_vitesse = this->V_0.cols() > i;
        const bool a_masse   = this->M.size() > i;

        output << "#   " << std::setw(5) << i + 1;
        cellule(true,      this->X_0(0, i));
        cellule(true,      this->X_0(1, i));
        cellule(a_vitesse, a_vitesse ? this->V_0(0, i) : 0.);
        cellule(a_vitesse, a_vitesse ? this->V_0(1, i) : 0.);
        cellule(a_masse,   a_masse   ? this->M(i)      : 0.);
        output << "\n";
    }
    output << ligne_double << std::endl;

    output.flags(flags_init);
    output.precision(prec_init);
}

void Parameters::update_n_iterations()
{
    this->n_iterations = int(std::ceil(this->t_final/this->dt));
    // Fait en sorte que le pas de temps tombe exactement sur le temps final
    this->dt = this->t_final / this->n_iterations;
}