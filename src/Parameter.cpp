#include "../include/Parameter.h"
#include <toml11/single_include/toml.hpp>
#include <iostream>
#include <vector>
#include <set>
#include <array>
#include <cmath>
#include <iomanip>
#include <filesystem>


// Arrête le programme si le fichier contient une clé non prévue
// (par exemple dt dans la configuration au lieu du fichier numérique)
static void verifier_cles( const toml::value & fichier, const std::set<std::string> & cles_valides,
                           const std::string & nom_fichier )
{
    for (const auto & cle_valeur : fichier.as_table()) {
        if (cles_valides.count(cle_valeur.first) == 0) {
            std::cerr << "Clé inconnue '" << cle_valeur.first << "' dans " << nom_fichier << std::endl;
            exit(-2);
        }
    }
}

// Lit un réel, en acceptant aussi un entier (ex : n_periodes = 2)
static double lire_reel( const toml::value & fichier, const std::string & cle )
{
    const toml::value & v = toml::find(fichier, cle);
    if (v.is_integer()) return double(v.as_integer());
    return v.as_floating();
}

// Lit une liste de paires [x, y] dans une matrice 2 x N
static Eigen::Matrix2Xd lire_paires( const toml::value & fichier, const std::string & cle )
{
    auto vec = toml::find<std::vector<std::array<double, 2>>>(fichier, cle);
    Eigen::Matrix2Xd A(2, vec.size());
    for (std::size_t i = 0; i < vec.size(); ++i) {
        A.col(i) << vec[i][0], vec[i][1];
    }
    return A;
}


void Parameters::read_from_files( const std::string & fichier_numerique, const std::string & fichier_configuration )
{
    // ---------------- Fichier numérique : maillage en espace et en temps ----------------
    this->toml_numerique = toml::parse(fichier_numerique, toml::spec::v(1,1,0));
    const toml::value & num = this->toml_numerique;

    verifier_cles(num, {"mesh", "dt", "t_final", "n_periodes", "time_scheme", "scheme"}, fichier_numerique);

    if (!num.contains("mesh") || !num.contains("dt")) {
        std::cerr << "Le fichier numérique doit définir mesh et dt !" << std::endl;
        exit(-2);
    }
    this->mesh_file = toml::find<std::string>(num, "mesh");
    this->dt = lire_reel(num, "dt");

    if (num.contains("time_scheme")) {
        this->time_scheme = toml::find<std::string>(num, "time_scheme");
    }

    if (num.contains("scheme")) {
        this->scheme_name = toml::find<std::string>(num, "scheme");
    }

    // La durée est donnée soit directement (t_final), soit en nombre de périodes du système
    if (num.contains("t_final") == num.contains("n_periodes")) {
        std::cerr << "Le fichier numérique doit définir t_final OU n_periodes (un seul des deux) !" << std::endl;
        exit(-2);
    }
    if (num.contains("n_periodes")) {
        this->n_periodes = lire_reel(num, "n_periodes");
    }
    else {
        this->t_final = lire_reel(num, "t_final");
    }

    // ---------------- Fichier configuration : système physique ----------------
    this->toml_configuration = toml::parse(fichier_configuration, toml::spec::v(1,1,0));
    const toml::value & conf = this->toml_configuration;

    verifier_cles(conf, {"G", "periode", "X_0", "V_0", "M_0"}, fichier_configuration);

    if (conf.contains("G")) {
        this->G = lire_reel(conf, "G");
    }
    if (conf.contains("periode")) {
        this->periode = lire_reel(conf, "periode");
    }
    if (conf.contains("X_0")) {
        this->X_0 = lire_paires(conf, "X_0");
    }
    if (conf.contains("V_0")) {
        this->V_0 = lire_paires(conf, "V_0");
    }
    if (conf.contains("M_0")) {
        // toml11 ne lit pas directement un VectorXd : passage par un std::vector + Map
        std::vector<double> M0_vec = toml::find<std::vector<double>>(conf, "M_0");
        this->M = Eigen::VectorXd::Map(M0_vec.data(), M0_vec.size());
    }

    // Le nom de la configuration donne le dossier des résultats
    this->nom = std::filesystem::path(fichier_configuration).stem().string();
    this->results_dir = "resultats/" + this->nom + "/" + this->time_scheme;

    // Durée en nombre de périodes : il faut que la configuration donne sa période
    if (this->n_periodes > 0.0) {
        if (this->periode <= 0.0) {
            std::cerr << "n_periodes est utilisé mais la configuration " << fichier_configuration
                      << " ne définit pas de periode !" << std::endl;
            exit(-2);
        }
        this->t_final = this->n_periodes * this->periode;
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
}

void Parameters::print( std::ostream & output ) const
{
    const std::string ligne_double = "# " + std::string(58, '=');
    const std::string ligne_simple = "# " + std::string(58, '-');

    // Sauvegarde du format du flux pour le restaurer à la fin
    const std::ios_base::fmtflags flags_init = output.flags();
    const std::streamsize prec_init = output.precision();

    output << ligne_double << "\n";
    output << "#   PARAMÈTRES DE LA SIMULATION : " << this->nom << "\n";
    output << ligne_double << "\n";
    output << "#   Maillage             : " << this->mesh_file << "\n";
    output << "#   Temps final          : " << this->t_final;
    if (this->n_periodes > 0.0)
        output << "  (" << this->n_periodes << " x période " << this->periode << ")";
    output << "\n";
    output << "#   Pas de temps         : " << this->dt << "\n";
    output << "#   Nombre d'itérations  : " << this->n_iterations << "\n";
    output << "#   Schéma en temps      : " << this->time_scheme << "\n";
    output << "#   Schéma pour le flux  : " << this->scheme_name << "\n";
    output << "#   Constante G          : " << this->G << "\n";
    output << "#   Dossier résultats    : " << this->results_dir << "\n";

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
