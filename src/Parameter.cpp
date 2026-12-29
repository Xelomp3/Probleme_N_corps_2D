#include <iostream>
#include <vector>
#include <array>
#include <set>
#include <cmath>
#include <filesystem>
#include <toml11/single_include/toml.hpp>

#include "../include/Parameter.h"

using namespace std;



// Affiche un message et arrête le programme
void erreur(const string& message)
{
    cerr << "Erreur : " << message << endl;
    exit(-2);
}// erreur



// Une clé mal écrite serait ignorée sans rien dire, donc on vérifie qu'on les connaît toutes
void verifier_cles(const toml::value& fichier, const set<string>& cles_valides, const string& nom_fichier)
{
    for (const auto& element : fichier.as_table())
    {
        if (cles_valides.count(element.first) == 0)
            erreur("clé inconnue '" + element.first + "' dans " + nom_fichier);
    }
}// verifier_cles



// toml fait la différence entre 2 et 2.0, ici on accepte les deux
double lire_reel(const toml::value& fichier, const string& cle)
{
    toml::value valeur = toml::find(fichier, cle);

    if (valeur.is_integer())
        return valeur.as_integer();
    return valeur.as_floating();
}// lire_reel



// Lit une liste [[x, y], [x, y], ...] et la range dans une matrice 2 x N
Eigen::Matrix2Xd lire_paires(const toml::value& fichier, const string& cle)
{
    vector<array<double, 2>> liste = toml::find<vector<array<double, 2>>>(fichier, cle);

    Eigen::Matrix2Xd A(2, liste.size());
    for (int i = 0; i < A.cols(); ++i)
    {
        A(0, i) = liste[i][0];
        A(1, i) = liste[i][1];
    }
    return A;
}// lire_paires



void Parameters::read_from_files(const string& fichier_numerique, const string& fichier_configuration)
{
    toml::value num  = toml::parse(fichier_numerique);
    toml::value conf = toml::parse(fichier_configuration);

    // "scheme" ne sert plus en v2, on l'accepte pour pouvoir relire les fichiers de la v1
    verifier_cles(num, {"mesh", "dt", "t_final", "n_periodes", "time_scheme", "scheme"}, fichier_numerique);
    verifier_cles(conf, {"G", "periode", "X_0", "V_0", "M_0"}, fichier_configuration);

    // Fichier numérique
    if (!num.contains("mesh") || !num.contains("dt"))
        erreur("il faut mesh et dt dans " + fichier_numerique);

    mesh_file = toml::find<string>(num, "mesh");
    dt = lire_reel(num, "dt");

    if (num.contains("time_scheme"))
        time_scheme = toml::find<string>(num, "time_scheme");

    // Fichier configuration
    if (!conf.contains("X_0") || !conf.contains("M_0"))
        erreur("il faut X_0 et M_0 dans " + fichier_configuration);

    if (conf.contains("G"))
        G = lire_reel(conf, "G");

    X_0 = lire_paires(conf, "X_0");
    n_bodies = X_0.cols();

    if (conf.contains("V_0"))
        V_0 = lire_paires(conf, "V_0");
    else
        V_0 = Eigen::Matrix2Xd::Zero(2, n_bodies); // corps au repos

    vector<double> masses = toml::find<vector<double>>(conf, "M_0");
    M.resize(masses.size());
    for (int i = 0; i < M.size(); ++i)
        M(i) = masses[i];

    if (V_0.cols() != n_bodies || M.size() != n_bodies)
        erreur("X_0, V_0 et M_0 doivent avoir le même nombre de corps");

    // La durée est donnée directement ou en nombre de périodes
    if (num.contains("t_final") == num.contains("n_periodes"))
        erreur("il faut t_final ou n_periodes (un seul des deux)");

    if (num.contains("t_final"))
        t_final = lire_reel(num, "t_final");
    else if (conf.contains("periode"))
        t_final = lire_reel(num, "n_periodes") * lire_reel(conf, "periode");
    else
        erreur("n_periodes demande une periode dans " + fichier_configuration);

    if (dt <= 0.0 || t_final < dt)
        erreur("il faut 0 < dt <= t_final");

    // On ajuste un peu dt pour tomber pile sur t_final
    n_iterations = ceil(t_final / dt);
    dt = t_final / n_iterations;

    string nom = filesystem::path(fichier_configuration).stem().string();
    results_dir = "resultats/v2/" + nom + "/" + time_scheme;
}// read_from_files



void Parameters::print() const
{
    cout << "# Maillage         : " << mesh_file << endl;
    cout << "# Temps final      : " << t_final << endl;
    cout << "# Pas de temps     : " << dt << " (" << n_iterations << " itérations)" << endl;
    cout << "# Schéma en temps  : " << time_scheme << endl;
    cout << "# Constante G      : " << G << endl;
    cout << "# Nombre de corps  : " << n_bodies << endl;
    cout << "# Résultats        : " << results_dir << endl;
}// print
