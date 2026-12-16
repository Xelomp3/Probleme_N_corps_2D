#include <cmath>
#include <iomanip>
#include <fstream>

#include "../include/System.h"

using namespace std;



System::System(const Parameters& params, const Mesh& mesh)
{
    _nb_corps = params.n_bodies;
    _G = params.G;

    // Conditions initiales
    _X = params.X_0;

    if (params.V_0.cols() == _nb_corps)
        _V = params.V_0;
    else
        _V = Eigen::Matrix2Xd::Zero(2, _nb_corps); // Pas de vitesse donnée : corps au repos

    if (params.M.size() != _nb_corps)
    {
        cerr << "Il faut une masse par corps ! (" << params.M.size() << " masses pour " << _nb_corps << " corps)" << endl;
        exit(-2);
    }
    _M = params.M;

    _A = Eigen::Matrix2Xd::Zero(2, _nb_corps);
    _triangle_corps.resize(_nb_corps, -1);

    // Champs sur le maillage
    int nb_triangles = mesh.get_nb_triangles();
    _rho = Eigen::VectorXd::Zero(nb_triangles);
    _phi = Eigen::VectorXd::Zero(nb_triangles);
    _g   = Eigen::Matrix2Xd::Zero(2, nb_triangles);
    _phi_bord = Eigen::VectorXd::Zero(mesh.get_nb_edges());

    _champ_propre = Eigen::Matrix2Xd::Zero(2, nb_triangles);
    _champ_propre_calcule.resize(nb_triangles, false);

    // La matrice de Poisson ne dépend que du maillage
    construire_matrice(mesh);

}// System::System



int System::localiser(const Mesh& mesh, double x, double y) const
{
    // On teste tous les triangles un par un (simple mais lent si beaucoup de triangles)
    for (int i = 0; i < mesh.get_nb_triangles(); ++i)
    {
        const Triangle& tri = mesh.get_triangle(i);
        const Node& p1 = mesh.get_node(tri.n1);
        const Node& p2 = mesh.get_node(tri.n2);
        const Node& p3 = mesh.get_node(tri.n3);

        // Les triangles sont anti-horaires : le point est dedans s'il est à gauche des 3 arêtes
        double d1 = (p2.x - p1.x) * (y - p1.y) - (p2.y - p1.y) * (x - p1.x);
        double d2 = (p3.x - p2.x) * (y - p2.y) - (p3.y - p2.y) * (x - p2.x);
        double d3 = (p1.x - p3.x) * (y - p3.y) - (p1.y - p3.y) * (x - p3.x);

        double eps = -1e-12; // petite tolérance pour les points pile sur une arête

        if (d1 >= eps && d2 >= eps && d3 >= eps)
            return i;
    }

    return -1; // Le point est hors du maillage
}// localiser



void System::calculer_densite(const Mesh& mesh)
{
    _rho.setZero();

    for (int p = 0; p < _nb_corps; ++p)
    {
        int t = localiser(mesh, _X(0, p), _X(1, p));
        _triangle_corps[p] = t;

        if (t == -1)
        {
            cerr << "Attention : le corps " << p + 1 << " est sorti du maillage" << endl;
            continue;
        }

        // Toute la masse du corps va dans le triangle qui le contient
        _rho(t) += _M(p) / mesh.get_triangle(t).aire;
    }
}// calculer_densite



void System::construire_matrice(const Mesh& mesh)
{
    // On intègre lap(phi) = 4 pi G rho sur chaque triangle i :
    //   somme sur les arêtes de L * (phi_voisin - phi_i) / d = 4 pi G rho_i aire_i
    // On travaille avec K = -lap (symétrique définie positive)

    int n = mesh.get_nb_triangles();

    vector<Eigen::Triplet<double>> coefs; // Liste des coefficients (ligne, colonne, valeur) de K

    for (int i = 0; i < mesh.get_nb_edges(); ++i)
    {
        const Edge& e = mesh.get_edge(i);
        double c = e.longueur / e.d;

        int G = e.t_gauche;
        int D = e.t_droite;

        if (D != -1)
        {
            // Arête intérieure : échange entre les deux triangles
            coefs.push_back(Eigen::Triplet<double>(G, G,  c));
            coefs.push_back(Eigen::Triplet<double>(D, D,  c));
            coefs.push_back(Eigen::Triplet<double>(G, D, -c));
            coefs.push_back(Eigen::Triplet<double>(D, G, -c));
        }
        else
        {
            // Arête de bord : Dirichlet phi = 0
            coefs.push_back(Eigen::Triplet<double>(G, G, c));
        }
    }

    // Les doublons (même ligne, même colonne) sont additionnés automatiquement
    Eigen::SparseMatrix<double> K(n, n);
    K.setFromTriplets(coefs.begin(), coefs.end());

    // Factorisation de Cholesky, faite une seule fois
    _solveur.compute(K);

    if (_solveur.info() != Eigen::Success)
    {
        cerr << "Échec de la factorisation de la matrice de Poisson" << endl;
        exit(-3);
    }
}// construire_matrice



void System::calculer_bord(const Mesh& mesh)
{
    // Le système est isolé : loin des corps, le potentiel est celui des masses dans le vide.
    // En 2D, une masse m crée phi(r) = 2 G m ln(r) (c'est la solution de lap(phi) = 4 pi G m delta).
    // On impose donc au milieu de chaque arête de bord la somme des potentiels de tous les corps.

    _phi_bord.setZero();

    for (int i = 0; i < mesh.get_nb_edges(); ++i)
    {
        const Edge& e = mesh.get_edge(i);

        if (e.t_droite != -1)
            continue; // arête intérieure

        for (int p = 0; p < _nb_corps; ++p)
        {
            // Masse au centroïde de son triangle, comme dans calculer_densite et champ_propre
            int t = _triangle_corps[p];
            if (t == -1) continue;

            double dx = e.xm - mesh.get_triangle(t).xc;
            double dy = e.ym - mesh.get_triangle(t).yc;
            double r = sqrt(dx * dx + dy * dy);

            _phi_bord(i) += 2.0 * _G * _M(p) * log(r);
        }
    }
}// calculer_bord



void System::resoudre_poisson(const Mesh& mesh)
{
    // K phi = -4 pi G rho aire + (termes de bord)
    Eigen::VectorXd b(mesh.get_nb_triangles());

    for (int i = 0; i < mesh.get_nb_triangles(); ++i)
    {
        b(i) = -4.0 * M_PI * _G * _rho(i) * mesh.get_triangle(i).aire;
    }

    // Arête de bord : le flux L * (phi_bord - phi_i) / d donne c * phi_i dans K (déjà mis)
    // et c * phi_bord qui passe dans le second membre
    for (int i = 0; i < mesh.get_nb_edges(); ++i)
    {
        const Edge& e = mesh.get_edge(i);

        if (e.t_droite == -1)
            b(e.t_gauche) += e.longueur / e.d * _phi_bord(i);
    }

    _phi = _solveur.solve(b);

}// resoudre_poisson



Eigen::Vector2d System::champ_triangle(const Mesh& mesh, const Eigen::VectorXd& phi,
                                       const Eigen::VectorXd& phi_bord, int i) const
{
    // Green-Gauss : grad(phi)_i = (1 / aire_i) * somme sur les 3 arêtes de phi_arete * L * n_sortante
    // et g = -grad(phi)

    const Triangle& tri = mesh.get_triangle(i);

    Eigen::Vector2d g(0.0, 0.0);

    for (int k = 0; k < 3; ++k)
    {
        const Edge& e = mesh.get_edge(tri.aretes[k]);
        int v = tri.voisins[k];

        // Valeur de phi sur l'arête : moyenne des deux côtés, ou valeur imposée au bord
        double phi_arete = phi_bord(tri.aretes[k]);
        if (v != -1)
            phi_arete = 0.5 * (phi(i) + phi(v));

        // La normale de l'arête sort de t_gauche : on la retourne si i est à droite
        double signe = (e.t_gauche == i) ? 1.0 : -1.0;

        g(0) -= phi_arete * e.longueur * signe * e.nx;
        g(1) -= phi_arete * e.longueur * signe * e.ny;
    }

    return g / tri.aire;
}// champ_triangle



void System::calculer_champ(const Mesh& mesh)
{
    for (int i = 0; i < mesh.get_nb_triangles(); ++i)
    {
        _g.col(i) = champ_triangle(mesh, _phi, _phi_bord, i);
    }
}// calculer_champ



Eigen::Vector2d System::champ_propre(const Mesh& mesh, int t)
{
    // Un corps seul dans son triangle "se voit" lui-même : comme les triangles ne sont pas
    // symétriques, ce champ n'est pas nul. On le calcule pour une masse unité placée au centre
    // du triangle (avec le même traitement du bord), une seule fois par triangle.

    if (!_champ_propre_calcule[t])
    {
        const Triangle& tri = mesh.get_triangle(t);

        // Potentiel de bord d'une masse unité au centre du triangle
        Eigen::VectorXd phi_bord_unite = Eigen::VectorXd::Zero(mesh.get_nb_edges());

        Eigen::VectorXd b = Eigen::VectorXd::Zero(mesh.get_nb_triangles());
        b(t) = -4.0 * M_PI * _G; // rho = 1 / aire, donc rho * aire = 1

        for (int i = 0; i < mesh.get_nb_edges(); ++i)
        {
            const Edge& e = mesh.get_edge(i);

            if (e.t_droite != -1)
                continue;

            double r = sqrt(pow(e.xm - tri.xc, 2) + pow(e.ym - tri.yc, 2));
            phi_bord_unite(i) = 2.0 * _G * log(r);

            b(e.t_gauche) += e.longueur / e.d * phi_bord_unite(i);
        }

        Eigen::VectorXd phi_unite = _solveur.solve(b);

        _champ_propre.col(t) = champ_triangle(mesh, phi_unite, phi_bord_unite, t);
        _champ_propre_calcule[t] = true;
    }

    return _champ_propre.col(t);
}// champ_propre



void System::calculer_acceleration(const Mesh& mesh)
{
    for (int p = 0; p < _nb_corps; ++p)
    {
        int t = _triangle_corps[p];

        if (t == -1)
        {
            _A.col(p).setZero();
            continue;
        }

        // Le corps prend le champ du triangle dans lequel il se trouve,
        // moins le champ qu'il crée lui-même (un corps ne s'attire pas lui-même)
        _A.col(p) = _g.col(t) - _M(p) * champ_propre(mesh, t);
    }
}// calculer_acceleration



void System::calculer_gravite(const Mesh& mesh)
{
    calculer_densite(mesh);
    calculer_bord(mesh);
    resoudre_poisson(mesh);
    calculer_champ(mesh);
    calculer_acceleration(mesh);
}// calculer_gravite



int System::get_nb_corps() const
{
    return _nb_corps;
}// get_nb_corps



double System::phi(int i) const
{
    return _phi(i);
}// phi



double System::phi_bord(int i_arete) const
{
    return _phi_bord(i_arete);
}// phi_bord



Eigen::Vector2d System::get_position(int p) const
{
    return _X.col(p);
}// get_position



Eigen::Vector2d System::get_vitesse(int p) const
{
    return _V.col(p);
}// get_vitesse



Eigen::Vector2d System::get_acceleration(int p) const
{
    return _A.col(p);
}// get_acceleration



Eigen::Matrix2Xd System::get_positions() const
{
    return _X;
}// get_positions



Eigen::Matrix2Xd System::get_vitesses() const
{
    return _V;
}// get_vitesses



Eigen::Matrix2Xd System::get_accelerations() const
{
    return _A;
}// get_accelerations



void System::set_positions(const Eigen::Matrix2Xd& X)
{
    _X = X;
}// set_positions



void System::set_vitesses(const Eigen::Matrix2Xd& V)
{
    _V = V;
}// set_vitesses



void System::afficher(ostream& sortie) const
{
    sortie << "#   Corps | triangle |        x |        y |       ax |       ay\n";

    sortie << fixed << setprecision(4);
    for (int p = 0; p < _nb_corps; ++p)
    {
        sortie << "#   " << setw(5) << p + 1
               << " | " << setw(8) << _triangle_corps[p]
               << " | " << setw(8) << _X(0, p)
               << " | " << setw(8) << _X(1, p)
               << " | " << setw(8) << _A(0, p)
               << " | " << setw(8) << _A(1, p) << "\n";
    }
    sortie << defaultfloat;
}// afficher



void System::sauvegarder(const Mesh& mesh, const string& dossier, int n) const
{
    // 1. Champs au centre de chaque triangle (sert pour les flèches)
    ofstream fichier_champ(dossier + "/champ_" + to_string(n) + ".dat");

    if (!fichier_champ.is_open())
    {
        cerr << "Impossible d'écrire dans le dossier " << dossier << endl;
        exit(-4);
    }

    fichier_champ << "# xc yc rho phi gx gy |g|\n";
    fichier_champ << scientific << setprecision(8);

    for (int i = 0; i < mesh.get_nb_triangles(); ++i)
    {
        const Triangle& tri = mesh.get_triangle(i);

        fichier_champ << tri.xc << " " << tri.yc << " "
                      << _rho(i) << " " << _phi(i) << " "
                      << _g(0, i) << " " << _g(1, i) << " " << _g.col(i).norm() << "\n";
    }

    // 2. Les mêmes champs, mais écrits sur les 3 sommets de chaque triangle (+ retour au 1er sommet)
    //    pour que gnuplot puisse colorier les triangles en entier
    ofstream fichier_triangles(dossier + "/triangles_" + to_string(n) + ".dat");

    fichier_triangles << "# x y rho phi |g|   (un triangle = 4 lignes, puis une ligne vide)\n";
    fichier_triangles << scientific << setprecision(8);

    for (int i = 0; i < mesh.get_nb_triangles(); ++i)
    {
        const Triangle& tri = mesh.get_triangle(i);
        int sommets[4] = { tri.n1, tri.n2, tri.n3, tri.n1 };

        for (int k = 0; k < 4; ++k)
        {
            const Node& s = mesh.get_node(sommets[k]);

            fichier_triangles << s.x << " " << s.y << " "
                              << _rho(i) << " " << _phi(i) << " " << _g.col(i).norm() << "\n";
        }
        fichier_triangles << "\n";
    }

    // 3. Les corps
    ofstream fichier_corps(dossier + "/corps_" + to_string(n) + ".dat");

    fichier_corps << "# x y vx vy m ax ay\n";
    fichier_corps << scientific << setprecision(8);

    for (int p = 0; p < _nb_corps; ++p)
    {
        fichier_corps << _X(0, p) << " " << _X(1, p) << " "
                      << _V(0, p) << " " << _V(1, p) << " "
                      << _M(p) << " "
                      << _A(0, p) << " " << _A(1, p) << "\n";
    }
}// sauvegarder



void System::ecrire_positions(ostream& sortie, double t) const
{
    sortie << scientific << setprecision(8) << t;

    for (int p = 0; p < _nb_corps; ++p)
    {
        sortie << " " << _X(0, p) << " " << _X(1, p);
    }
    sortie << "\n";
}// ecrire_positions



double System::energie_cinetique() const
{
    double Ec = 0.0;
    for (int p = 0; p < _nb_corps; ++p)
        Ec += 0.5 * _M(p) * _V.col(p).squaredNorm();
    return Ec;
}// energie_cinetique



double System::energie_potentielle() const
{
    // En 2D, le potentiel d'une masse m est phi(r) = 2 G m ln(r) :
    // l'énergie d'interaction d'une paire vaut 2 G mi mj ln(rij) (définie à une constante près)
    double Ep = 0.0;
    for (int i = 0; i < _nb_corps; ++i)
        for (int j = i + 1; j < _nb_corps; ++j)
            Ep += 2.0 * _G * _M(i) * _M(j) * log((_X.col(i) - _X.col(j)).norm());
    return Ep;
}// energie_potentielle



Eigen::Vector2d System::quantite_mouvement() const
{
    return _V * _M;  // somme des m_p * v_p
}// quantite_mouvement



double System::moment_cinetique() const
{
    double L = 0.0;
    for (int p = 0; p < _nb_corps; ++p)
        L += _M(p) * (_X(0, p) * _V(1, p) - _X(1, p) * _V(0, p));
    return L;
}// moment_cinetique



Eigen::Vector2d System::centre_masse() const
{
    return _X * _M / _M.sum();
}// centre_masse



void System::ecrire_invariants(ostream& sortie, double t) const
{
    double Ec = energie_cinetique();
    double Ep = energie_potentielle();
    Eigen::Vector2d P  = quantite_mouvement();
    Eigen::Vector2d xG = centre_masse();

    sortie << scientific << setprecision(10)
           << t << " " << Ec << " " << Ep << " " << Ec + Ep << " "
           << P(0) << " " << P(1) << " " << moment_cinetique() << " "
           << xG(0) << " " << xG(1) << "\n";
}// ecrire_invariants
