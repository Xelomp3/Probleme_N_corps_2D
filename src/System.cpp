#include <cmath>
#include <fstream>
#include <iomanip>

#include "../include/System.h"

using namespace std;



System::System(const Parameters& params, const Mesh& mesh)
{
    _nb_corps = params.n_bodies;
    _G = params.G;
    _X = params.X_0;
    _V = params.V_0;
    _M = params.M;
    _A = Eigen::Matrix2Xd::Zero(2, _nb_corps);
    _lambda = Eigen::Matrix3Xd::Zero(3, _nb_corps);
    _triangle_corps.resize(_nb_corps, -1);

    int nb_triangles = mesh.get_nb_triangles();
    _rho = Eigen::VectorXd::Zero(nb_triangles);
    _phi = Eigen::VectorXd::Zero(nb_triangles);
    _g   = Eigen::Matrix2Xd::Zero(2, nb_triangles);

    construire_matrice(mesh);
}// System::System



// Matrice de Poisson

void System::construire_matrice(const Mesh& mesh)
{
    // Volumes finis : sur chaque triangle, la somme des flux vaut 4 pi G rho * aire.
    // Flux à travers une arête : longueur / d * (phi_droite - phi_gauche)
    // On change tous les signes pour avoir une matrice K définie positive.

    vector<Eigen::Triplet<double>> coefs; // (ligne, colonne, valeur)

    for (int i = 0; i < mesh.get_nb_edges(); ++i)
    {
        const Edge& e = mesh.get_edge(i);
        double c = e.longueur / e.d;
        int g = e.t_gauche;
        int d = e.t_droite;

        coefs.push_back(Eigen::Triplet<double>(g, g, c));

        if (d != -1)
        {
            coefs.push_back(Eigen::Triplet<double>(d, d, c));
            coefs.push_back(Eigen::Triplet<double>(g, d, -c));
            coefs.push_back(Eigen::Triplet<double>(d, g, -c));
        }
        // Sur le bord, phi est connu : il ira dans le second membre
    }

    int n = mesh.get_nb_triangles();
    Eigen::SparseMatrix<double> K(n, n);
    K.setFromTriplets(coefs.begin(), coefs.end()); // additionne les coefficients au même endroit

    // K ne dépend que du maillage : on la factorise une seule fois
    _solveur.compute(K);

    if (_solveur.info() != Eigen::Success)
    {
        cerr << "La factorisation de la matrice de Poisson a échoué" << endl;
        exit(-3);
    }
}// construire_matrice



// Position d'un point dans le maillage

Eigen::Vector3d System::coordonnees_barycentriques(const Mesh& mesh, int t, double x, double y) const
{
    // Le point coupe le triangle en 3 petits triangles.
    // lambda(k) = aire du petit triangle en face du sommet k / aire totale
    const Triangle& tri = mesh.get_triangle(t);
    const Node& p1 = mesh.get_node(tri.n[0]);
    const Node& p2 = mesh.get_node(tri.n[1]);
    const Node& p3 = mesh.get_node(tri.n[2]);

    double aire1 = 0.5 * ((p2.x - x) * (p3.y - y) - (p3.x - x) * (p2.y - y));
    double aire2 = 0.5 * ((p3.x - x) * (p1.y - y) - (p1.x - x) * (p3.y - y));

    Eigen::Vector3d lambda;
    lambda(0) = aire1 / tri.aire;
    lambda(1) = aire2 / tri.aire;
    lambda(2) = 1.0 - lambda(0) - lambda(1);
    return lambda;
}// coordonnees_barycentriques



int System::localiser(const Mesh& mesh, double x, double y) const
{
    // On teste tous les triangles : le point est dedans si ses 3 coordonnées sont positives
    for (int t = 0; t < mesh.get_nb_triangles(); ++t)
    {
        Eigen::Vector3d lambda = coordonnees_barycentriques(mesh, t, x, y);

        if (lambda.minCoeff() >= -1e-10)
            return t;
    }

    return -1; // hors du maillage
}// localiser



// Calcul de la gravité

void System::calculer_gravite(const Mesh& mesh)
{
    calculer_densite(mesh);                                 // 1. masses -> densité
    Eigen::VectorXd phi_bord = calculer_bord(mesh, _rho);   // 2. potentiel sur le bord
    _phi = resoudre_poisson(mesh, _rho, phi_bord);          // 3. potentiel partout
    _g = calculer_champ(mesh, _phi, phi_bord);              // 4. champ g = -grad(phi)
    calculer_acceleration(mesh);                            // 5. champ -> accélération des corps
}// calculer_gravite



void System::deposer_masse(const Mesh& mesh, int noeud, double masse, Eigen::VectorXd& rho) const
{
    // Étale une masse posée sur un noeud dans les triangles autour (même densité partout)
    const Node& node = mesh.get_node(noeud);

    for (int j = 0; j < node.triangles.size(); ++j)
        rho(node.triangles[j]) += masse / (3.0 * node.aire); // 3 * aire = aire totale des triangles autour
}// deposer_masse



void System::calculer_densite(const Mesh& mesh)
{
    // La masse d'un corps est partagée entre les 3 sommets de son triangle.
    // Plus il est proche d'un sommet, plus ce sommet en reçoit.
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

        _lambda.col(p) = coordonnees_barycentriques(mesh, t, _X(0, p), _X(1, p));

        for (int k = 0; k < 3; ++k)
            deposer_masse(mesh, mesh.get_triangle(t).n[k], _M(p) * _lambda(k, p), _rho);
    }
}// calculer_densite



Eigen::VectorXd System::calculer_bord(const Mesh& mesh, const Eigen::VectorXd& rho) const
{
    // Le système est isolé : sur le bord on impose le potentiel des masses dans le vide.
    // En 2D, une masse m crée le potentiel 2 G m ln(r).
    Eigen::VectorXd phi_bord = Eigen::VectorXd::Zero(mesh.get_nb_edges());

    for (int t = 0; t < mesh.get_nb_triangles(); ++t)
    {
        if (rho(t) == 0.0)
            continue; // triangle vide

        const Triangle& tri = mesh.get_triangle(t);
        double masse = rho(t) * tri.aire;

        for (int i = 0; i < mesh.get_nb_edges(); ++i)
        {
            const Edge& e = mesh.get_edge(i);

            if (e.t_droite == -1)
            {
                double dx = e.xm - tri.xc;
                double dy = e.ym - tri.yc;
                phi_bord(i) += 2.0 * _G * masse * log(sqrt(dx * dx + dy * dy));
            }
        }
    }

    return phi_bord;
}// calculer_bord



Eigen::VectorXd System::resoudre_poisson(const Mesh& mesh, const Eigen::VectorXd& rho,
                                         const Eigen::VectorXd& phi_bord) const
{
    Eigen::VectorXd b(mesh.get_nb_triangles());

    // Terme source
    for (int t = 0; t < mesh.get_nb_triangles(); ++t)
        b(t) = -4.0 * M_PI * _G * rho(t) * mesh.get_triangle(t).aire;

    // Potentiel connu sur le bord
    for (int i = 0; i < mesh.get_nb_edges(); ++i)
    {
        const Edge& e = mesh.get_edge(i);
        if (e.t_droite == -1)
            b(e.t_gauche) += e.longueur / e.d * phi_bord(i);
    }

    return _solveur.solve(b);
}// resoudre_poisson



Eigen::Matrix2Xd System::calculer_champ(const Mesh& mesh, const Eigen::VectorXd& phi,
                                        const Eigen::VectorXd& phi_bord) const
{
    // Green-Gauss : grad(phi) = somme sur les 3 arêtes de phi_arete * longueur * normale / aire
    Eigen::Matrix2Xd g = Eigen::Matrix2Xd::Zero(2, mesh.get_nb_triangles());

    for (int i = 0; i < mesh.get_nb_edges(); ++i)
    {
        const Edge& e = mesh.get_edge(i);
        Eigen::Vector2d normale(e.nx, e.ny);

        if (e.t_droite == -1)
        {
            g.col(e.t_gauche) -= phi_bord(i) * e.longueur * normale;
        }
        else
        {
            // Même contribution des deux côtés, au signe de la normale près
            double phi_arete = 0.5 * (phi(e.t_gauche) + phi(e.t_droite));
            g.col(e.t_gauche) -= phi_arete * e.longueur * normale;
            g.col(e.t_droite) += phi_arete * e.longueur * normale;
        }
    }

    for (int t = 0; t < mesh.get_nb_triangles(); ++t)
        g.col(t) /= mesh.get_triangle(t).aire;

    return g;
}// calculer_champ



Eigen::Vector2d System::champ_noeud(const Mesh& mesh, const Eigen::Matrix2Xd& g, int noeud) const
{
    // Moyenne du champ dans les triangles autour du noeud, pondérée par leur aire
    const Node& node = mesh.get_node(noeud);
    Eigen::Vector2d somme(0.0, 0.0);

    for (int j = 0; j < node.triangles.size(); ++j)
    {
        int t = node.triangles[j];
        somme += mesh.get_triangle(t).aire * g.col(t);
    }

    return somme / (3.0 * node.aire);
}// champ_noeud



void System::calculer_champ_propre(const Mesh& mesh, int l)
{
    // La masse d'un corps est étalée sur plusieurs triangles, donc le corps ressent
    // un peu sa propre gravité. Il faudra enlever ce champ, qu'on calcule ici.
    //
    // On pose une masse 1 sur le noeud l et on regarde le champ qu'elle crée sur les noeuds voisins.
    // Ça ne dépend que du maillage, donc on le garde pour la prochaine fois.

    Eigen::VectorXd rho = Eigen::VectorXd::Zero(mesh.get_nb_triangles());
    deposer_masse(mesh, l, 1.0, rho);

    Eigen::VectorXd phi_bord = calculer_bord(mesh, rho);
    Eigen::VectorXd phi = resoudre_poisson(mesh, rho, phi_bord);
    Eigen::Matrix2Xd g = calculer_champ(mesh, phi, phi_bord);

    // Les noeuds voisins sont les sommets des triangles autour de l (l compris)
    const Node& node = mesh.get_node(l);

    for (int j = 0; j < node.triangles.size(); ++j)
    {
        const Triangle& tri = mesh.get_triangle(node.triangles[j]);

        for (int i = 0; i < 3; ++i)
        {
            int k = tri.n[i];
            _champ_propre[make_pair(k, l)] = champ_noeud(mesh, g, k);
        }
    }
}// calculer_champ_propre



void System::calculer_acceleration(const Mesh& mesh)
{
    _A.setZero();

    for (int p = 0; p < _nb_corps; ++p)
    {
        if (_triangle_corps[p] == -1)
            continue; // hors du maillage : pas de force

        const Triangle& tri = mesh.get_triangle(_triangle_corps[p]);

        // Champ lu sur les 3 sommets, avec les mêmes poids que pour déposer la masse
        for (int i = 0; i < 3; ++i)
            _A.col(p) += _lambda(i, p) * champ_noeud(mesh, _g, tri.n[i]);

        // On enlève la part créée par le corps lui-même :
        // champ sur le sommet i dû à la masse que le corps a déposée sur le sommet j
        for (int i = 0; i < 3; ++i)
        {
            for (int j = 0; j < 3; ++j)
            {
                pair<int, int> cle(tri.n[i], tri.n[j]);

                if (_champ_propre.count(cle) == 0)
                    calculer_champ_propre(mesh, tri.n[j]);

                _A.col(p) -= _M(p) * _lambda(i, p) * _lambda(j, p) * _champ_propre[cle];
            }
        }
    }
}// calculer_acceleration



// Getters et setters

Eigen::Matrix2Xd System::get_positions() const
{
    return _X;
}

Eigen::Matrix2Xd System::get_vitesses() const
{
    return _V;
}

Eigen::Matrix2Xd System::get_accelerations() const
{
    return _A;
}

void System::set_positions(const Eigen::Matrix2Xd& X)
{
    _X = X;
}

void System::set_vitesses(const Eigen::Matrix2Xd& V)
{
    _V = V;
}



// Sorties

void System::afficher() const
{
    cout << "# corps : x y | vx vy | ax ay" << endl;

    for (int p = 0; p < _nb_corps; ++p)
    {
        cout << "# " << p + 1 << " : "
             << _X(0, p) << " " << _X(1, p) << " | "
             << _V(0, p) << " " << _V(1, p) << " | "
             << _A(0, p) << " " << _A(1, p) << endl;
    }
}// afficher



void System::sauvegarder(const Mesh& mesh, const string& dossier) const
{
    // Mêmes fichiers que la v1, pour que les scripts gnuplot marchent encore
    ofstream fichier_champ(dossier + "/champ_0.dat");
    ofstream fichier_triangles(dossier + "/triangles_0.dat");
    ofstream fichier_corps(dossier + "/corps_0.dat");

    fichier_champ     << scientific << setprecision(8) << "# xc yc rho phi gx gy |g|\n";
    fichier_triangles << scientific << setprecision(8) << "# x y rho phi |g| (un triangle = 4 lignes, puis une ligne vide)\n";
    fichier_corps     << scientific << setprecision(8) << "# x y vx vy m ax ay\n";

    for (int t = 0; t < mesh.get_nb_triangles(); ++t)
    {
        const Triangle& tri = mesh.get_triangle(t);
        double norme = _g.col(t).norm();

        // Une ligne par triangle, au centre
        fichier_champ << tri.xc << " " << tri.yc << " " << _rho(t) << " " << _phi(t) << " "
                      << _g(0, t) << " " << _g(1, t) << " " << norme << "\n";

        // Le contour du triangle (on revient au premier sommet), pour le colorier
        for (int k = 0; k < 4; ++k)
        {
            const Node& s = mesh.get_node(tri.n[k % 3]);
            fichier_triangles << s.x << " " << s.y << " " << _rho(t) << " " << _phi(t) << " " << norme << "\n";
        }
        fichier_triangles << "\n";
    }

    for (int p = 0; p < _nb_corps; ++p)
    {
        fichier_corps << _X(0, p) << " " << _X(1, p) << " " << _V(0, p) << " " << _V(1, p) << " "
                      << _M(p) << " " << _A(0, p) << " " << _A(1, p) << "\n";
    }
}// sauvegarder



void System::ecrire_positions(ostream& sortie, double t) const
{
    sortie << scientific << setprecision(8) << t;

    for (int p = 0; p < _nb_corps; ++p)
        sortie << " " << _X(0, p) << " " << _X(1, p);

    sortie << "\n";
}// ecrire_positions



void System::ecrire_invariants(ostream& sortie, double t) const
{
    double Ec = 0.0;    // énergie cinétique
    double Ep = 0.0;    // énergie potentielle
    double Lz = 0.0;    // moment cinétique

    for (int p = 0; p < _nb_corps; ++p)
    {
        Ec += 0.5 * _M(p) * _V.col(p).squaredNorm();
        Lz += _M(p) * (_X(0, p) * _V(1, p) - _X(1, p) * _V(0, p));

        // Chaque paire de corps est comptée une seule fois
        for (int q = p + 1; q < _nb_corps; ++q)
        {
            double r = (_X.col(p) - _X.col(q)).norm();
            Ep += 2.0 * _G * _M(p) * _M(q) * log(r);
        }
    }

    Eigen::Vector2d P  = _V * _M;               // quantité de mouvement
    Eigen::Vector2d xG = _X * _M / _M.sum();    // centre de masse

    sortie << scientific << setprecision(10)
           << t << " " << Ec << " " << Ep << " " << Ec + Ep << " "
           << P(0) << " " << P(1) << " " << Lz << " " << xG(0) << " " << xG(1) << "\n";
}// ecrire_invariants
