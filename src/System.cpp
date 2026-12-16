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

    _lambda = Eigen::Matrix3Xd::Zero(3, _nb_corps);

    _champ_propre.resize(nb_triangles);
    _champ_propre_calcule.resize(nb_triangles, false);

    // La matrice de Poisson ne dépend que du maillage et du schéma choisi pour le flux
    Scheme * scheme = get_scheme(params);
    construire_matrice(mesh, *scheme);
    delete scheme;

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



void System::coordonnees_barycentriques(const Mesh& mesh, int t, double x, double y, double lambda[3]) const
{
    // lambda_k = aire du sous-triangle opposé au sommet k / aire du triangle
    const Triangle& tri = mesh.get_triangle(t);
    const Node& p1 = mesh.get_node(tri.n1);
    const Node& p2 = mesh.get_node(tri.n2);
    const Node& p3 = mesh.get_node(tri.n3);

    double aire1 = 0.5 * ((p2.x - x) * (p3.y - y) - (p3.x - x) * (p2.y - y));  // triangle (P, p2, p3)
    double aire2 = 0.5 * ((p3.x - x) * (p1.y - y) - (p1.x - x) * (p3.y - y));  // triangle (P, p3, p1)

    lambda[0] = aire1 / tri.aire;
    lambda[1] = aire2 / tri.aire;
    lambda[2] = 1.0 - lambda[0] - lambda[1];
}// coordonnees_barycentriques



void System::calculer_densite(const Mesh& mesh)
{
    // Avant, toute la masse allait dans le triangle du corps : la densité (donc la force)
    // sautait d'un coup quand le corps changeait de triangle.
    // Maintenant :
    //   1. la masse est partagée entre les 3 sommets du triangle avec les coordonnées barycentriques
    //   2. la part du sommet k est répartie sur les triangles autour de k, proportionnellement à leur aire
    // Un triangle T autour du sommet k reçoit la masse m * lambda_k * aire_T / (3 * aire_k),
    // donc la densité m * lambda_k / (3 * aire_k). La masse totale est conservée et varie
    // continûment quand le corps bouge.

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

        double lambda[3];
        coordonnees_barycentriques(mesh, t, _X(0, p), _X(1, p), lambda);
        _lambda(0, p) = lambda[0];
        _lambda(1, p) = lambda[1];
        _lambda(2, p) = lambda[2];

        const Triangle& tri = mesh.get_triangle(t);
        int sommets[3] = { tri.n1, tri.n2, tri.n3 };

        for (int k = 0; k < 3; ++k)
        {
            const Node& noeud = mesh.get_node(sommets[k]);

            for (int j = 0; j < noeud.triangles.size(); ++j)
            {
                _rho(noeud.triangles[j]) += _M(p) * lambda[k] / (3.0 * noeud.aire);
            }
        }
    }
}// calculer_densite



void System::construire_matrice(const Mesh& mesh, const Scheme& scheme)
{
    // On intègre lap(phi) = 4 pi G rho sur chaque triangle i :
    //   somme sur les arêtes du flux de grad(phi).n = 4 pi G rho_i aire_i
    // On travaille avec K = -lap (symétrique définie positive pour le schéma Centered).
    //
    // Le flux est donné par le schéma. Il est linéaire : flux = a * phi_G + b * phi_D
    // donc on récupère a et b en évaluant le flux avec (1, 0) puis (0, 1).
    // Attention : SimplicialLDLT suppose K symétrique. Pour un schéma qui donne une matrice
    // non symétrique, il faudrait prendre un autre solveur (Eigen::SparseLU par exemple).

    int n = mesh.get_nb_triangles();

    _coef_bord = Eigen::VectorXd::Zero(mesh.get_nb_edges());

    vector<Eigen::Triplet<double>> coefs; // Liste des coefficients (ligne, colonne, valeur) de K

    for (int i = 0; i < mesh.get_nb_edges(); ++i)
    {
        const Edge& e = mesh.get_edge(i);

        double a = scheme.flux(mesh, i, 1.0, 0.0);  // coefficient de phi_G
        double b = scheme.flux(mesh, i, 0.0, 1.0);  // coefficient de phi_D

        int G = e.t_gauche;
        int D = e.t_droite;

        if (D != -1)
        {
            // Arête intérieure : le flux sort de G et entre dans D
            // Ligne G de K : -flux,  ligne D de K : +flux
            coefs.push_back(Eigen::Triplet<double>(G, G, -a));
            coefs.push_back(Eigen::Triplet<double>(G, D, -b));
            coefs.push_back(Eigen::Triplet<double>(D, G,  a));
            coefs.push_back(Eigen::Triplet<double>(D, D,  b));
        }
        else
        {
            // Arête de bord : phi_D = phi_bord est connu, b * phi_bord passe au second membre
            coefs.push_back(Eigen::Triplet<double>(G, G, -a));
            _coef_bord(i) = b;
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



void System::bord_depuis_densite(const Mesh& mesh, const Eigen::VectorXd& rho, Eigen::VectorXd& phi_bord) const
{
    // Le système est isolé : loin des corps, le potentiel est celui des masses dans le vide.
    // En 2D, une masse m crée phi(r) = 2 G m ln(r) (c'est la solution de lap(phi) = 4 pi G m delta).
    // On impose au milieu de chaque arête de bord la somme des potentiels des masses rho_T * aire_T
    // placées au centre des triangles : c'est la même répartition que dans le second membre.

    phi_bord = Eigen::VectorXd::Zero(mesh.get_nb_edges());

    for (int t = 0; t < mesh.get_nb_triangles(); ++t)
    {
        if (rho(t) == 0.0)
            continue; // pas de masse dans ce triangle

        const Triangle& tri = mesh.get_triangle(t);
        double masse = rho(t) * tri.aire;

        for (int i = 0; i < mesh.get_nb_edges(); ++i)
        {
            const Edge& e = mesh.get_edge(i);

            if (e.t_droite != -1)
                continue; // arête intérieure

            double dx = e.xm - tri.xc;
            double dy = e.ym - tri.yc;
            double r = sqrt(dx * dx + dy * dy);

            phi_bord(i) += 2.0 * _G * masse * log(r);
        }
    }
}// bord_depuis_densite



void System::calculer_bord(const Mesh& mesh)
{
    bord_depuis_densite(mesh, _rho, _phi_bord);
}// calculer_bord



Eigen::VectorXd System::resoudre(const Mesh& mesh, const Eigen::VectorXd& rho, const Eigen::VectorXd& phi_bord) const
{
    // K phi = -4 pi G rho aire + (termes de bord)
    Eigen::VectorXd b(mesh.get_nb_triangles());

    for (int i = 0; i < mesh.get_nb_triangles(); ++i)
    {
        b(i) = -4.0 * M_PI * _G * rho(i) * mesh.get_triangle(i).aire;
    }

    // Arête de bord : la partie du flux qui dépend de phi_bord passe dans le second membre
    for (int i = 0; i < mesh.get_nb_edges(); ++i)
    {
        const Edge& e = mesh.get_edge(i);

        if (e.t_droite == -1)
            b(e.t_gauche) += _coef_bord(i) * phi_bord(i);
    }

    return _solveur.solve(b);
}// resoudre



void System::resoudre_poisson(const Mesh& mesh)
{
    _phi = resoudre(mesh, _rho, _phi_bord);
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



Eigen::Vector2d System::champ_noeud(const Mesh& mesh, const Eigen::VectorXd& phi,
                                    const Eigen::VectorXd& phi_bord, int k) const
{
    // Moyenne du champ des triangles autour du noeud k, pondérée par aire_T / 3
    // (ce sont les mêmes poids que pour le dépôt de masse)
    const Node& noeud = mesh.get_node(k);

    Eigen::Vector2d g(0.0, 0.0);

    for (int j = 0; j < noeud.triangles.size(); ++j)
    {
        int T = noeud.triangles[j];
        g += mesh.get_triangle(T).aire / 3.0 * champ_triangle(mesh, phi, phi_bord, T);
    }

    return g / noeud.aire;
}// champ_noeud



Eigen::Vector2d System::champ_propre(const Mesh& mesh, int t, const double lambda[3])
{
    // Un corps "se voit" lui-même à travers le maillage : ce champ n'est pas nul.
    // Une masse unité de coordonnées barycentriques lambda dans t est la somme de
    // lambda_l fois une masse unité posée sur le sommet l. Son champ vu par elle-même est donc
    //   somme sur k et l de lambda_k * lambda_l * F[3*k + l]
    // On calcule les 9 vecteurs F une seule fois par triangle (3 résolutions de Poisson).

    const Triangle& tri = mesh.get_triangle(t);
    int sommets[3] = { tri.n1, tri.n2, tri.n3 };

    if (!_champ_propre_calcule[t])
    {
        _champ_propre[t].resize(9);

        for (int l = 0; l < 3; ++l)
        {
            // Densité d'une masse unité posée sur le sommet l (même dépôt que calculer_densite)
            const Node& noeud = mesh.get_node(sommets[l]);
            Eigen::VectorXd rho_unite = Eigen::VectorXd::Zero(mesh.get_nb_triangles());

            for (int j = 0; j < noeud.triangles.size(); ++j)
            {
                rho_unite(noeud.triangles[j]) = 1.0 / (3.0 * noeud.aire);
            }

            Eigen::VectorXd phi_bord_unite;
            bord_depuis_densite(mesh, rho_unite, phi_bord_unite);
            Eigen::VectorXd phi_unite = resoudre(mesh, rho_unite, phi_bord_unite);

            // Champ interpolé aux 3 sommets (même interpolation que calculer_acceleration)
            for (int k = 0; k < 3; ++k)
            {
                _champ_propre[t][3 * k + l] = champ_noeud(mesh, phi_unite, phi_bord_unite, sommets[k]);
            }
        }

        _champ_propre_calcule[t] = true;
    }

    Eigen::Vector2d g(0.0, 0.0);

    for (int k = 0; k < 3; ++k)
    {
        for (int l = 0; l < 3; ++l)
        {
            g += lambda[k] * lambda[l] * _champ_propre[t][3 * k + l];
        }
    }

    return g;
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

        const Triangle& tri = mesh.get_triangle(t);
        int sommets[3] = { tri.n1, tri.n2, tri.n3 };
        double lambda[3] = { _lambda(0, p), _lambda(1, p), _lambda(2, p) };

        // Interpolation avec les mêmes poids que le dépôt de masse :
        // le champ au corps est la somme des lambda_k fois le champ moyen autour du sommet k
        Eigen::Vector2d g(0.0, 0.0);

        for (int k = 0; k < 3; ++k)
        {
            g += lambda[k] * champ_noeud(mesh, _phi, _phi_bord, sommets[k]);
        }

        // On enlève le champ que le corps crée lui-même (un corps ne s'attire pas lui-même)
        _A.col(p) = g - _M(p) * champ_propre(mesh, t, lambda);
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
