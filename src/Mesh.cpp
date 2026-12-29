#include <iostream>
#include <fstream>
#include <cmath>
#include <map>

#include "../include/Mesh.h"

using namespace std;



Mesh::Mesh(const string& nom_fichier)
{
    lire_fichier(nom_fichier);
    calculer_triangles();
    construire_aretes();
    calculer_aretes();
}// Mesh::Mesh



void Mesh::lire_fichier(const string& nom_fichier)
{
    ifstream fichier(nom_fichier);

    if (!fichier.is_open())
    {
        cerr << "Impossible d'ouvrir le maillage " << nom_fichier << endl;
        exit(-1);
    }

    string ligne;

    while (getline(fichier, ligne))
    {
        if (ligne == "$Nodes")
        {
            int nb_nodes;
            fichier >> nb_nodes;

            for (int i = 0; i < nb_nodes; ++i)
            {
                int id;
                double z;
                Node node;
                fichier >> id >> node.x >> node.y >> z;
                _nodes.push_back(node);
            }
        }
        else if (ligne == "$Elements")
        {
            int nb_elements;
            fichier >> nb_elements;

            for (int i = 0; i < nb_elements; ++i)
            {
                int id, type, nb_tags, tag;
                fichier >> id >> type >> nb_tags;
                for (int j = 0; j < nb_tags; ++j)
                    fichier >> tag;

                if (type == 2) // 2 = triangle chez Gmsh
                {
                    int a, b, c;
                    fichier >> a >> b >> c;

                    Triangle tri;
                    tri.n[0] = a - 1; // Gmsh numérote à partir de 1
                    tri.n[1] = b - 1;
                    tri.n[2] = c - 1;
                    _triangles.push_back(tri);
                }
                else
                {
                    getline(fichier, ligne); // les points et les segments ne servent pas
                }
            }
        }
    }
}// lire_fichier



void Mesh::calculer_triangles()
{
    for (int i = 0; i < get_nb_triangles(); ++i)
    {
        Triangle& tri = _triangles[i];
        const Node& p1 = _nodes[tri.n[0]];
        const Node& p2 = _nodes[tri.n[1]];
        const Node& p3 = _nodes[tri.n[2]];

        tri.xc = (p1.x + p2.x + p3.x) / 3.0;
        tri.yc = (p1.y + p2.y + p3.y) / 3.0;
        tri.aire = 0.5 * ((p2.x - p1.x) * (p3.y - p1.y) - (p3.x - p1.x) * (p2.y - p1.y));

        // Aire négative = triangle dans le sens horaire, on le retourne
        if (tri.aire < 0)
        {
            swap(tri.n[1], tri.n[2]);
            tri.aire = -tri.aire;
        }

        for (int k = 0; k < 3; ++k)
        {
            Node& noeud = _nodes[tri.n[k]];
            noeud.triangles.push_back(i);
            noeud.aire += tri.aire / 3.0;
        }
    }
}// calculer_triangles



void Mesh::construire_aretes()
{
    // Numéro de l'arête qui relie deux noeuds (le plus petit numéro de noeud en premier)
    map<pair<int, int>, int> numero;

    for (int i = 0; i < get_nb_triangles(); ++i)
    {
        for (int k = 0; k < 3; ++k)
        {
            int a = _triangles[i].n[k];
            int b = _triangles[i].n[(k + 1) % 3];
            pair<int, int> cle(min(a, b), max(a, b));

            if (numero.count(cle) == 0)
            {
                // Première fois qu'on voit cette arête : le triangle i est à gauche
                Edge arete;
                arete.n1 = a;
                arete.n2 = b;
                arete.t_gauche = i;
                arete.t_droite = -1;

                numero[cle] = _edges.size();
                _edges.push_back(arete);
            }
            else
            {
                // Deuxième fois : le triangle i est de l'autre côté
                _edges[numero[cle]].t_droite = i;
            }
        }
    }
}// construire_aretes



void Mesh::calculer_aretes()
{
    for (int i = 0; i < get_nb_edges(); ++i)
    {
        Edge& e = _edges[i];
        const Node& a = _nodes[e.n1];
        const Node& b = _nodes[e.n2];

        double dx = b.x - a.x;
        double dy = b.y - a.y;

        e.longueur = sqrt(dx * dx + dy * dy);
        e.xm = (a.x + b.x) / 2.0;
        e.ym = (a.y + b.y) / 2.0;

        // t_gauche tourne dans le sens anti-horaire, donc cette normale sort de t_gauche
        e.nx =  dy / e.longueur;
        e.ny = -dx / e.longueur;

        // Point d'arrivée : le centre du triangle de droite, ou le milieu de l'arête sur le bord
        double x = e.xm;
        double y = e.ym;
        if (e.t_droite != -1)
        {
            x = _triangles[e.t_droite].xc;
            y = _triangles[e.t_droite].yc;
        }

        const Triangle& gauche = _triangles[e.t_gauche];
        e.d = (x - gauche.xc) * e.nx + (y - gauche.yc) * e.ny;
    }
}// calculer_aretes



int Mesh::get_nb_nodes() const
{
    return _nodes.size();
}

int Mesh::get_nb_triangles() const
{
    return _triangles.size();
}

int Mesh::get_nb_edges() const
{
    return _edges.size();
}

const Node& Mesh::get_node(int i) const
{
    return _nodes[i];
}

const Triangle& Mesh::get_triangle(int i) const
{
    return _triangles[i];
}

const Edge& Mesh::get_edge(int i) const
{
    return _edges[i];
}



void Mesh::sauvegarder(const string& nom_fichier) const
{
    ofstream fichier(nom_fichier);
    fichier << "# x y (une arête = 2 lignes, puis une ligne vide)\n";

    for (int i = 0; i < get_nb_edges(); ++i)
    {
        const Node& a = _nodes[_edges[i].n1];
        const Node& b = _nodes[_edges[i].n2];

        fichier << a.x << " " << a.y << "\n";
        fichier << b.x << " " << b.y << "\n\n";
    }
}// sauvegarder
