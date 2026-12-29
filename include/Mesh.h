#pragma once

#include <vector>
#include <string>

using namespace std;


class Node
{
    public:
    double x, y;
    vector<int> triangles;  // Triangles qui touchent ce noeud
    double aire = 0.0;      // Un tiers de l'aire de ces triangles
};


class Triangle
{
    public:
    int n[3];               // Les 3 noeuds, dans le sens anti-horaire
    double xc, yc;          // Centre (barycentre)
    double aire;
};


class Edge
{
    public:
    int n1, n2;             // Les 2 noeuds
    int t_gauche, t_droite; // Triangles de chaque côté (t_droite = -1 sur le bord)
    double longueur;
    double xm, ym;          // Milieu
    double nx, ny;          // Normale, de t_gauche vers t_droite
    double d;               // Distance entre les 2 centres (entre le centre et le milieu sur le bord)
};


class Mesh
{
    private:

    vector<Node> _nodes;
    vector<Triangle> _triangles;
    vector<Edge> _edges;

    void lire_fichier(const string& nom_fichier);   // Lit les noeuds et les triangles
    void calculer_triangles();                      // Aires et centres
    void construire_aretes();                       // Trouve les arêtes et leurs 2 triangles
    void calculer_aretes();                         // Longueurs, normales, distances

    public:

    Mesh(const string& nom_fichier);

    int get_nb_nodes() const;
    int get_nb_triangles() const;
    int get_nb_edges() const;
    const Node& get_node(int i) const;
    const Triangle& get_triangle(int i) const;
    const Edge& get_edge(int i) const;

    void sauvegarder(const string& nom_fichier) const;  // Pour tracer le maillage avec gnuplot
};
