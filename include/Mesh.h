#pragma once

#include <vector>
#include <string>


using namespace std;



class Node
{
    public:    
    int id;         // Identifiant du noeud
    double x, y;    // Coordonnées du noeud
    vector<int> triangles;  // Triangles qui ont ce noeud comme sommet
    double aire = 0.0;      // Aire de la cellule duale du noeud : somme des aire/3 des triangles autour
};


class Triangle
{
    public:
    int id;             // Identifiant du triangle
    int n1, n2, n3;     // Identifiants des noeuds du triangle
    int aretes[3];      // Arêtes : [0] = (n1,n2), [1] = (n2,n3), [2] = (n3,n1)
    int voisins[3];     // Triangle voisin à travers chaque arête (-1 si bord)
    double xc, yc;      // Barycentre
    double aire;        // Aire
};


class Edge
{
    public:
    int n1, n2;             // Noeuds de l'arête
    int tag;                // Tag physique Gmsh (0 si arête intérieure)
    int t_gauche, t_droite; // Triangles adjacents (t_droite = -1 si bord)
    double nx, ny;          // Normale unitaire, orientée de t_gauche vers t_droite (sortante au bord)
    double longueur;        // Longueur de l'arête
    double xm, ym;          // Milieu de l'arête
    double d;               // Distance entre centres projetée sur la normale (centre -> milieu au bord)
};



class Mesh
{
    private:

    vector<Node> _nodes;
    vector<Triangle> _triangles;
    vector<Edge> _edges;    // Toutes les arêtes (intérieures + bord)

    // Construit les arêtes, la connectivité et la géométrie à partir des triangles
    void construire_aretes(const vector<Edge>& aretes_bord);

    public:

    // Constructeur
    Mesh(const string& nom_fichier);

    // Getters
    int get_nb_nodes() const;
    int get_nb_triangles() const;
    int get_nb_edges() const;
    const Node& get_node(int i) const;
    const Triangle& get_triangle(int i) const;
    const Edge& get_edge(int i) const;

    // Fonctions
    double calculer_aire(int i) const;
    double calculer_longueur(int i) const;

    // Écrit les arêtes (2 points + ligne vide) pour les tracer avec gnuplot
    void sauvegarder(const string& nom_fichier) const;

};