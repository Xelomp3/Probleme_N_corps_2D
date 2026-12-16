#include <fstream>
#include <iostream>
#include <cmath>
#include <map>

using namespace std;

#include "../include/Mesh.h"




Mesh::Mesh(const string& nom_fichier)
{
    // Implémentation du constructeur pour lire les données du fichier et remplir les vecteurs _nodes, _triangles et _edges
    ifstream fichier(nom_fichier);

    // On s'assure que le fichier est bien ouvert
    if (!fichier.is_open()) 
    {
        throw runtime_error("Impossible d'ouvrir le fichier: " + nom_fichier);
    }

    vector<Edge> aretes_bord; // Arêtes de bord lues dans Gmsh (servent à récupérer les tags)

    string ligne; // Variable pour stocker chaque ligne du fichier

    while (getline(fichier, ligne)) 
    {
        if (ligne=="$Nodes")
        {
            int nb_nodes;
            fichier >> nb_nodes; // Lire le nombre de noeuds

            for (int i = 0; i < nb_nodes; ++i) 
            {
                int id_gmsh;
                double x, y, z;

                fichier >> id_gmsh >> x >> y >> z; // Lire l'identifiant Gmsh et les coordonnées du noeud

                Node node;

                node.x = x;
                node.y = y; 

                node.id = _nodes.size(); 

                _nodes.push_back(node); // Ajouter le noeud au vecteur _nodes
            }
        }
        else if (ligne=="$Elements")
        {
            int nb_elements;
            fichier >> nb_elements; // Lire le nombre d'éléments

            for (int i = 0; i < nb_elements; ++i) 
            {
                int id_gmsh, type, nb_tags;
                fichier >> id_gmsh >> type >> nb_tags; // Lire l'identifiant Gmsh, le type et le nombre de tags

                vector<int> tags(nb_tags); // Créer un vecteur pour stocker les tags
                for (int j = 0; j < nb_tags; ++j)
                {
                    fichier >> tags[j]; // Lire chaque tag
                }

                if (type == 1) // Type 1 = Edge (arrete de bord)
                {
                    int n1, n2;
                    fichier >> n1 >> n2; // Lire les identifiants Gmsh des noeuds de l'arête

                    Edge edge;
                    edge.n1 = n1 - 1;
                    edge.n2 = n2 - 1;
                    edge.tag = tags[0]; // Assigner le tag physique à l'arête
                    
                    aretes_bord.push_back(edge); // On la garde de côté pour récupérer son tag plus tard
                
                }
                else if (type == 2) // Type 2 = Triangle
                {
                    int n1, n2, n3;
                    fichier >> n1 >> n2 >> n3; // Lire les identifiants Gmsh des noeuds du triangle

                    Triangle triangle;
                    triangle.n1 = n1 - 1;
                    triangle.n2 = n2 - 1;
                    triangle.n3 = n3 - 1;

                    triangle.id = _triangles.size();

                    // 1. orientation anti-horaire pour le calcul de l'aire
                    const Node& p1 = _nodes[triangle.n1];
                    const Node& p2 = _nodes[triangle.n2];
                    const Node& p3 = _nodes[triangle.n3];
                    double determinant = (p2.x - p1.x) * (p3.y - p1.y) - (p3.x - p1.x) * (p2.y - p1.y);
                    if (determinant < 0)
                        swap(triangle.n2, triangle.n3);

                    _triangles.push_back(triangle);
                    
                }
                else if (type == 15) // Type 15 = Point
                {
                    int n1;
                    fichier >> n1; // Lire l'identifiant Gmsh du noeud du point
                }
            }
        }
    }

    construire_aretes(aretes_bord); // Construire les arêtes, la connectivité et la géométrie à partir des triangles

    // Pour chaque noeud : la liste des triangles autour et l'aire de sa cellule duale
    // (sert au dépôt de masse avec les coordonnées barycentriques)
    for (int i = 0; i < _triangles.size(); ++i)
    {
        const Triangle& tri = _triangles[i];
        int sommets[3] = { tri.n1, tri.n2, tri.n3 };

        for (int k = 0; k < 3; ++k)
        {
            _nodes[sommets[k]].triangles.push_back(i);
            _nodes[sommets[k]].aire += tri.aire / 3.0;
        }
    }

}// Mesh::Mesh



void Mesh::construire_aretes(const vector<Edge>& aretes_bord)
{
    // On associe à chaque couple de noeuds (le plus petit en premier) l'indice de l'arête dans _edges
    map<pair<int, int>, int> num_arete;

    // Aire, centre et arêtes de chaque triangle
    for (int i = 0; i < _triangles.size(); ++i)
    {
        Triangle& tri = _triangles[i];

        const Node& p1 = _nodes[tri.n1];
        const Node& p2 = _nodes[tri.n2];
        const Node& p3 = _nodes[tri.n3];

        tri.aire = 0.5 * ((p2.x - p1.x) * (p3.y - p1.y) - (p3.x - p1.x) * (p2.y - p1.y));

        tri.xc = (p1.x + p2.x + p3.x) / 3.0; // barycentre
        tri.yc = (p1.y + p2.y + p3.y) / 3.0;

        // Les 3 arêtes du triangle, parcourues dans le sens anti-horaire
        int debut[3] = { tri.n1, tri.n2, tri.n3 };
        int fin[3]   = { tri.n2, tri.n3, tri.n1 };

        for (int k = 0; k < 3; ++k)
        {
            int a = debut[k];
            int b = fin[k];

            pair<int, int> cle(min(a, b), max(a, b));

            if (num_arete.count(cle) == 0)
            {
                // Arête pas encore vue
                Edge arete;
                arete.n1 = a;
                arete.n2 = b;
                arete.tag = 0;          // 0 = arête intérieure par défaut
                arete.t_gauche = i;
                arete.t_droite = -1;    // pas encore de voisin

                num_arete[cle] = _edges.size();
                tri.aretes[k] = _edges.size();

                _edges.push_back(arete);
            }
            else
            {
                // Arête déjà vue par un autre triangle
                int j = num_arete[cle];
                _edges[j].t_droite = i;
                tri.aretes[k] = j;
            }
        }
    }


    // Voisins : pour chaque arête du triangle, le voisin est le triangle de l'autre côté
    for (int i = 0; i < _triangles.size(); ++i)
    {
        for (int k = 0; k < 3; ++k)
        {
            const Edge& arete = _edges[_triangles[i].aretes[k]];

            if (arete.t_gauche == i)
                _triangles[i].voisins[k] = arete.t_droite;
            else
                _triangles[i].voisins[k] = arete.t_gauche;
        }
    }


    // On récupère les tags physiques des arêtes de bord lues dans Gmsh
    for (int i = 0; i < aretes_bord.size(); ++i)
    {
        int a = aretes_bord[i].n1;
        int b = aretes_bord[i].n2;

        pair<int, int> cle(min(a, b), max(a, b));

        if (num_arete.count(cle) == 1)
            _edges[num_arete[cle]].tag = aretes_bord[i].tag;
    }


    // Longueur, milieu, normale et distance entre centres
    for (int i = 0; i < _edges.size(); ++i)
    {
        Edge& arete = _edges[i];

        const Node& a = _nodes[arete.n1];
        const Node& b = _nodes[arete.n2];

        double dx = b.x - a.x;
        double dy = b.y - a.y;

        arete.longueur = sqrt(dx * dx + dy * dy);

        arete.xm = (a.x + b.x) / 2.0;
        arete.ym = (a.y + b.y) / 2.0;

        // L'arête est parcourue dans le sens anti-horaire par t_gauche,
        // donc (dy, -dx) pointe vers l'extérieur de t_gauche
        arete.nx =  dy / arete.longueur;
        arete.ny = -dx / arete.longueur;

        const Triangle& tg = _triangles[arete.t_gauche];

        if (arete.t_droite != -1)
        {
            // Arête intérieure : distance entre les deux centres, projetée sur la normale
            const Triangle& td = _triangles[arete.t_droite];
            arete.d = (td.xc - tg.xc) * arete.nx + (td.yc - tg.yc) * arete.ny;
        }
        else
        {
            // Arête de bord : distance entre le centre et le milieu de l'arête
            arete.d = (arete.xm - tg.xc) * arete.nx + (arete.ym - tg.yc) * arete.ny;
        }
    }
}// construire_aretes



int Mesh::get_nb_nodes() const 
{ 
    return _nodes.size(); 
}// get_nb_nodes



int Mesh::get_nb_triangles() const 
{ 
    return _triangles.size(); 
}// get_nb_triangles



int Mesh::get_nb_edges() const 
{ 
    return _edges.size(); 
}// get_nb_edges



const Node& Mesh::get_node(int i) const 
{ 
    return _nodes[i]; 
}// get_node



const Triangle& Mesh::get_triangle(int i) const 
{ 
    return _triangles[i]; 
}// get_triangle



const Edge& Mesh::get_edge(int i) const 
{ 
    return _edges[i]; 
}// get_edge



double Mesh::calculer_aire(int i) const
{
    const Triangle& triangle = _triangles[i];
    const Node& p1 = _nodes[triangle.n1];
    const Node& p2 = _nodes[triangle.n2];
    const Node& p3 = _nodes[triangle.n3];

    // Aire = moitié du déterminant (positif car les triangles sont orientés anti-horaire à la lecture)
    double determinant = (p2.x - p1.x) * (p3.y - p1.y) - (p3.x - p1.x) * (p2.y - p1.y);
    return 0.5 * determinant;
}// calculer_aire


double Mesh::calculer_longueur(int i) const
{
    const Edge& edge = _edges[i];
    const Node& node1 = _nodes[edge.n1];
    const Node& node2 = _nodes[edge.n2];

    return sqrt(pow(node2.x - node1.x, 2) + pow(node2.y - node1.y, 2)); // longueur de l'arête
}// calculer_longueur



void Mesh::sauvegarder(const string& nom_fichier) const
{
    ofstream fichier(nom_fichier);

    if (!fichier.is_open())
    {
        throw runtime_error("Impossible d'écrire le fichier: " + nom_fichier);
    }

    fichier << "# x y (une arête = 2 lignes, puis une ligne vide)\n";

    for (int i = 0; i < _edges.size(); ++i)
    {
        const Node& a = _nodes[_edges[i].n1];
        const Node& b = _nodes[_edges[i].n2];

        fichier << a.x << " " << a.y << "\n";
        fichier << b.x << " " << b.y << "\n\n";
    }
}// sauvegarder
