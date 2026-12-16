#include <iostream>

#include "../include/Mesh.h"
#include "../include/Scheme.h"


Scheme * get_scheme( const Parameters & params )
{
    if (params.scheme_name == "Centered") 
    {
        return new SchemeCentered();
    }
    else 
    {
        std::cerr << "Scheme inconnu : " << params.scheme_name << std::endl;
        exit(-2);
        return NULL;
    }
}

double SchemeCentered::flux(const Mesh& mesh, int i_arete, double phi_G, double phi_D) const
{
    const Edge& e = mesh.get_edge(i_arete);

    // d = distance entre les deux centres (centre -> milieu de l'arête au bord)
    return e.longueur * (phi_D - phi_G) / e.d;
}
