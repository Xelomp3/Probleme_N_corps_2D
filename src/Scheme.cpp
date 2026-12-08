#include "../include/Mesh.h"
#include "../include/Scheme.h"
#include "../include/System.h"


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

double SchemeCentered::flux(const Mesh& mesh, int i_arete, const System& system) const
{
    const Edge& e = mesh.get_edge(i_arete);

    double phi_G = system.phi(e.t_gauche);

    // Bord : phi imposé par System::calculer_bord (d = distance centre -> milieu de l'arête)
    double phi_D = (e.t_droite >= 0) ? system.phi(e.t_droite) : system.phi_bord(i_arete);

    // Flux de grad(phi).n à travers l'arête
    return e.longueur * (phi_D - phi_G) / e.d;
}