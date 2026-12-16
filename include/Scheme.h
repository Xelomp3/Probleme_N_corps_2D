#pragma once

#include "../include/Parameter.h"
#include "../include/Mesh.h"


// Un schéma donne le flux de grad(phi).n à travers une arête (n orientée de t_gauche vers t_droite),
// à partir de la valeur de phi de chaque côté :
//   phi_G : valeur dans t_gauche
//   phi_D : valeur dans t_droite, ou valeur imposée au milieu de l'arête si c'est un bord
// Le flux doit être linéaire en (phi_G, phi_D) : System s'en sert pour assembler la matrice de Poisson.
class Scheme
{
    public:
    virtual ~Scheme() {}  // Destructeur virtuel
    virtual double flux(const Mesh& mesh, int i_arete, double phi_G, double phi_D) const = 0;

};

Scheme * get_scheme( const Parameters & params );


// Flux à deux points : L * (phi_D - phi_G) / d
class SchemeCentered : public Scheme
{
    public:
    double flux(const Mesh& mesh, int i_arete, double phi_G, double phi_D) const override;
};
