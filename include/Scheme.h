#pragma once

#include "../include/Parameter.h"
#include "../include/Mesh.h"
#include "../include/System.h"

class Scheme
{
    public:
    virtual ~Scheme() {}  // Destructeur virtuel
    virtual double flux(const Mesh& mesh, int i_arete, const System& system) const = 0;

};

Scheme * get_scheme( const Parameters & params );


class SchemeCentered : public Scheme
{
    public:
    double flux(const Mesh& mesh, int i_arete, const System& system) const override;
};