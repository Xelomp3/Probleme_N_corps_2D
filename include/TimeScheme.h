#pragma once

#include <Eigen/Dense>

#include "Parameter.h"
#include "Mesh.h"
#include "System.h"


// Classe mère des schémas en temps.
// On résout le système d'EDO :  dX/dt = V   et   dV/dt = A(X)
// où A(X) est l'accélération donnée par la gravité (System::calculer_gravite).
class TimeScheme
{
    protected:

    // Calcule les dérivées (dX, dV) = (V, A(X)) pour des positions X et des vitesses V données
    void deriver(System& system, const Mesh& mesh,
                 const Eigen::Matrix2Xd& X, const Eigen::Matrix2Xd& V,
                 Eigen::Matrix2Xd& dX, Eigen::Matrix2Xd& dV) const;

    public:

    virtual ~TimeScheme() {}  // Destructeur virtuel

    // Fait avancer les positions et les vitesses du système d'un pas de temps dt
    virtual void avancer(System& system, const Mesh& mesh, double dt) const = 0;
};

TimeScheme * get_time_scheme( const Parameters & params );



// Euler explicite (ordre 1)
class EulerExplicit : public TimeScheme
{
    public:
    void avancer(System& system, const Mesh& mesh, double dt) const override;
};



// Runge-Kutta d'ordre 3
class RK3 : public TimeScheme
{
    public:
    void avancer(System& system, const Mesh& mesh, double dt) const override;
};



// Runge-Kutta d'ordre 4
class RK4 : public TimeScheme
{
    public:
    void avancer(System& system, const Mesh& mesh, double dt) const override;
};



class leapfrog : public TimeScheme
{
    public:
    void avancer(System& system, const Mesh& mesh, double dt) const override;
};