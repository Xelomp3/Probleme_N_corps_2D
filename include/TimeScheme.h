#pragma once

#include <string>
#include <Eigen/Dense>

#include "Mesh.h"
#include "System.h"

using namespace std;


// Classe mère des schémas en temps.
// On résout dX/dt = V et dV/dt = A(X), où A(X) vient du calcul de la gravité.
class TimeScheme
{
    protected:

    // Accélération des corps s'ils étaient aux positions X
    Eigen::Matrix2Xd acceleration(System& system, const Mesh& mesh, const Eigen::Matrix2Xd& X) const;

    public:

    virtual ~TimeScheme() {}

    // Avance le système d'un pas de temps
    virtual void avancer(System& system, const Mesh& mesh, double dt) const = 0;
};


class EulerExplicit : public TimeScheme
{
    public:
    void avancer(System& system, const Mesh& mesh, double dt) const override;
};


class RK3 : public TimeScheme
{
    public:
    void avancer(System& system, const Mesh& mesh, double dt) const override;
};


class RK4 : public TimeScheme
{
    public:
    void avancer(System& system, const Mesh& mesh, double dt) const override;
};


class LeapFrog : public TimeScheme
{
    public:
    void avancer(System& system, const Mesh& mesh, double dt) const override;
};


TimeScheme * get_time_scheme(const string& nom);
