#include <iostream>

#include "../include/TimeScheme.h"

using namespace std;



TimeScheme * get_time_scheme( const Parameters & params )
{
    if (params.time_scheme == "EulerExplicit")
    {
        return new EulerExplicit();
    }
    else if (params.time_scheme == "RK3")
    {
        return new RK3();
    }
    else
    {
        cerr << "Schéma en temps inconnu : " << params.time_scheme << endl;
        exit(-2);
        return NULL;
    }
}// get_time_scheme



void TimeScheme::deriver(System& system, const Mesh& mesh,
                         const Eigen::Matrix2Xd& X, const Eigen::Matrix2Xd& V,
                         Eigen::Matrix2Xd& dX, Eigen::Matrix2Xd& dV) const
{
    // On place les corps aux positions X pour calculer la gravité à cet endroit
    system.set_positions(X);
    system.calculer_gravite(mesh);

    dX = V;
    dV = system.get_accelerations();
}// deriver



void EulerExplicit::avancer(System& system, const Mesh& mesh, double dt) const
{
    // u(n+1) = u(n) + dt * f(u(n))

    Eigen::Matrix2Xd X = system.get_positions();
    Eigen::Matrix2Xd V = system.get_vitesses();

    Eigen::Matrix2Xd dX, dV;
    deriver(system, mesh, X, V, dX, dV);

    system.set_positions(X + dt * dX);
    system.set_vitesses(V + dt * dV);
}// EulerExplicit::avancer



void RK3::avancer(System& system, const Mesh& mesh, double dt) const
{
    // RK3  :
    // u(n+1) = u(n) + dt/6 * (k1 + 4*k2 + k3)

    Eigen::Matrix2Xd X = system.get_positions();
    Eigen::Matrix2Xd V = system.get_vitesses();

    Eigen::Matrix2Xd dX1, dV1;
    deriver(system, mesh, X, V, dX1, dV1);
    Eigen::Matrix2Xd X2 = X + dt * dX1;
    Eigen::Matrix2Xd V2 = V + dt * dV1;

    Eigen::Matrix2Xd dX2, dV2;
    deriver(system, mesh, X2, V2, dX2, dV2);
    Eigen::Matrix2Xd X3 = X + dt * dX2;
    Eigen::Matrix2Xd V3 = V + dt * dV2;

    Eigen::Matrix2Xd dX3, dV3;
    deriver(system, mesh, X3, V3, dX3, dV3);

    system.set_positions(X + dt/6.0 * (dX1 + 4.0 * dX2 + dX3));
    system.set_vitesses(V + dt/6.0 * (dV1 + 4.0 * dV2 + dV3));

}// RK3::avancer




