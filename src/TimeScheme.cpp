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
    else if (params.time_scheme == "RK4")
    {
        return new RK4();
    }
    else if (params.time_scheme == "leapfrog")
    {
        return new leapfrog();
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
    // RK3 de Kutta (ordre 3) :
    // k1 = f(u(n))
    // k2 = f(u(n) + dt/2 * k1)
    // k3 = f(u(n) - dt * k1 + 2 dt * k2)
    // u(n+1) = u(n) + dt/6 * (k1 + 4*k2 + k3)

    Eigen::Matrix2Xd X = system.get_positions();
    Eigen::Matrix2Xd V = system.get_vitesses();

    Eigen::Matrix2Xd kX1, kV1;
    deriver(system, mesh, X, V, kX1, kV1);
    Eigen::Matrix2Xd X2 = X + dt/2.0 * kX1;
    Eigen::Matrix2Xd V2 = V + dt/2.0 * kV1;

    Eigen::Matrix2Xd kX2, kV2;
    deriver(system, mesh, X2, V2, kX2, kV2);
    Eigen::Matrix2Xd X3 = X - dt * kX1 + 2.0 * dt * kX2;
    Eigen::Matrix2Xd V3 = V - dt * kV1 + 2.0 * dt * kV2;

    Eigen::Matrix2Xd kX3, kV3;
    deriver(system, mesh, X3, V3, kX3, kV3);

    system.set_positions(X + dt/6.0 * (kX1 + 4.0 * kX2 + kX3));
    system.set_vitesses(V + dt/6.0 * (kV1 + 4.0 * kV2 + kV3));

}// RK3::avancer



void RK4::avancer(System& system, const Mesh& mesh, double dt) const
{
    // RK4 :
    // u(n+1) = u(n) + dt/6 * (k1 + 2*k2 + 2*k3 + k4)

    Eigen::Matrix2Xd X = system.get_positions();
    Eigen::Matrix2Xd V = system.get_vitesses();

    Eigen::Matrix2Xd kX1, kV1;
    deriver(system, mesh, X, V, kX1, kV1);
    Eigen::Matrix2Xd X2 = X + dt/2.0 * kX1;
    Eigen::Matrix2Xd V2 = V + dt/2.0 * kV1; 

    Eigen::Matrix2Xd kX2, kV2;
    deriver(system, mesh, X2, V2, kX2, kV2);
    Eigen::Matrix2Xd X3 = X + dt/2.0 * kX2;
    Eigen::Matrix2Xd V3 = V + dt/2.0 * kV2;

    Eigen::Matrix2Xd kX3, kV3;
    deriver(system, mesh, X3, V3, kX3, kV3);
    Eigen::Matrix2Xd X4 = X + dt * kX3;
    Eigen::Matrix2Xd V4 = V + dt * kV3;

    Eigen::Matrix2Xd kX4, kV4;
    deriver(system, mesh, X4, V4, kX4, kV4);    
    
    system.set_positions(X + dt/6.0 * (kX1 + 2.0 * kX2 + 2.0 * kX3 + kX4));
    system.set_vitesses(V + dt/6.0 * (kV1 + 2.0 * kV2 + 2.0 * kV3 + kV4));

}// RK4::avancer



void leapfrog::avancer(System& system, const Mesh& mesh, double dt) const
{
    // Leapfrog KDK :
    // V(n+1/2) = V(n)     + dt/2 * A(X(n))
    // X(n+1)   = X(n)     + dt   * V(n+1/2)
    // V(n+1)   = V(n+1/2) + dt/2 * A(X(n+1))

    Eigen::Matrix2Xd X = system.get_positions();
    Eigen::Matrix2Xd V = system.get_vitesses();

    // A(X(n)) est déjà stockée dans System (calculée dans Main avant la boucle,
    // puis à la fin du pas précédent) : pas de nouvelle résolution de Poisson ici
    Eigen::Matrix2Xd V_half = V + 0.5 * dt * system.get_accelerations();
    Eigen::Matrix2Xd X_new  = X + dt * V_half;

    // Gravité aux nouvelles positions : seule résolution de Poisson du pas
    system.set_positions(X_new);
    system.calculer_gravite(mesh);

    system.set_vitesses(V_half + 0.5 * dt * system.get_accelerations());
}// leapfrog::avancer