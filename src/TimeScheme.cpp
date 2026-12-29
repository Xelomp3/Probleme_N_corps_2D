#include <iostream>

#include "../include/TimeScheme.h"

using namespace std;



TimeScheme * get_time_scheme(const string& nom)
{
    if (nom == "EulerExplicit")
        return new EulerExplicit();
    if (nom == "RK3")
        return new RK3();
    if (nom == "RK4")
        return new RK4();
    if (nom == "leapfrog")
        return new LeapFrog();

    cerr << "Schéma en temps inconnu : " << nom << endl;
    exit(-2);
}// get_time_scheme



Eigen::Matrix2Xd TimeScheme::acceleration(System& system, const Mesh& mesh, const Eigen::Matrix2Xd& X) const
{
    system.set_positions(X);
    system.calculer_gravite(mesh);
    return system.get_accelerations();
}// acceleration



void EulerExplicit::avancer(System& system, const Mesh& mesh, double dt) const
{
    Eigen::Matrix2Xd X = system.get_positions();
    Eigen::Matrix2Xd V = system.get_vitesses();
    Eigen::Matrix2Xd A = acceleration(system, mesh, X);

    system.set_positions(X + dt * V);
    system.set_vitesses(V + dt * A);
}// EulerExplicit::avancer



void RK3::avancer(System& system, const Mesh& mesh, double dt) const
{
    // kX = pentes pour les positions, kV = pentes pour les vitesses
    Eigen::Matrix2Xd X = system.get_positions();
    Eigen::Matrix2Xd V = system.get_vitesses();

    Eigen::Matrix2Xd kX1 = V;
    Eigen::Matrix2Xd kV1 = acceleration(system, mesh, X);

    Eigen::Matrix2Xd kX2 = V + dt/2 * kV1;
    Eigen::Matrix2Xd kV2 = acceleration(system, mesh, X + dt/2 * kX1);

    Eigen::Matrix2Xd kX3 = V - dt * kV1 + 2*dt * kV2;
    Eigen::Matrix2Xd kV3 = acceleration(system, mesh, X - dt * kX1 + 2*dt * kX2);

    system.set_positions(X + dt/6 * (kX1 + 4*kX2 + kX3));
    system.set_vitesses (V + dt/6 * (kV1 + 4*kV2 + kV3));
}// RK3::avancer



void RK4::avancer(System& system, const Mesh& mesh, double dt) const
{
    Eigen::Matrix2Xd X = system.get_positions();
    Eigen::Matrix2Xd V = system.get_vitesses();

    Eigen::Matrix2Xd kX1 = V;
    Eigen::Matrix2Xd kV1 = acceleration(system, mesh, X);

    Eigen::Matrix2Xd kX2 = V + dt/2 * kV1;
    Eigen::Matrix2Xd kV2 = acceleration(system, mesh, X + dt/2 * kX1);

    Eigen::Matrix2Xd kX3 = V + dt/2 * kV2;
    Eigen::Matrix2Xd kV3 = acceleration(system, mesh, X + dt/2 * kX2);

    Eigen::Matrix2Xd kX4 = V + dt * kV3;
    Eigen::Matrix2Xd kV4 = acceleration(system, mesh, X + dt * kX3);

    system.set_positions(X + dt/6 * (kX1 + 2*kX2 + 2*kX3 + kX4));
    system.set_vitesses (V + dt/6 * (kV1 + 2*kV2 + 2*kV3 + kV4));
}// RK4::avancer



void LeapFrog::avancer(System& system, const Mesh& mesh, double dt) const
{
    // Demi-pas en vitesse, pas complet en position, puis l'autre demi-pas en vitesse.
    // L'accélération au début du pas est celle calculée à la fin du pas d'avant.
    Eigen::Matrix2Xd X = system.get_positions();
    Eigen::Matrix2Xd V = system.get_vitesses();
    Eigen::Matrix2Xd A = system.get_accelerations();

    Eigen::Matrix2Xd V_demi = V + dt/2 * A;
    Eigen::Matrix2Xd X_new  = X + dt * V_demi;
    Eigen::Matrix2Xd A_new  = acceleration(system, mesh, X_new); // place aussi les corps en X_new

    system.set_vitesses(V_demi + dt/2 * A_new);
}// LeapFrog::avancer
