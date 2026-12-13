#pragma once

#include "body.hpp"
#include "constants.hpp"
#include "vector3d.hpp"

#include <span>
#include <vector>

namespace nbody
{

struct PhysicsSettings
{
    double gravitationalConstant{constants::gravitationalConstant};
    //Plummer softening: prevents infinite forces during very close encounters, 0 means pure Newtonian gravity
    double softeningLength{0.0}; // [m]
};

//core function: works on raw positions so that integrators (e.g. RK4) can evaluate forces at intermediate states
std::vector<Vector3D> computeAccelerations(std::span<const Vector3D> positions, std::span<const double> masses, const PhysicsSettings& settings);
std::vector<Vector3D> computeAccelerations(std::span<const Body> bodies, const PhysicsSettings& settings);

double computeTotalMass(std::span<const Body> bodies);
double computeKineticEnergy(std::span<const Body> bodies);
double computePotentialEnergy(std::span<const Body> bodies, const PhysicsSettings& settings);
double computeTotalEnergy(std::span<const Body> bodies, const PhysicsSettings& settings);
Vector3D computeTotalMomentum(std::span<const Body> bodies);
Vector3D computeCenterOfMass(std::span<const Body> bodies);

//shifts positions and velocities so that the center of mass is at rest in the origin
void moveToCenterOfMassFrame(std::vector<Body>& bodies);

std::vector<double> extractMasses(std::span<const Body> bodies);
std::vector<Vector3D> extractPositions(std::span<const Body> bodies);
std::vector<Vector3D> extractVelocities(std::span<const Body> bodies);

}