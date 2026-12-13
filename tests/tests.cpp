//Unit tests without an external framework: every check prints the place of failure using std::source_location

#include "constants.hpp"
#include "physics.hpp"
#include "vector3d.hpp"

#include <cmath>
#include <cstdlib>
#include <format>
#include <iostream>
#include <source_location>
#include <string_view>
#include <vector>

namespace
{

int passedChecks{0};
int failedChecks{0};

void check(const bool condition, const std::string_view description, const std::source_location location = std::source_location::current())
{
    if (condition)
    {
        ++passedChecks;
        return;
    }
    ++failedChecks;
    std::cerr << std::format("FAILED: {} ({}:{})\n", description, location.file_name(), location.line());
}

constexpr double au{nbody::constants::astronomicalUnit};

//compile time tests - constexpr operators are evaluated by the compiler
static_assert(nbody::cross(nbody::Vector3D{1.0, 0.0, 0.0}, nbody::Vector3D{0.0, 1.0, 0.0}) == nbody::Vector3D{0.0, 0.0, 1.0});
static_assert(nbody::dot(nbody::Vector3D{1.0, 2.0, 3.0}, nbody::Vector3D{4.0, 5.0, 6.0}) == 32.0);
static_assert(nbody::Vector3D{1.0, 2.0, 3.0} * 2.0 - nbody::Vector3D{1.0, 1.0, 1.0} == nbody::Vector3D{1.0, 3.0, 5.0});

//Earth on a circular orbit around the Sun, in the center of mass frame
std::vector<nbody::Body> makeSunEarthSystem()
{
    const auto gravitationalParameter{nbody::constants::gravitationalConstant * (nbody::constants::solarMass + nbody::constants::earthMass)};
    const auto orbitalSpeed{std::sqrt(gravitationalParameter / au)};
    std::vector<nbody::Body> bodies{
        {"Sun", nbody::constants::solarMass, {}, {}},
        {"Earth", nbody::constants::earthMass, {au, 0.0, 0.0}, {0.0, orbitalSpeed, 0.0}}};
    nbody::moveToCenterOfMassFrame(bodies);
    return bodies;
}

void testVectorOperations()
{
    const nbody::Vector3D vector{3.0, 4.0, 12.0};
    check(nbody::norm(vector) == 13.0, "norm of (3, 4, 12) is 13");
    check(-vector == nbody::Vector3D{-3.0, -4.0, -12.0}, "unary minus");
    check(vector / 2.0 == nbody::Vector3D{1.5, 2.0, 6.0}, "division by scalar");
}

void testNewtonsThirdLaw()
{
    const std::vector<nbody::Body> bodies{
        {"A", 5.0e24, {0.0, 0.0, 0.0}, {}},
        {"B", 2.0e30, {1.0e11, 2.0e10, -3.0e9}, {}},
        {"C", 7.0e22, {-4.0e10, 1.0e11, 5.0e9}, {}}};
    const auto accelerations{nbody::computeAccelerations(bodies, nbody::PhysicsSettings{})};

    //sum of all forces in an isolated system must be zero
    nbody::Vector3D totalForce;
    for (std::size_t i{0}; i < bodies.size(); ++i)
    {
        totalForce += bodies[i].mass * accelerations[i];
    }
    const auto forceScale{bodies[0].mass * nbody::norm(accelerations[0])};
    check(nbody::norm(totalForce) < 1e-12 * forceScale, "forces sum up to zero");

    //acceleration of a small body near the Sun-like body points towards it and has magnitude G*M/r^2
    const auto expectedMagnitude{nbody::constants::gravitationalConstant * 2.0e30 / nbody::squaredNorm(bodies[1].position)};
    const auto relativeDifference{std::abs(nbody::norm(accelerations[0]) - expectedMagnitude) / expectedMagnitude};
    check(relativeDifference < 0.01, "acceleration magnitude matches G*M/r^2 (within the perturbation of body C)");
}

void testCenterOfMassFrame()
{
    const auto bodies{makeSunEarthSystem()};
    check(nbody::norm(nbody::computeTotalMomentum(bodies)) < 1e-6 * nbody::constants::earthMass, "total momentum is zero after centering");
    check(nbody::norm(nbody::computeCenterOfMass(bodies)) < 1e-6, "center of mass is in the origin after centering");
}

void testCircularOrbitEnergy()
{
    //virial theorem for a circular orbit: kinetic energy = -potential energy / 2
    const auto bodies{makeSunEarthSystem()};
    const auto kineticEnergy{nbody::computeKineticEnergy(bodies)};
    const auto potentialEnergy{nbody::computePotentialEnergy(bodies, nbody::PhysicsSettings{})};
    check(std::abs(kineticEnergy + 0.5 * potentialEnergy) < 1e-9 * kineticEnergy, "circular orbit: K = -U/2");
    check(nbody::computeTotalEnergy(bodies, nbody::PhysicsSettings{}) < 0.0, "bound orbit has negative total energy");
}

}

int main()
{
    testVectorOperations();
    testNewtonsThirdLaw();
    testCenterOfMassFrame();
    testCircularOrbitEnergy();

    std::cout << std::format("{} checks passed, {} failed\n", passedChecks, failedChecks);
    return failedChecks == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}