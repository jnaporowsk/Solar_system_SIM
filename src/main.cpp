#include "body.hpp"
#include "constants.hpp"
#include "physics.hpp"
#include "vector3d.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>

int main()
{
    //Sun and Earth, Earth on a circular orbit with the speed v = sqrt(G * (M + m) / r)
    const auto distance{nbody::constants::astronomicalUnit};
    const auto gravitationalParameter{nbody::constants::gravitationalConstant * (nbody::constants::solarMass + nbody::constants::earthMass)};
    const auto orbitalSpeed{std::sqrt(gravitationalParameter / distance)};

    std::vector<nbody::Body> bodies{
        {"Sun", nbody::constants::solarMass, {}, {}},
        {"Earth", nbody::constants::earthMass, {distance, 0.0, 0.0}, {0.0, orbitalSpeed, 0.0}}};

    std::cout << "orbital speed of Earth: " << orbitalSpeed << " m/s\n";
    std::cout << "momentum before centering: " << nbody::computeTotalMomentum(bodies) << " kg m/s\n";
    nbody::moveToCenterOfMassFrame(bodies);
    std::cout << "momentum after centering:  " << nbody::computeTotalMomentum(bodies) << " kg m/s\n";
    std::cout << "center of mass:            " << nbody::computeCenterOfMass(bodies) << " m\n";

    const nbody::PhysicsSettings settings{};
    const auto accelerations{nbody::computeAccelerations(bodies, settings)};
    std::cout << "\nacceleration of Earth: " << nbody::norm(accelerations[1]) << " m/s^2"
              << " (expected v^2/r = " << orbitalSpeed * orbitalSpeed / distance << ")\n";

    const auto kineticEnergy{nbody::computeKineticEnergy(bodies)};
    const auto potentialEnergy{nbody::computePotentialEnergy(bodies, settings)};
    std::cout << "kinetic energy:   " << kineticEnergy << " J\n";
    std::cout << "potential energy: " << potentialEnergy << " J\n";
    std::cout << "total energy:     " << kineticEnergy + potentialEnergy << " J (negative = bound orbit)\n";
    return EXIT_SUCCESS;
}