#include "body.hpp"
#include "constants.hpp"
#include "integrators.hpp"
#include "physics.hpp"
#include "vector3d.hpp"

#include <cmath>
#include <cstdlib>
#include <format>
#include <iostream>
#include <vector>

namespace
{

//Earth on a circular orbit around the Sun, in the center of mass frame
std::vector<nbody::Body> makeSunEarthSystem()
{
    const auto distance{nbody::constants::astronomicalUnit};
    const auto gravitationalParameter{nbody::constants::gravitationalConstant * (nbody::constants::solarMass + nbody::constants::earthMass)};
    const auto orbitalSpeed{std::sqrt(gravitationalParameter / distance)};
    std::vector<nbody::Body> bodies{
        {"Sun", nbody::constants::solarMass, {}, {}},
        {"Earth", nbody::constants::earthMass, {distance, 0.0, 0.0}, {0.0, orbitalSpeed, 0.0}}};
    nbody::moveToCenterOfMassFrame(bodies);
    return bodies;
}

}

int main()
{
    auto bodies{makeSunEarthSystem()};
    const nbody::PhysicsSettings settings{};
    const nbody::ExplicitEulerIntegrator integrator;

    const auto timeStep{nbody::constants::secondsPerDay};
    const auto initialEnergy{nbody::computeTotalEnergy(bodies, settings)};

    std::cout << std::format("integrator: {}, time step: 1 day\n", integrator.name());
    std::cout << std::format("{:>6}{:>18}{:>20}\n", "day", "distance [AU]", "energy error");
    for (int day{1}; day <= 365; ++day)
    {
        integrator.step(bodies, timeStep, settings);
        if (day % 73 == 0)
        {
            const auto distance{nbody::norm(bodies[1].position - bodies[0].position) / nbody::constants::astronomicalUnit};
            const auto energyError{(nbody::computeTotalEnergy(bodies, settings) - initialEnergy) / std::abs(initialEnergy)};
            std::cout << std::format("{:>6}{:>18.6f}{:>20.3e}\n", day, distance, energyError);
        }
    }
    return EXIT_SUCCESS;
}