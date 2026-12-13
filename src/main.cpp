#include "body.hpp"
#include "constants.hpp"
#include "integrators.hpp"
#include "physics.hpp"
#include "vector3d.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <format>
#include <iostream>
#include <vector>
#include <string_view>
#include <variant>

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

//constrained abbreviated function template: accepts only types satisfying the Integrator concept
void simulateOneYear(const nbody::Integrator auto& integrator)
{
    auto bodies{makeSunEarthSystem()};
    const nbody::PhysicsSettings settings{};
    const auto timeStep{nbody::constants::secondsPerDay};
    const auto initialEnergy{nbody::computeTotalEnergy(bodies, settings)};

    double maximumEnergyError{0.0};
    for (int day{1}; day <= 365; ++day)
    {
        integrator.step(bodies, timeStep, settings);
        const auto energyError{(nbody::computeTotalEnergy(bodies, settings) - initialEnergy) / std::abs(initialEnergy)};
        maximumEnergyError = std::max(maximumEnergyError, std::abs(energyError));
    }

    const auto distance{nbody::norm(bodies[1].position - bodies[0].position) / nbody::constants::astronomicalUnit};
    std::cout << std::format("{:<18}{:>13}{:>18.6f}{:>20.3e}\n", integrator.name(), integrator.forceEvaluationsPerStep, distance, maximumEnergyError);
}

}

//usage: nbody_sim              - compare all integrators
//       nbody_sim <integrator> - run only the chosen one (euler, symplectic-euler, verlet, rk4)
int main(int argc, char* argv[])
{
    auto integrators{nbody::allIntegrators()};
    if (argc > 1)
    {
        const auto chosen{nbody::makeIntegrator(std::string_view{argv[1]})};
        if (!chosen.has_value())
        {
            std::cerr << "error: " << chosen.error() << "\n";
            return EXIT_FAILURE;
        }
        integrators = {*chosen};
    }

    std::cout << "Sun and Earth, time step 1 day, 365 steps\n";
    std::cout << std::format("{:<18}{:>13}{:>18}{:>20}\n", "integrator", "forces/step", "distance [AU]", "max energy error");
    for (const auto& integrator : integrators)
    {
        //std::visit calls the lambda with the concrete type stored in the variant
        std::visit([](const auto& concreteIntegrator) { simulateOneYear(concreteIntegrator); }, integrator);
    }
    return EXIT_SUCCESS;
}