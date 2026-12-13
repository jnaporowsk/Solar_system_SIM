#include "body.hpp"
#include "constants.hpp"
#include "integrators.hpp"
#include "physics.hpp"
#include "simulation.hpp"
#include "vector3d.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <format>
#include <iostream>
#include <string_view>
#include <variant>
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

void printSummary(const nbody::SimulationResult& result, const std::string_view integratorName, const int forceEvaluations)
{
    const auto& finalState{result.finalState};
    const auto distance{nbody::norm(finalState[1].position - finalState[0].position) / nbody::constants::astronomicalUnit};
    //ranges algorithm with a projection: compares the samples by the absolute value of their energy error
    const auto& worstSample{std::ranges::max(result.energyLog, {}, [](const nbody::EnergySample& sample) { return std::abs(sample.relativeError); })};
    std::cout << std::format("{:<18}{:>13}{:>16.6f}{:>18.3e}{:>12}{:>12.2f}\n",
                             integratorName, forceEvaluations, distance, std::abs(worstSample.relativeError),
                             result.trajectory.size(), result.computationTime.count());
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

    nbody::SimulationConfig config;
    config.timeStep = nbody::constants::secondsPerDay;
    config.numberOfSteps = 3653; //10 years
    config.outputEvery = 10;

    const auto bodies{makeSunEarthSystem()};
    std::cout << std::format("Sun and Earth, time step 1 day, {} steps (10 years)\n", config.numberOfSteps);
    std::cout << std::format("{:<18}{:>13}{:>16}{:>18}{:>12}{:>12}\n",
                             "integrator", "forces/step", "distance [AU]", "max |dE/E|", "snapshots", "time [ms]");
    for (const auto& integrator : integrators)
    {
        std::visit([&](const auto& concreteIntegrator)
        {
            const auto result{nbody::runSimulation(bodies, concreteIntegrator, config)};
            printSummary(result, concreteIntegrator.name(), concreteIntegrator.forceEvaluationsPerStep);
        }, integrator);
    }
    return EXIT_SUCCESS;
}