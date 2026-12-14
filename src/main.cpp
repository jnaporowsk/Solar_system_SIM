#include "body.hpp"
#include "constants.hpp"
#include "csv_io.hpp"
#include "integrators.hpp"
#include "physics.hpp"
#include "simulation.hpp"
#include "vector3d.hpp"

#include <cstdlib>
#include <filesystem>
#include <format>
#include <iostream>
#include <string_view>
#include <vector>
#include <expected>
#include <string>

namespace
{

constexpr double astronomicalUnit{nbody::constants::astronomicalUnit};

void printBodies(const std::vector<nbody::Body>& bodies)
{
    std::cout << std::format("{:<10}{:>14}{:>16}{:>16}\n", "body", "mass [kg]", "distance [AU]", "speed [km/s]");
    for (const auto& body : bodies)
    {
        const auto distance{nbody::norm(body.position - bodies.front().position) / astronomicalUnit};
        const auto speed{nbody::norm(body.velocity - bodies.front().velocity) / nbody::constants::metersPerKilometer};
        std::cout << std::format("{:<10}{:>14.4e}{:>16.4f}{:>16.4f}\n", body.name, body.mass, distance, speed);
    }
}

//saves trajectory, energy log and final state into the given directory
std::expected<void, std::string> saveResult(const std::filesystem::path& directory, const nbody::SimulationResult& result)
{
    std::error_code errorCode;
    std::filesystem::create_directories(directory, errorCode);
    if (errorCode)
    {
        return std::unexpected(std::format("cannot create directory '{}': {}", directory.string(), errorCode.message()));
    }
    //and_then (C++23): the next write is executed only if the previous one succeeded
    return nbody::writeTrajectory(directory / "trajectory.csv", result)
        .and_then([&]() { return nbody::writeEnergyLog(directory / "energy.csv", result); })
        .and_then([&]() { return nbody::writeBodies(directory / "final_state.csv", result.finalState); });
}
}

//usage: nbody_sim              - compare all integrators
//       nbody_sim <integrator> - run only the chosen one (euler, symplectic-euler, verlet, rk4)
//the program must be started from the project directory, because it reads data/solar_system.csv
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

    const std::filesystem::path inputPath{"data/solar_system.csv"};
    auto bodies{nbody::readBodiesFromFile(inputPath)};
    if (!bodies.has_value())
    {
        std::cerr << "error: " << nbody::toString(bodies.error()) << "\n";
        return EXIT_FAILURE;
    }
    nbody::moveToCenterOfMassFrame(*bodies);
    std::cout << std::format("Loaded {} bodies from '{}':\n", bodies->size(), inputPath.string());
    printBodies(*bodies);

    nbody::SimulationConfig config;
    config.timeStep = 0.25 * nbody::constants::secondsPerDay;
    config.numberOfSteps = 17532; //12 years - one orbit of Jupiter
    config.outputEvery = 20;

    std::cout << std::format("\nSimulation: time step 0.25 day, {} steps (12 years)\n", config.numberOfSteps);
    std::cout << std::format("{:<18}{:>13}{:>18}{:>12}\n", "integrator", "forces/step", "max |dE/E|", "time [ms]");
    for (const auto& integrator : integrators)
    {
        const auto result{nbody::runSimulation(*bodies, integrator, config)};
        std::cout << std::format("{:<18}{:>13}{:>18.3e}{:>12.1f}\n", nbody::integratorName(integrator),
                                 nbody::forceEvaluationsPerStep(integrator), nbody::maximumAbsoluteEnergyError(result),
                                 result.computationTime.count());
        const auto outputDirectory{std::filesystem::path{"output"} / nbody::integratorName(integrator)};
        if (const auto saved{saveResult(outputDirectory, result)}; !saved.has_value())
        {
            std::cerr << "error: " << saved.error() << "\n";
            return EXIT_FAILURE;
        }
    }
    std::cout << "\nresults saved in 'output/<integrator>/' (trajectory.csv, energy.csv, final_state.csv)\n";
    return EXIT_SUCCESS;
}