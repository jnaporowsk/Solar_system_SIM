#pragma once

#include "body.hpp"
#include "constants.hpp"
#include "integrators.hpp"
#include "physics.hpp"

#include <chrono>
#include <cmath>
#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace nbody
{

struct SimulationConfig
{
    double timeStep{constants::secondsPerDay}; // [s]
    std::size_t numberOfSteps{365};
    std::size_t outputEvery{1}; //record the state every N steps
    PhysicsSettings physics{};
};

struct Snapshot
{
    double time{}; // [s]
    std::vector<Vector3D> positions;
};

struct EnergySample
{
    double time{};            // [s]
    double kineticEnergy{};   // [J]
    double potentialEnergy{}; // [J]
    double totalEnergy{};     // [J]
    double relativeError{};   // (E - E0) / |E0|
};

struct SimulationResult
{
    std::vector<std::string> bodyNames;
    std::vector<double> masses;
    std::vector<Snapshot> trajectory;
    std::vector<EnergySample> energyLog;
    std::vector<Body> finalState;
    std::chrono::duration<double, std::milli> computationTime{};
};

//bodies are taken by value: the simulation works on its own copy
template<Integrator T>
SimulationResult runSimulation(std::vector<Body> bodies, const T& integrator, const SimulationConfig& config)
{
    SimulationResult result;
    for (const auto& body : bodies)
    {
        result.bodyNames.push_back(body.name);
        result.masses.push_back(body.mass);
    }

    const auto initialEnergy{computeTotalEnergy(bodies, config.physics)};
    const auto energyScale{initialEnergy != 0.0 ? std::abs(initialEnergy) : 1.0};

    const auto recordState = [&](const double time)
    {
        result.trajectory.push_back(Snapshot{time, extractPositions(bodies)});
        const auto kineticEnergy{computeKineticEnergy(bodies)};
        const auto potentialEnergy{computePotentialEnergy(bodies, config.physics)};
        const auto totalEnergy{kineticEnergy + potentialEnergy};
        result.energyLog.push_back(EnergySample{time, kineticEnergy, potentialEnergy, totalEnergy, (totalEnergy - initialEnergy) / energyScale});
    };

    const auto outputEvery{config.outputEvery > 0 ? config.outputEvery : 1};
    result.trajectory.reserve(config.numberOfSteps / outputEvery + 2);
    result.energyLog.reserve(config.numberOfSteps / outputEvery + 2);

    const auto startTime{std::chrono::steady_clock::now()};
    recordState(0.0);
    for (std::size_t stepIndex{1}; stepIndex <= config.numberOfSteps; ++stepIndex)
    {
        integrator.step(bodies, config.timeStep, config.physics);
        if (stepIndex % outputEvery == 0 || stepIndex == config.numberOfSteps)
        {
            recordState(static_cast<double>(stepIndex) * config.timeStep);
        }
    }
    result.computationTime = std::chrono::steady_clock::now() - startTime;
    result.finalState = std::move(bodies);
    return result;
}

//overload for an integrator selected at runtime
SimulationResult runSimulation(std::vector<Body> bodies, const AnyIntegrator& integrator, const SimulationConfig& config);

//largest |(E - E0) / E0| recorded during the simulation
double maximumAbsoluteEnergyError(const SimulationResult& result);
}