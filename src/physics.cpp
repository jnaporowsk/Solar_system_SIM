#include "physics.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <iterator>
#include <ranges>

namespace nbody
{

std::vector<Vector3D> computeAccelerations(std::span<const Vector3D> positions, std::span<const double> masses, const PhysicsSettings& settings)
{
    const auto numberOfBodies{positions.size()};
    std::vector<Vector3D> accelerations(numberOfBodies);
    const auto softeningSquared{settings.softeningLength * settings.softeningLength};

    //each pair is visited only once - Newton's third law gives the force acting on the second body for free
    for (std::size_t i{0}; i < numberOfBodies; ++i)
    {
        for (std::size_t j{i + 1}; j < numberOfBodies; ++j)
        {
            const auto separation{positions[j] - positions[i]}; //points from body i to body j
            const auto distanceSquared{squaredNorm(separation) + softeningSquared};
            const auto inverseDistanceCubed{1.0 / (distanceSquared * std::sqrt(distanceSquared))};
            const auto factor{settings.gravitationalConstant * inverseDistanceCubed};
            accelerations[i] += (factor * masses[j]) * separation;
            accelerations[j] -= (factor * masses[i]) * separation;
        }
    }
    return accelerations;
}

std::vector<Vector3D> computeAccelerations(std::span<const Body> bodies, const PhysicsSettings& settings)
{
    return computeAccelerations(extractPositions(bodies), extractMasses(bodies), settings);
}

double computeTotalMass(std::span<const Body> bodies)
{
    return std::ranges::fold_left(bodies | std::views::transform(&Body::mass), 0.0, std::plus<>{});
}

double computeKineticEnergy(std::span<const Body> bodies)
{
    auto kineticEnergies{bodies | std::views::transform([](const Body& body)
    {
        return 0.5 * body.mass * squaredNorm(body.velocity);
    })};
    return std::ranges::fold_left(kineticEnergies, 0.0, std::plus<>{});
}

double computePotentialEnergy(std::span<const Body> bodies, const PhysicsSettings& settings)
{
    const auto softeningSquared{settings.softeningLength * settings.softeningLength};
    double potentialEnergy{0.0};
    for (std::size_t i{0}; i < bodies.size(); ++i)
    {
        for (std::size_t j{i + 1}; j < bodies.size(); ++j)
        {
            const auto distance{std::sqrt(squaredNorm(bodies[j].position - bodies[i].position) + softeningSquared)};
            potentialEnergy -= settings.gravitationalConstant * bodies[i].mass * bodies[j].mass / distance;
        }
    }
    return potentialEnergy;
}

double computeTotalEnergy(std::span<const Body> bodies, const PhysicsSettings& settings)
{
    return computeKineticEnergy(bodies) + computePotentialEnergy(bodies, settings);
}

Vector3D computeTotalMomentum(std::span<const Body> bodies)
{
    auto momenta{bodies | std::views::transform([](const Body& body) { return body.mass * body.velocity; })};
    return std::ranges::fold_left(momenta, Vector3D{}, std::plus<>{});
}

Vector3D computeCenterOfMass(std::span<const Body> bodies)
{
    const auto totalMass{computeTotalMass(bodies)};
    if (totalMass <= 0.0)
    {
        return Vector3D{};
    }
    auto weightedPositions{bodies | std::views::transform([](const Body& body) { return body.mass * body.position; })};
    return std::ranges::fold_left(weightedPositions, Vector3D{}, std::plus<>{}) / totalMass;
}

void moveToCenterOfMassFrame(std::vector<Body>& bodies)
{
    const auto totalMass{computeTotalMass(bodies)};
    if (totalMass <= 0.0)
    {
        return;
    }
    const auto centerOfMass{computeCenterOfMass(bodies)};
    const auto centerOfMassVelocity{computeTotalMomentum(bodies) / totalMass};
    for (auto& body : bodies)
    {
        body.position -= centerOfMass;
        body.velocity -= centerOfMassVelocity;
    }
}

std::vector<double> extractMasses(std::span<const Body> bodies)
{
    std::vector<double> masses;
    masses.reserve(bodies.size());
    std::ranges::transform(bodies, std::back_inserter(masses), &Body::mass);
    return masses;
}

std::vector<Vector3D> extractPositions(std::span<const Body> bodies)
{
    std::vector<Vector3D> positions;
    positions.reserve(bodies.size());
    std::ranges::transform(bodies, std::back_inserter(positions), &Body::position);
    return positions;
}

std::vector<Vector3D> extractVelocities(std::span<const Body> bodies)
{
    std::vector<Vector3D> velocities;
    velocities.reserve(bodies.size());
    std::ranges::transform(bodies, std::back_inserter(velocities), &Body::velocity);
    return velocities;
}

}