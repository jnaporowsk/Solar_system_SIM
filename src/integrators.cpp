#include "integrators.hpp"

#include <ranges>
#include <format>
#include <type_traits>

namespace nbody
{

namespace
{

//returns base + scale * derivative, element by element
std::vector<Vector3D> addScaled(const std::vector<Vector3D>& base, const std::vector<Vector3D>& derivative, const double scale)
{
    std::vector<Vector3D> result{base};
    for (auto&& [value, change] : std::views::zip(result, derivative))
    {
        value += scale * change;
    }
    return result;
}

}

void ExplicitEulerIntegrator::step(std::vector<Body>& bodies, const double timeStep, const PhysicsSettings& settings) const
{
    const auto accelerations{computeAccelerations(bodies, settings)};
    for (auto&& [body, acceleration] : std::views::zip(bodies, accelerations))
    {
        body.position += timeStep * body.velocity; //uses the OLD velocity
        body.velocity += timeStep * acceleration;
    }
}

void SemiImplicitEulerIntegrator::step(std::vector<Body>& bodies, const double timeStep, const PhysicsSettings& settings) const
{
    const auto accelerations{computeAccelerations(bodies, settings)};
    for (auto&& [body, acceleration] : std::views::zip(bodies, accelerations))
    {
        body.velocity += timeStep * acceleration;
        body.position += timeStep * body.velocity; //uses the NEW velocity - this small change makes the method symplectic
    }
}

void VelocityVerletIntegrator::step(std::vector<Body>& bodies, const double timeStep, const PhysicsSettings& settings) const
{
    const auto halfStep{0.5 * timeStep};

    const auto initialAccelerations{computeAccelerations(bodies, settings)};
    for (auto&& [body, acceleration] : std::views::zip(bodies, initialAccelerations))
    {
        body.velocity += halfStep * acceleration; //"kick"
        body.position += timeStep * body.velocity; //"drift"
    }

    const auto finalAccelerations{computeAccelerations(bodies, settings)};
    for (auto&& [body, acceleration] : std::views::zip(bodies, finalAccelerations))
    {
        body.velocity += halfStep * acceleration; //"kick"
    }
}

void RungeKutta4Integrator::step(std::vector<Body>& bodies, const double timeStep, const PhysicsSettings& settings) const
{
    //state of the system: positions and velocities, its derivative: velocities and accelerations
    const auto masses{extractMasses(bodies)};
    const auto positions{extractPositions(bodies)};
    const auto velocities{extractVelocities(bodies)};
    const auto halfStep{0.5 * timeStep};

    const auto& k1Velocities{velocities};
    const auto k1Accelerations{computeAccelerations(positions, masses, settings)};

    const auto k2Velocities{addScaled(velocities, k1Accelerations, halfStep)};
    const auto k2Accelerations{computeAccelerations(addScaled(positions, k1Velocities, halfStep), masses, settings)};

    const auto k3Velocities{addScaled(velocities, k2Accelerations, halfStep)};
    const auto k3Accelerations{computeAccelerations(addScaled(positions, k2Velocities, halfStep), masses, settings)};

    const auto k4Velocities{addScaled(velocities, k3Accelerations, timeStep)};
    const auto k4Accelerations{computeAccelerations(addScaled(positions, k3Velocities, timeStep), masses, settings)};

    const auto weight{timeStep / 6.0};
    for (std::size_t i{0}; i < bodies.size(); ++i)
    {
        bodies[i].position += weight * (k1Velocities[i] + 2.0 * k2Velocities[i] + 2.0 * k3Velocities[i] + k4Velocities[i]);
        bodies[i].velocity += weight * (k1Accelerations[i] + 2.0 * k2Accelerations[i] + 2.0 * k3Accelerations[i] + k4Accelerations[i]);
    }
}

std::vector<AnyIntegrator> allIntegrators()
{
    return {ExplicitEulerIntegrator{}, SemiImplicitEulerIntegrator{}, VelocityVerletIntegrator{}, RungeKutta4Integrator{}};
}

std::expected<AnyIntegrator, std::string> makeIntegrator(const std::string_view name)
{
    std::string availableNames;
    for (const auto& integrator : allIntegrators())
    {
        if (integratorName(integrator) == name)
        {
            return integrator;
        }
        availableNames += std::format("{}{}", availableNames.empty() ? "" : ", ", integratorName(integrator));
    }
    return std::unexpected(std::format("unknown integrator '{}' (available: {})", name, availableNames));
}

std::string_view integratorName(const AnyIntegrator& integrator)
{
    return std::visit([](const auto& concreteIntegrator) { return std::string_view{concreteIntegrator.name()}; }, integrator);
}

int forceEvaluationsPerStep(const AnyIntegrator& integrator)
{
    return std::visit([](const auto& concreteIntegrator)
    {
        return std::remove_cvref_t<decltype(concreteIntegrator)>::forceEvaluationsPerStep;
    }, integrator);
}
}