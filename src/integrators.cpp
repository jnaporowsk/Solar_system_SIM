#include "integrators.hpp"

namespace nbody
{

void ExplicitEulerIntegrator::step(std::vector<Body>& bodies, const double timeStep, const PhysicsSettings& settings) const
{
    const auto accelerations{computeAccelerations(bodies, settings)};
    for (std::size_t i{0}; i < bodies.size(); ++i)
    {
        bodies[i].position += timeStep * bodies[i].velocity; //uses the OLD velocity
        bodies[i].velocity += timeStep * accelerations[i];
    }
}

}