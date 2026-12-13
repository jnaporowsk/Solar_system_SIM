#pragma once

#include "body.hpp"
#include "physics.hpp"

#include <string_view>
#include <vector>

namespace nbody
{

//1st order, not symplectic: energy drifts systematically, orbits spiral outwards
class ExplicitEulerIntegrator
{
    public:
        void step(std::vector<Body>& bodies, double timeStep, const PhysicsSettings& settings) const;
        std::string_view name() const { return "euler"; }
};

//1st order, symplectic: energy error oscillates but does not grow
class SemiImplicitEulerIntegrator
{
    public:
        void step(std::vector<Body>& bodies, double timeStep, const PhysicsSettings& settings) const;
        std::string_view name() const { return "symplectic-euler"; }
};

//2nd order, symplectic, time-reversible - standard choice for long orbital simulations
class VelocityVerletIntegrator
{
    public:
        void step(std::vector<Body>& bodies, double timeStep, const PhysicsSettings& settings) const;
        std::string_view name() const { return "verlet"; }
};

//classic 4th order Runge-Kutta: very accurate on short times, not symplectic (slow energy drift)
class RungeKutta4Integrator
{
    public:
        void step(std::vector<Body>& bodies, double timeStep, const PhysicsSettings& settings) const;
        std::string_view name() const { return "rk4"; }
};

}