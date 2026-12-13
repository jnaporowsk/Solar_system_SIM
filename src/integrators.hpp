#pragma once

#include "body.hpp"
#include "physics.hpp"

#include <string_view>
#include <vector>
#include <expected>
#include <string>
#include <variant>

namespace nbody
{
//C++20 concept: every type that can advance the system by one time step is an Integrator
template<typename T>
concept Integrator = requires(const T integrator, std::vector<Body>& bodies, double timeStep, const PhysicsSettings& settings)
{
    { integrator.step(bodies, timeStep, settings) } -> std::same_as<void>;
    { integrator.name() } -> std::convertible_to<std::string_view>;
    { T::forceEvaluationsPerStep } -> std::convertible_to<int>; //cost of a single step
};

//1st order, not symplectic: energy drifts systematically, orbits spiral outwards
class ExplicitEulerIntegrator
{
    public:
        static constexpr int forceEvaluationsPerStep{1};
        void step(std::vector<Body>& bodies, double timeStep, const PhysicsSettings& settings) const;
        std::string_view name() const { return "euler"; }
};

//1st order, symplectic: energy error oscillates but does not grow
class SemiImplicitEulerIntegrator
{
    public:
        static constexpr int forceEvaluationsPerStep{1};
        void step(std::vector<Body>& bodies, double timeStep, const PhysicsSettings& settings) const;
        std::string_view name() const { return "symplectic-euler"; }
};

//2nd order, symplectic, time-reversible - standard choice for long orbital simulations
class VelocityVerletIntegrator
{
    public:
        static constexpr int forceEvaluationsPerStep{2};
        void step(std::vector<Body>& bodies, double timeStep, const PhysicsSettings& settings) const;
        std::string_view name() const { return "verlet"; }
};

//classic 4th order Runge-Kutta: very accurate on short times, not symplectic (slow energy drift)
class RungeKutta4Integrator
{
    public:
        static constexpr int forceEvaluationsPerStep{4};
        void step(std::vector<Body>& bodies, double timeStep, const PhysicsSettings& settings) const;
        std::string_view name() const { return "rk4"; }
};

static_assert(Integrator<ExplicitEulerIntegrator>);
static_assert(Integrator<SemiImplicitEulerIntegrator>);
static_assert(Integrator<VelocityVerletIntegrator>);
static_assert(Integrator<RungeKutta4Integrator>);

//integrator chosen at runtime (e.g. from the command line)
using AnyIntegrator = std::variant<ExplicitEulerIntegrator, SemiImplicitEulerIntegrator, VelocityVerletIntegrator, RungeKutta4Integrator>;

std::vector<AnyIntegrator> allIntegrators();
std::expected<AnyIntegrator, std::string> makeIntegrator(std::string_view name);
std::string_view integratorName(const AnyIntegrator& integrator);
int forceEvaluationsPerStep(const AnyIntegrator& integrator);
}