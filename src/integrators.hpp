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

}