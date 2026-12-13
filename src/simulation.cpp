#include "simulation.hpp"

#include <algorithm>
#include <cmath>
#include <variant>

namespace nbody
{

SimulationResult runSimulation(std::vector<Body> bodies, const AnyIntegrator& integrator, const SimulationConfig& config)
{
    //std::visit calls the lambda with the concrete integrator type stored in the variant,
    //so the template version (constrained by the Integrator concept) is selected
    return std::visit([&](const auto& concreteIntegrator)
    {
        return runSimulation(std::move(bodies), concreteIntegrator, config);
    }, integrator);
}

double maximumAbsoluteEnergyError(const SimulationResult& result)
{
    if (result.energyLog.empty())
    {
        return 0.0;
    }
    //ranges algorithm with a projection: compares the samples by the absolute value of their energy error
    const auto& worstSample{std::ranges::max(result.energyLog, {}, [](const EnergySample& sample) { return std::abs(sample.relativeError); })};
    return std::abs(worstSample.relativeError);
}

}