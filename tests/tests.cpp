//Unit tests without an external framework: every check prints the place of failure using std::source_location

#include "constants.hpp"
#include "physics.hpp"
#include "vector3d.hpp"
#include "integrators.hpp"
#include "simulation.hpp"
#include "parsing.hpp"
#include "csv_io.hpp"

#include <cmath>
#include <cstdlib>
#include <format>
#include <iostream>
#include <source_location>
#include <string_view>
#include <vector>
#include <numbers>
#include <utility>
#include <sstream>
#include <filesystem>

namespace
{

int passedChecks{0};
int failedChecks{0};

void check(const bool condition, const std::string_view description, const std::source_location location = std::source_location::current())
{
    if (condition)
    {
        ++passedChecks;
        return;
    }
    ++failedChecks;
    std::cerr << std::format("FAILED: {} ({}:{})\n", description, location.file_name(), location.line());
}

constexpr double au{nbody::constants::astronomicalUnit};

//compile time tests - constexpr operators are evaluated by the compiler
static_assert(nbody::cross(nbody::Vector3D{1.0, 0.0, 0.0}, nbody::Vector3D{0.0, 1.0, 0.0}) == nbody::Vector3D{0.0, 0.0, 1.0});
static_assert(nbody::dot(nbody::Vector3D{1.0, 2.0, 3.0}, nbody::Vector3D{4.0, 5.0, 6.0}) == 32.0);
static_assert(nbody::Vector3D{1.0, 2.0, 3.0} * 2.0 - nbody::Vector3D{1.0, 1.0, 1.0} == nbody::Vector3D{1.0, 3.0, 5.0});

//Earth on a circular orbit around the Sun, in the center of mass frame
std::vector<nbody::Body> makeSunEarthSystem()
{
    const auto gravitationalParameter{nbody::constants::gravitationalConstant * (nbody::constants::solarMass + nbody::constants::earthMass)};
    const auto orbitalSpeed{std::sqrt(gravitationalParameter / au)};
    std::vector<nbody::Body> bodies{
        {"Sun", nbody::constants::solarMass, {}, {}},
        {"Earth", nbody::constants::earthMass, {au, 0.0, 0.0}, {0.0, orbitalSpeed, 0.0}}};
    nbody::moveToCenterOfMassFrame(bodies);
    return bodies;
}

void testVectorOperations()
{
    const nbody::Vector3D vector{3.0, 4.0, 12.0};
    check(nbody::norm(vector) == 13.0, "norm of (3, 4, 12) is 13");
    check(-vector == nbody::Vector3D{-3.0, -4.0, -12.0}, "unary minus");
    check(vector / 2.0 == nbody::Vector3D{1.5, 2.0, 6.0}, "division by scalar");
}

void testNewtonsThirdLaw()
{
    const std::vector<nbody::Body> bodies{
        {"A", 5.0e24, {0.0, 0.0, 0.0}, {}},
        {"B", 2.0e30, {1.0e11, 2.0e10, -3.0e9}, {}},
        {"C", 7.0e22, {-4.0e10, 1.0e11, 5.0e9}, {}}};
    const auto accelerations{nbody::computeAccelerations(bodies, nbody::PhysicsSettings{})};

    //sum of all forces in an isolated system must be zero
    nbody::Vector3D totalForce;
    for (std::size_t i{0}; i < bodies.size(); ++i)
    {
        totalForce += bodies[i].mass * accelerations[i];
    }
    const auto forceScale{bodies[0].mass * nbody::norm(accelerations[0])};
    check(nbody::norm(totalForce) < 1e-12 * forceScale, "forces sum up to zero");

    //acceleration of a small body near the Sun-like body points towards it and has magnitude G*M/r^2
    const auto expectedMagnitude{nbody::constants::gravitationalConstant * 2.0e30 / nbody::squaredNorm(bodies[1].position)};
    const auto relativeDifference{std::abs(nbody::norm(accelerations[0]) - expectedMagnitude) / expectedMagnitude};
    check(relativeDifference < 0.01, "acceleration magnitude matches G*M/r^2 (within the perturbation of body C)");
}

void testCenterOfMassFrame()
{
    const auto bodies{makeSunEarthSystem()};
    check(nbody::norm(nbody::computeTotalMomentum(bodies)) < 1e-6 * nbody::constants::earthMass, "total momentum is zero after centering");
    check(nbody::norm(nbody::computeCenterOfMass(bodies)) < 1e-6, "center of mass is in the origin after centering");
}

void testCircularOrbitEnergy()
{
    //virial theorem for a circular orbit: kinetic energy = -potential energy / 2
    const auto bodies{makeSunEarthSystem()};
    const auto kineticEnergy{nbody::computeKineticEnergy(bodies)};
    const auto potentialEnergy{nbody::computePotentialEnergy(bodies, nbody::PhysicsSettings{})};
    check(std::abs(kineticEnergy + 0.5 * potentialEnergy) < 1e-9 * kineticEnergy, "circular orbit: K = -U/2");
    check(nbody::computeTotalEnergy(bodies, nbody::PhysicsSettings{}) < 0.0, "bound orbit has negative total energy");
}

nbody::SimulationConfig makeOneYearConfig(const double timeStepDays)
{
    nbody::SimulationConfig config;
    config.timeStep = timeStepDays * nbody::constants::secondsPerDay;
    config.numberOfSteps = static_cast<std::size_t>(std::llround(nbody::constants::daysPerYear / timeStepDays));
    config.outputEvery = 1;
    return config;
}

//runs one year and returns the largest relative energy error
double maximumEnergyErrorAfterOneYear(const nbody::AnyIntegrator& integrator, const double timeStepDays,
                                      std::vector<nbody::Body> bodies = makeSunEarthSystem())
{
    return nbody::maximumAbsoluteEnergyError(nbody::runSimulation(std::move(bodies), integrator, makeOneYearConfig(timeStepDays)));
}

void testEnergyConservation()
{
    const auto eulerError{maximumEnergyErrorAfterOneYear(nbody::ExplicitEulerIntegrator{}, 1.0)};
    const auto symplecticEulerError{maximumEnergyErrorAfterOneYear(nbody::SemiImplicitEulerIntegrator{}, 1.0)};
    const auto verletError{maximumEnergyErrorAfterOneYear(nbody::VelocityVerletIntegrator{}, 1.0)};
    const auto rk4Error{maximumEnergyErrorAfterOneYear(nbody::RungeKutta4Integrator{}, 1.0)};

    check(verletError < 1e-6, std::format("Verlet conserves energy (error {:.3e})", verletError));
    check(rk4Error < 1e-9, std::format("RK4 conserves energy on short time (error {:.3e})", rk4Error));
    check(eulerError > 10.0 * verletError, "explicit Euler is much worse than Verlet");
    check(symplecticEulerError < eulerError, "symplectic Euler is better than explicit Euler");
}

void testVerletIsSecondOrder()
{
    //eccentric orbit: Earth starts 20% faster than on the circular orbit
    //(on a perfectly circular orbit the dt^2 term of Verlet's energy error vanishes, so the test would not show the order)
    auto bodies{makeSunEarthSystem()};
    for (auto& body : bodies)
    {
        body.velocity *= 1.2;
    }

    //2nd order method: two times smaller step should give about four times smaller error
    const auto coarseError{maximumEnergyErrorAfterOneYear(nbody::VelocityVerletIntegrator{}, 2.0, bodies)};
    const auto fineError{maximumEnergyErrorAfterOneYear(nbody::VelocityVerletIntegrator{}, 1.0, bodies)};
    const auto ratio{coarseError / fineError};
    check(ratio > 3.0 && ratio < 5.0, std::format("Verlet error ratio for dt and dt/2 is about 4 (got {:.2f})", ratio));
}

void testCircularOrbitReturnsToStart()
{
    //Kepler's third law gives the period of the circular orbit; after exactly one period Earth must be back at the start
    const auto bodies{makeSunEarthSystem()};
    const auto gravitationalParameter{nbody::constants::gravitationalConstant * (nbody::constants::solarMass + nbody::constants::earthMass)};
    const auto period{2.0 * std::numbers::pi * std::sqrt(au * au * au / gravitationalParameter)};

    nbody::SimulationConfig config;
    config.numberOfSteps = 1461; //about 0.25 day per step
    config.timeStep = period / static_cast<double>(config.numberOfSteps);

    const auto result{nbody::runSimulation(bodies, nbody::RungeKutta4Integrator{}, config)};
    const auto distanceFromStart{nbody::norm(result.finalState[1].position - bodies[1].position)};
    check(distanceFromStart < 1e-6 * au, std::format("Earth returns to the start after one period (error {:.3e} AU)", distanceFromStart / au));
}

void testMomentumConservation()
{
    auto bodies{makeSunEarthSystem()};
    bodies.push_back(nbody::Body{"Comet", 1.0e20, {3.0 * au, 0.0, 0.1 * au}, {0.0, 5000.0, 0.0}});
    nbody::moveToCenterOfMassFrame(bodies);
    const auto result{nbody::runSimulation(bodies, nbody::VelocityVerletIntegrator{}, makeOneYearConfig(1.0))};
    const auto finalMomentum{nbody::norm(nbody::computeTotalMomentum(result.finalState))};
    const auto momentumScale{nbody::constants::earthMass * 30000.0};
    check(finalMomentum < 1e-10 * momentumScale, "total momentum is conserved");
}

void testSimulationRecording()
{
    nbody::SimulationConfig config;
    config.numberOfSteps = 25;
    config.outputEvery = 10;
    const auto result{nbody::runSimulation(makeSunEarthSystem(), nbody::VelocityVerletIntegrator{}, config)};

    //recorded steps: 0, 10, 20 and the last one (25)
    check(result.trajectory.size() == 4 && result.energyLog.size() == 4, "initial state, every 10th step and the final state are recorded");
    check(result.trajectory.back().time == 25.0 * config.timeStep, "last snapshot is taken at the end of the simulation");
    check(result.bodyNames.size() == 2 && result.bodyNames[1] == "Earth", "body names are stored");
    check(result.energyLog.front().relativeError == 0.0, "energy error at the start is zero");
}

void testIntegratorFactory()
{
    check(nbody::makeIntegrator("rk4").has_value(), "rk4 can be created by name");
    check(!nbody::makeIntegrator("leapfrog-9000").has_value(), "unknown integrator is rejected");
    for (const auto& integrator : nbody::allIntegrators())
    {
        const auto created{nbody::makeIntegrator(nbody::integratorName(integrator))};
        check(created.has_value() && created->index() == integrator.index(), "every integrator can be created from its own name");
    }
    check(nbody::forceEvaluationsPerStep(nbody::RungeKutta4Integrator{}) == 4, "RK4 evaluates forces 4 times per step");
}
void testParseNumber()
{
    check(nbody::parseNumber<double>("1.5e3") == 1500.0, "scientific notation is parsed");
    check(nbody::parseNumber<double>("-0.25") == -0.25, "negative number is parsed");
    check(!nbody::parseNumber<double>("1.5x").has_value(), "trailing characters are rejected");
    check(!nbody::parseNumber<double>("abc").has_value(), "text is rejected");
    check(!nbody::parseNumber<double>("").has_value(), "empty text is rejected");
    check(!nbody::parseNumber<double>("inf").has_value(), "infinity is rejected");
    check(nbody::parseNumber<int>("42") == 42, "integer is parsed");
    check(!nbody::parseNumber<unsigned int>("-5").has_value(), "negative value for unsigned type is rejected");
    check(!nbody::parseNumber<int>("4.2").has_value(), "fraction for integer type is rejected");
}
void testReadingValidFile()
{
    std::istringstream input{
        "# comment line\n"
        "name,mass_kg,x_au,y_au,z_au,vx_km_s,vy_km_s,vz_km_s\n"
        "Sun, 1.989e30, 0, 0, 0, 0, 0, 0\r\n"
        "\n"
        "Earth,5.972e24,1.0,0,0,0,29.78,0\n"};
    const auto bodies{nbody::readBodies(input)};
    check(bodies.has_value(), "valid file is read");
    if (!bodies.has_value())
    {
        std::cerr << nbody::toString(bodies.error()) << "\n";
        return;
    }
    check(bodies->size() == 2, "two bodies are read");
    check(bodies->at(1).name == "Earth", "name is read");
    check(std::abs(bodies->at(1).position.x - au) < 1.0, "position is converted from AU to meters");
    check(std::abs(bodies->at(1).velocity.y - 29780.0) < 1e-9, "velocity is converted from km/s to m/s");
}

void testReadingInvalidFiles()
{
    {
        std::istringstream input{"Sun,1e30,0,0,0,0,0,0\nBad,-5,1,0,0,0,0,0\n"};
        const auto result{nbody::readBodies(input)};
        check(!result.has_value() && result.error().lineNumber == 2, "negative mass is rejected with the line number");
    }
    {
        std::istringstream input{"Sun,1e30,0,0,0,0,0\n"};
        check(!nbody::readBodies(input).has_value(), "wrong number of columns is rejected");
    }
    {
        std::istringstream input{"Sun,1e30,zero,0,0,0,0,0\n"};
        check(!nbody::readBodies(input).has_value(), "text instead of a number is rejected");
    }
    {
        std::istringstream input{"Sun,1e30,0,0,0,0,0,0\nSun,1e30,1,0,0,0,0,0\n"};
        check(!nbody::readBodies(input).has_value(), "duplicate names are rejected");
    }
    {
        std::istringstream input{"# only a comment\n"};
        check(!nbody::readBodies(input).has_value(), "empty input is rejected");
    }
    check(!nbody::readBodiesFromFile("this_file_does_not_exist.csv").has_value(), "missing file is reported");
}
void testWritingAndReadingBack()
{
    //bodies written to a file and read again must be exactly the same
    const auto bodies{makeSunEarthSystem()};
    const auto path{std::filesystem::temp_directory_path() / "nbody_test_bodies.csv"};
    check(nbody::writeBodies(path, bodies).has_value(), "bodies are written to a file");

    const auto readBack{nbody::readBodiesFromFile(path)};
    check(readBack.has_value() && readBack->size() == bodies.size(), "written file can be read back");
    if (readBack.has_value() && readBack->size() == bodies.size())
    {
        const auto positionDifference{nbody::norm(readBack->at(1).position - bodies[1].position)};
        const auto velocityDifference{nbody::norm(readBack->at(1).velocity - bodies[1].velocity)};
        check(positionDifference < 1e-3 && velocityDifference < 1e-12, "values survive the round trip (only unit conversion rounding)");
    }
    std::filesystem::remove(path);
}
}

int main()
{
    testVectorOperations();
    testNewtonsThirdLaw();
    testCenterOfMassFrame();
    testCircularOrbitEnergy();
    testEnergyConservation();
    testVerletIsSecondOrder();
    testIntegratorFactory();
    testCircularOrbitReturnsToStart();
    testMomentumConservation();
    testSimulationRecording();
    testParseNumber();
    testReadingValidFile();
    testReadingInvalidFiles();
    testWritingAndReadingBack();

    std::cout << std::format("{} checks passed, {} failed\n", passedChecks, failedChecks);
    return failedChecks == 0 ? EXIT_SUCCESS : EXIT_FAILURE;
}