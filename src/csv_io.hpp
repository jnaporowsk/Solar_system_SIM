#pragma once

#include "body.hpp"
#include "simulation.hpp"


#include <cstddef>
#include <expected>
#include <filesystem>
#include <istream>
#include <string>
#include <vector>
#include <span>

namespace nbody
{

//Input file format (one body per line, lines starting with '#' are comments):
//name,mass_kg,x_au,y_au,z_au,vx_km_s,vy_km_s,vz_km_s
//Positions are given in astronomical units and velocities in km/s, because these are easy to read and edit.

struct ParseError
{
    std::size_t lineNumber{}; //0 if the error is not related to a particular line
    std::string message;
};

std::string toString(const ParseError& error);

std::expected<std::vector<Body>, ParseError> readBodies(std::istream& input);
std::expected<std::vector<Body>, ParseError> readBodiesFromFile(const std::filesystem::path& path);

std::expected<void, std::string> writeBodies(const std::filesystem::path& path, std::span<const Body> bodies);
std::expected<void, std::string> writeTrajectory(const std::filesystem::path& path, const SimulationResult& result);
std::expected<void, std::string> writeEnergyLog(const std::filesystem::path& path, const SimulationResult& result);
}