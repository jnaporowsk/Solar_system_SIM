#include "csv_io.hpp"

#include "constants.hpp"
#include "parsing.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <format>
#include <fstream>
#include <ranges>
#include <string_view>
#include <utility>

namespace nbody
{

namespace
{

constexpr std::array<std::string_view, 8> columnNames{"name", "mass_kg", "x_au", "y_au", "z_au", "vx_km_s", "vy_km_s", "vz_km_s"};
constexpr auto kilometersPerSecond{constants::metersPerKilometer};

std::string_view trim(std::string_view text)
{
    const auto isSpace = [](const char character) { return std::isspace(static_cast<unsigned char>(character)) != 0; };
    while (!text.empty() && isSpace(text.front()))
    {
        text.remove_prefix(1);
    }
    while (!text.empty() && isSpace(text.back())) //also removes '\r' from files created on Windows
    {
        text.remove_suffix(1);
    }
    return text;
}

std::vector<std::string_view> splitByComma(const std::string_view line)
{
    std::vector<std::string_view> fields;
    for (const auto field : std::views::split(line, ','))
    {
        fields.push_back(trim(std::string_view{field.begin(), field.end()}));
    }
    return fields;
}

std::expected<Body, std::string> parseBody(const std::vector<std::string_view>& fields)
{
    if (fields.size() != columnNames.size())
    {
        return std::unexpected(std::format("expected {} columns, got {}", columnNames.size(), fields.size()));
    }
    if (fields[0].empty())
    {
        return std::unexpected(std::string{"body name is empty"});
    }

    std::array<double, 7> values{};
    for (std::size_t i{0}; i < values.size(); ++i)
    {
        const auto value{parseNumber<double>(fields[i + 1])};
        if (!value.has_value())
        {
            return std::unexpected(std::format("column '{}': {}", columnNames[i + 1], value.error()));
        }
        values[i] = *value;
    }

    const auto& [mass, x, y, z, vx, vy, vz]{values};
    if (mass <= 0.0)
    {
        return std::unexpected(std::format("mass must be positive, got {}", mass));
    }

    return Body{std::string{fields[0]},
                mass,
                Vector3D{x, y, z} * constants::astronomicalUnit,
                Vector3D{vx, vy, vz} * kilometersPerSecond};
}

std::string csvHeader()
{
    std::string header;
    for (const auto columnName : columnNames)
    {
        header += std::format("{}{}", header.empty() ? "" : ",", columnName);
    }
    return header;
}
}

std::string toString(const ParseError& error)
{
    if (error.lineNumber == 0)
    {
        return error.message;
    }
    return std::format("line {}: {}", error.lineNumber, error.message);
}

std::expected<std::vector<Body>, ParseError> readBodies(std::istream& input)
{
    std::vector<Body> bodies;
    std::string line;
    std::size_t lineNumber{0};
    bool firstDataLine{true};

    while (std::getline(input, line))
    {
        ++lineNumber;
        const auto content{trim(line)};
        if (content.empty() || content.starts_with('#'))
        {
            continue;
        }

        const auto fields{splitByComma(content)};
        if (firstDataLine)
        {
            firstDataLine = false;
            if (fields.front() == columnNames.front()) //optional header line
            {
                continue;
            }
        }

        auto body{parseBody(fields)};
        if (!body.has_value())
        {
            return std::unexpected(ParseError{lineNumber, body.error()});
        }
        if (std::ranges::find(bodies, body->name, &Body::name) != bodies.end())
        {
            return std::unexpected(ParseError{lineNumber, std::format("duplicate body name '{}'", body->name)});
        }
        bodies.push_back(std::move(*body));
    }

    if (bodies.empty())
    {
        return std::unexpected(ParseError{0, "no bodies found in the input"});
    }
    return bodies;
}

std::expected<std::vector<Body>, ParseError> readBodiesFromFile(const std::filesystem::path& path)
{
    std::ifstream file{path};
    if (!file.is_open())
    {
        return std::unexpected(ParseError{0, std::format("cannot open file '{}'", path.string())});
    }
    //monadic operation (C++23): the error is decorated with the file name, a valid result passes through unchanged
    return readBodies(file).transform_error([&path](ParseError error)
    {
        error.message = std::format("{} (file '{}')", error.message, path.string());
        return error;
    });
}

std::expected<void, std::string> writeBodies(const std::filesystem::path& path, std::span<const Body> bodies)
{
    std::ofstream file{path};
    if (!file.is_open())
    {
        return std::unexpected(std::format("cannot open '{}' for writing", path.string()));
    }

    file << csvHeader() << "\n";
    for (const auto& body : bodies)
    {
        const auto position{body.position / constants::astronomicalUnit};
        const auto velocity{body.velocity / kilometersPerSecond};
        //"{}" for double gives the shortest text that is read back as exactly the same number
        file << std::format("{},{},{},{},{},{},{},{}\n", body.name, body.mass,
                            position.x, position.y, position.z, velocity.x, velocity.y, velocity.z);
    }

    if (!file)
    {
        return std::unexpected(std::format("error while writing '{}'", path.string()));
    }
    return {};
}

std::expected<void, std::string> writeTrajectory(const std::filesystem::path& path, const SimulationResult& result)
{
    std::ofstream file{path};
    if (!file.is_open())
    {
        return std::unexpected(std::format("cannot open '{}' for writing", path.string()));
    }

    file << "time_days,body,x_au,y_au,z_au\n";
    for (const auto& snapshot : result.trajectory)
    {
        const auto timeInDays{snapshot.time / constants::secondsPerDay};
        for (const auto& [name, position] : std::views::zip(result.bodyNames, snapshot.positions))
        {
            const auto positionInAu{position / constants::astronomicalUnit};
            file << std::format("{:.3f},{},{:.9f},{:.9f},{:.9f}\n", timeInDays, name, positionInAu.x, positionInAu.y, positionInAu.z);
        }
    }

    if (!file)
    {
        return std::unexpected(std::format("error while writing '{}'", path.string()));
    }
    return {};
}

std::expected<void, std::string> writeEnergyLog(const std::filesystem::path& path, const SimulationResult& result)
{
    std::ofstream file{path};
    if (!file.is_open())
    {
        return std::unexpected(std::format("cannot open '{}' for writing", path.string()));
    }

    file << "time_days,kinetic_j,potential_j,total_j,relative_error\n";
    for (const auto& sample : result.energyLog)
    {
        file << std::format("{:.3f},{:.10e},{:.10e},{:.10e},{:.6e}\n", sample.time / constants::secondsPerDay,
                            sample.kineticEnergy, sample.potentialEnergy, sample.totalEnergy, sample.relativeError);
    }

    if (!file)
    {
        return std::unexpected(std::format("error while writing '{}'", path.string()));
    }
    return {};
}
}