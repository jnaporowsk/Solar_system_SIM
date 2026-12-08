#pragma once

#include "vector3d.hpp"

#include <string>

namespace nbody
{

struct Body
{
    std::string name;
    double mass{};     // [kg]
    Vector3D position; // [m]
    Vector3D velocity; // [m/s]
};

}