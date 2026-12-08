#include "body.hpp"
#include "constants.hpp"
#include "vector3d.hpp"

#include <cstdlib>
#include <iostream>

int main()
{
    const nbody::Vector3D a{1.0, 2.0, 3.0};
    const nbody::Vector3D b{4.0, 5.0, 6.0};
    std::cout << "a + b = " << a + b << "\n";
    std::cout << "a * 2 = " << a * 2.0 << "\n";
    std::cout << "a . b = " << nbody::dot(a, b) << "\n";
    std::cout << "a x b = " << nbody::cross(a, b) << "\n";
    std::cout << "|a|   = " << nbody::norm(a) << "\n";

    const nbody::Body earth{"Earth",
                            nbody::constants::earthMass,
                            {nbody::constants::astronomicalUnit, 0.0, 0.0},
                            {0.0, 29780.0, 0.0}};
    std::cout << earth.name << ": r = " << earth.position << " m, v = " << earth.velocity << " m/s\n";
    return EXIT_SUCCESS;
}