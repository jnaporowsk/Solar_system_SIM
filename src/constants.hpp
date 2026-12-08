#pragma once

namespace nbody::constants
{

//all computations inside the program are done in SI units
inline constexpr double gravitationalConstant{6.67430e-11}; // [m^3 kg^-1 s^-2], CODATA 2018
inline constexpr double astronomicalUnit{1.495978707e11};    // [m]
inline constexpr double metersPerKilometer{1000.0};
inline constexpr double secondsPerDay{86400.0};
inline constexpr double daysPerYear{365.25};                  // Julian year
inline constexpr double solarMass{1.98847e30};                // [kg]
inline constexpr double earthMass{5.9722e24};                 // [kg]
inline constexpr double jupiterMass{1.89813e27};              // [kg]

}