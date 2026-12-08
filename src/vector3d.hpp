#pragma once

#include <cmath>
#include <ostream>

namespace nbody
{

// Simple 3D vector used for positions, velocities and accelerations.
// It is an aggregate (struct with public members) because it has no invariants to protect.
struct Vector3D
{
    double x{};
    double y{};
    double z{};

    constexpr Vector3D& operator+=(const Vector3D& other)
    {
        x += other.x;
        y += other.y;
        z += other.z;
        return *this;
    }

    constexpr Vector3D& operator-=(const Vector3D& other)
    {
        x -= other.x;
        y -= other.y;
        z -= other.z;
        return *this;
    }

    constexpr Vector3D& operator*=(const double scalar)
    {
        x *= scalar;
        y *= scalar;
        z *= scalar;
        return *this;
    }

    constexpr Vector3D& operator/=(const double scalar)
    {
        x /= scalar;
        y /= scalar;
        z /= scalar;
        return *this;
    }

    bool operator==(const Vector3D& other) const = default; //C++20: compiler generates member-wise comparison
};

//binary operators are implemented in terms of compound assignment operators
constexpr Vector3D operator+(Vector3D lhs, const Vector3D& rhs)
{
    lhs += rhs;
    return lhs;
}

constexpr Vector3D operator-(Vector3D lhs, const Vector3D& rhs)
{
    lhs -= rhs;
    return lhs;
}

constexpr Vector3D operator-(const Vector3D& vector)
{
    return {-vector.x, -vector.y, -vector.z};
}

constexpr Vector3D operator*(Vector3D vector, const double scalar)
{
    vector *= scalar;
    return vector;
}

constexpr Vector3D operator*(const double scalar, Vector3D vector)
{
    vector *= scalar;
    return vector;
}

constexpr Vector3D operator/(Vector3D vector, const double scalar)
{
    vector /= scalar;
    return vector;
}

constexpr double dot(const Vector3D& a, const Vector3D& b)
{
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

constexpr Vector3D cross(const Vector3D& a, const Vector3D& b)
{
    return {a.y * b.z - a.z * b.y,
            a.z * b.x - a.x * b.z,
            a.x * b.y - a.y * b.x};
}

constexpr double squaredNorm(const Vector3D& vector)
{
    return dot(vector, vector);
}

inline double norm(const Vector3D& vector)
{
    return std::sqrt(squaredNorm(vector));
}

std::ostream& operator<<(std::ostream& stream, const Vector3D& vector);

}