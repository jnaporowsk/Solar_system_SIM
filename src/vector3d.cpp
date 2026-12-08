#include "vector3d.hpp"

namespace nbody
{

std::ostream& operator<<(std::ostream& stream, const Vector3D& vector)
{
    stream << "(" << vector.x << ", " << vector.y << ", " << vector.z << ")";
    return stream;
}

}