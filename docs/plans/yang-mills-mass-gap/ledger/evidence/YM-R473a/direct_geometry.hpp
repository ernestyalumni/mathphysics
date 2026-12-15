#ifndef R473A_DIRECT_GEOMETRY_HPP
#define R473A_DIRECT_GEOMETRY_HPP

#include <array>
#include <cstddef>
#include <cstdint>

namespace r473a {

using Coordinate = std::array<std::size_t, 3>;

struct Shape {
    Coordinate sides;
    std::size_t rank;

    std::size_t volume() const
    {
        return sides[0] * sides[1] * sides[2];
    }

    std::size_t site(const Coordinate& x) const
    {
        return (x[0] * sides[1] + x[1]) * sides[2] + x[2];
    }

    Coordinate coordinate(std::size_t site) const
    {
        return {site / (sides[1] * sides[2]), (site / sides[2]) % sides[1], site % sides[2]};
    }

    std::size_t forward(Coordinate x, std::size_t axis) const
    {
        x[axis] = (x[axis] + 1) % sides[axis];
        return site(x);
    }

    std::size_t bins() const
    {
        return std::size_t{1} << (2 * volume());
    }
};

inline constexpr std::array<Shape, 2> shapes{{
    {{3, 2, 2}, 22},
    {{2, 2, 2}, 14},
}};
inline constexpr char histogram_magic[] = "R473A-HIST-1";

inline bool little_endian()
{
    const std::uint32_t one = 1;
    return *reinterpret_cast<const unsigned char*>(&one) == 1;
}

}  // namespace r473a

#endif
