#pragma once

#include <charconv>
#include <cmath>
#include <exception>
#include <expected>
#include <format>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>

namespace nbody
{

//converts text to a number; the whole text must be consumed, otherwise an error is returned
template<typename T>
    requires std::is_arithmetic_v<T>
std::expected<T, std::string> parseNumber(const std::string_view text)
{
    if (text.empty())
    {
        return std::unexpected(std::string{"empty value"});
    }

    if constexpr (std::is_floating_point_v<T>)
    {
        //std::stod is used instead of std::from_chars because some standard libraries
        //(e.g. older libc++ on macOS) do not implement from_chars for floating point numbers
        try
        {
            const std::string copy{text};
            std::size_t processedCharacters{0};
            const auto value{std::stod(copy, &processedCharacters)};
            if (processedCharacters != copy.size())
            {
                return std::unexpected(std::format("'{}' is not a valid number", text));
            }
            if (!std::isfinite(value))
            {
                return std::unexpected(std::format("'{}' is not a finite number", text));
            }
            return static_cast<T>(value);
        }
        catch (const std::exception&)
        {
            return std::unexpected(std::format("'{}' is not a valid number", text));
        }
    }
    else
    {
        T value{};
        const auto [end, errorCode]{std::from_chars(text.data(), text.data() + text.size(), value)};
        if (errorCode != std::errc{} || end != text.data() + text.size())
        {
            return std::unexpected(std::format("'{}' is not a valid integer", text));
        }
        return value;
    }
}

}