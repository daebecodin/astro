/** @file
 * Handle each alternative of a std::variant with its own lambda.
 */
#pragma once

namespace astro::detail
{
/**
 * Combine lambdas into one callable. std::visit then picks the lambda that matches the stored type, and the code does
 * not compile if an alternative has no matching lambda.
 */
template <typename... Handlers> struct overloaded : Handlers...
{
    using Handlers::operator()...;
};
} // namespace astro::detail
