#include <cmath>
#include <optional>
#include <stdexcept>

#include <helmholtz/device.hpp>
#include <helmholtz/eos.hpp>

namespace helmholtz {
namespace {

double invert(Eos const &eos, double density, double target, Composition const &composition,
              std::optional<double> guess, Options options, Variable variable) {
    if (guess && (!std::isfinite(*guess) || *guess <= 0.0)) {
        throw std::invalid_argument("Temperature guess must be finite and positive");
    }
    double result{};
    switch (temperature(eos.tableView(), density, target, composition, variable, Component::total, result,
                        options, guess.value_or(0.0))) {
    case Status::success:
        return result;
    case Status::invalid_input:
        throw std::invalid_argument("Invalid Helmholtz temperature inversion input");
    case Status::out_of_range:
        throw std::out_of_range("Target or state outside the attainable Helmholtz temperature range");
    case Status::overflow:
        throw std::overflow_error("Unrepresentable Coulomb coupling for this composition");
    default:
        throw std::runtime_error(
            "No resolved Helmholtz temperature root; target may lie in a Coulomb discontinuity gap");
    }
}

} // namespace

double Eos::temperature_from_energy(double density, double specific_internal_energy,
                                    Composition const &composition, std::optional<double> temperature_guess,
                                    Options options) const {
    return invert(*this, density, specific_internal_energy, composition, temperature_guess, options,
                  Variable::energy);
}

double Eos::temperature_from_entropy(double density, double specific_entropy, Composition const &composition,
                                     std::optional<double> temperature_guess, Options options) const {
    return invert(*this, density, specific_entropy, composition, temperature_guess, options,
                  Variable::entropy);
}

} // namespace helmholtz
