#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>

#include <helmholtz/eos.hpp>

namespace helmholtz {
namespace {

struct Point {
    double temperature;
    double value;
    double derivative;
    double scale;
    double roundoff;
    int branch;
};

double midpoint(double lower, double upper) {
    double const geometric = std::sqrt(lower * upper);
    return geometric > lower && geometric < upper ? geometric : std::midpoint(lower, upper);
}

class TemperatureSolver {
  public:
    TemperatureSolver(Eos const &eos, double density, double target, Composition const &composition,
                      Options options, Quantity Thermodynamics::*quantity)
        : eos_(eos), density_(density), target_(target), composition_(composition), options_(options),
          quantity_(quantity) {}

    double solve(std::optional<double> guess) {
        if (!std::isfinite(target_)) {
            throw std::invalid_argument("Temperature inversion requires a finite target");
        }
        if (quantity_ == &Thermodynamics::energy && target_ <= 0.0) {
            throw std::out_of_range("Specific internal energy must be positive for the Helmholtz EOS");
        }
        if (guess && (!std::isfinite(*guess) || *guess <= 0.0)) {
            throw std::invalid_argument("Temperature guess must be finite and positive");
        }
        // Evaluating the endpoints also validates density, composition and table bounds.
        auto const lower = sample(Eos::minimum_temperature);
        auto const upper = sample(Eos::maximum_temperature);
        if (lower.value == target_) {
            return lower.temperature;
        }
        if (upper.value == target_) {
            return upper.temperature;
        }
        double const initial = std::clamp(guess.value_or(midpoint(lower.temperature, upper.temperature)),
                                          lower.temperature, upper.temperature);
        auto const start = sample(initial);
        if (converged(start)) {
            return initial;
        }
        // The usual monotone case needs only a safeguarded Newton solve. A
        // residual test prevents a discontinuity from masquerading as a root.
        if (auto const root = bracket(lower, upper, start)) {
            return *root;
        }

        // Coulomb suppression can create interior roots outside the endpoint
        // range. Search table cells and split at changes of Coulomb branch.
        auto left = lower;
        for (size_t j = 1; j < Eos::temperature_points; ++j) {
            auto const right = j + 1 == Eos::temperature_points
                                   ? upper
                                   : sample(std::pow(10.0, 3.0 + static_cast<double>(j) * 0.05));
            if (auto const root = interval(left, right, initial)) {
                return *root;
            }
            left = right;
        }
        if (target_ < minimum_value_ || target_ > maximum_value_) {
            throw std::out_of_range("Target outside the attainable Helmholtz temperature range");
        }
        throw std::runtime_error(
            "No resolved Helmholtz temperature root; target may lie in a Coulomb discontinuity gap");
    }

  private:
    Point sample(double temperature) {
        auto const result =
            eos_.evaluate({temperature, density_, composition_.abar, composition_.zbar}, options_);
        auto const &q = result.total.*quantity_;
        if (!std::isfinite(q.value)) {
            throw std::runtime_error("Nonfinite EOS value during temperature inversion");
        }
        minimum_value_ = std::min(minimum_value_, q.value);
        maximum_value_ = std::max(maximum_value_, q.value);
        // Use the component magnitudes for the roundoff floor, particularly
        // when positive/negative entropy contributions cancel near s=0.
        double const scale =
            std::max({std::abs(q.value), std::abs(target_), std::abs((result.radiation.*quantity_).value),
                      std::abs((result.ions.*quantity_).value),
                      std::abs((result.electrons_positrons.*quantity_).value),
                      std::abs((result.coulomb.*quantity_).value)});
        // Differentiating a nearly T-independent degenerate free energy
        // subtracts large interpolation terms. Entropy noise scales with
        // F / cell_width; energy = F + T*s inherits T times that noise.
        int const cell = std::clamp(static_cast<int>((std::log10(temperature) - 3.0) * 20.0), 0,
                                    static_cast<int>(Eos::temperature_points) - 2);
        double const cell_width = std::pow(10.0, 3.0 + (cell + 1) * 0.05) - std::pow(10.0, 3.0 + cell * 0.05);
        double const free_energy_scale = std::abs(result.electrons_positrons.energy.value) +
                                         temperature * std::abs(result.electrons_positrons.entropy.value);
        double const entropy_noise =
            32.0 * std::numeric_limits<double>::epsilon() * (free_energy_scale / cell_width);
        double const roundoff =
            std::max(8.0 * std::numeric_limits<double>::epsilon() * scale,
                     quantity_ == &Thermodynamics::entropy ? entropy_noise : temperature * entropy_noise);
        if (!std::isfinite(roundoff)) {
            throw std::runtime_error("Nonfinite precision estimate during temperature inversion");
        }
        int const branch = !options_.coulomb_corrections || result.coulomb_suppressed
                               ? 0
                               : (result.plasma_coupling >= 1.0 ? 1 : 2);
        return {temperature, q.value, q.d_temperature, scale, roundoff, branch};
    }

    bool converged(Point const &point) const {
        double const residual = std::abs(point.value - target_);
        if (residual == 0.0) {
            return true;
        }
        if (residual <= point.roundoff) {
            return true;
        }
        return std::isfinite(point.derivative) && point.derivative > 0.0 &&
               residual <= 1.0e-12 * point.scale &&
               residual / point.derivative <= 1.0e-10 * point.temperature;
    }

    std::optional<double> bracket(Point lower, Point upper, Point current) {
        if (converged(lower)) {
            return lower.temperature;
        }
        if (converged(upper)) {
            return upper.temperature;
        }
        if ((lower.value < target_) == (upper.value < target_)) {
            return std::nullopt;
        }
        if (current.temperature <= lower.temperature || current.temperature >= upper.temperature) {
            current = sample(midpoint(lower.temperature, upper.temperature));
        }
        for (size_t iteration = 0; iteration < 128; ++iteration) {
            if (converged(current)) {
                return current.temperature;
            }
            if ((current.value < target_) == (lower.value < target_)) {
                lower = current;
            } else {
                upper = current;
            }
            double next = midpoint(lower.temperature, upper.temperature);
            // Every second step bisects in log(T), bounding progress even when
            // Newton repeatedly approaches a discontinuity or a flat region.
            if (iteration % 2 == 0 && std::isfinite(current.derivative) && current.derivative > 0.0) {
                double const newton = current.temperature - (current.value - target_) / current.derivative;
                if (std::isfinite(newton) && newton > lower.temperature && newton < upper.temperature) {
                    next = newton;
                }
            }
            if (next <= lower.temperature || next >= upper.temperature) {
                break;
            }
            current = sample(next);
        }
        return std::nullopt;
    }

    std::optional<double> interval(Point lower, Point const &upper, double initial) {
        while (lower.branch != upper.branch) {
            auto left = lower;
            auto right = upper;
            while (std::nextafter(left.temperature, right.temperature) < right.temperature) {
                double const middle = midpoint(left.temperature, right.temperature);
                if (middle <= left.temperature || middle >= right.temperature) {
                    break;
                }
                auto const point = sample(middle);
                if (converged(point)) {
                    return point.temperature;
                }
                if (point.branch == left.branch) {
                    left = point;
                } else {
                    right = point;
                }
            }
            auto const start =
                initial > lower.temperature && initial < left.temperature ? sample(initial) : lower;
            if (auto const root = bracket(lower, left, start)) {
                return root;
            }
            // Skip the jump, not the continuous interval on either side of it.
            lower = right;
        }
        auto const start =
            initial > lower.temperature && initial < upper.temperature ? sample(initial) : lower;
        return bracket(lower, upper, start);
    }

    Eos const &eos_;
    double density_;
    double target_;
    Composition composition_;
    Options options_;
    Quantity Thermodynamics::*quantity_;
    double minimum_value_ = std::numeric_limits<double>::infinity();
    double maximum_value_ = -std::numeric_limits<double>::infinity();
};

} // namespace

double Eos::temperature_from_energy(double density, double specific_internal_energy,
                                    Composition const &composition, std::optional<double> temperature_guess,
                                    Options options) const {
    return TemperatureSolver(*this, density, specific_internal_energy, composition, options,
                             &Thermodynamics::energy)
        .solve(temperature_guess);
}

double Eos::temperature_from_entropy(double density, double specific_entropy, Composition const &composition,
                                     std::optional<double> temperature_guess, Options options) const {
    return TemperatureSolver(*this, density, specific_entropy, composition, options, &Thermodynamics::entropy)
        .solve(temperature_guess);
}

} // namespace helmholtz
