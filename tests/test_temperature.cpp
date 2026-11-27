#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>

#include <helmholtz/eos.hpp>

namespace {

void require(bool condition, std::string const &message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

void near(double actual, double expected, double relative, std::string const &message) {
    require(std::isfinite(actual) && std::isfinite(expected) &&
                std::abs(actual - expected) <= relative * std::max(std::abs(expected), 1.0),
            message + ": actual=" + std::to_string(actual) + ", expected=" + std::to_string(expected));
}

template <class Error, class Function> void throws(Function const &function, std::string const &message) {
    try {
        function();
    } catch (Error const &) {
        return;
    }
    throw std::runtime_error(message);
}

double solve(helmholtz::Eos const &eos, bool entropy, double density, double target,
             helmholtz::Composition const &composition, std::optional<double> guess,
             helmholtz::Options options) {
    return entropy ? eos.temperature_from_entropy(density, target, composition, guess, options)
                   : eos.temperature_from_energy(density, target, composition, guess, options);
}

void sound_response(helmholtz::Thermodynamics const &state, helmholtz::Response const &response,
                    double density) {
    double const derivative = state.pressure.d_density - state.pressure.d_temperature *
                                                             state.entropy.d_density /
                                                             state.entropy.d_temperature;
    near(response.adiabatic_pressure_derivative, derivative, 3.0e-12, "adiabatic derivative identity");
    near(response.newtonian_sound_speed * response.newtonian_sound_speed, derivative, 3.0e-12,
         "Newtonian sound speed");
    constexpr double c2 = 2.99792458e10 * 2.99792458e10;
    near(response.sound_speed * response.sound_speed,
         derivative / (1.0 + (state.energy.value + state.pressure.value / density) / c2), 3.0e-12,
         "relativistic sound speed");
}

} // namespace

int main() {
    try {
        helmholtz::Eos const eos;
        std::array const mixture{helmholtz::Species{0.75, 1.0, 1.0}, helmholtz::Species{0.23, 4.0, 2.0},
                                 helmholtz::Species{0.02, 12.0, 6.0}};
        auto const mixed = helmholtz::composition(mixture);
        std::array const probes{helmholtz::Input{1.7e4, 2.1e-8, 1.0, 1.0},
                                helmholtz::Input{3.1e7, 2.3e3, 4.0, 2.0},
                                helmholtz::Input{2.7e8, 1.3e6, 12.0, 6.0},
                                helmholtz::Input{1.3e9, 2.1e7, 16.0, 8.0},
                                helmholtz::Input{5.3e9, 8.7e3, 56.0, 26.0},
                                helmholtz::Input{1.1e8, 1.7e6, mixed.abar, mixed.zbar}};
        size_t round_trips = 0;
        for (bool coulomb : {false, true}) {
            helmholtz::Options const options{coulomb};
            for (auto const &input : probes) {
                auto const forward = eos.evaluate(input, options);
                helmholtz::Composition const composition{input.abar, input.zbar};
                sound_response(forward.total, forward.response, input.density);
                sound_response(forward.gas, forward.gas_response, input.density);
                for (bool entropy : {false, true}) {
                    double const target = entropy ? forward.total.entropy.value : forward.total.energy.value;
                    for (auto const guess : std::array<std::optional<double>, 6>{
                             std::nullopt, input.temperature, input.temperature * 1.1, 1.0e3, 1.0e-100,
                             1.0e100}) {
                        double const recovered =
                            solve(eos, entropy, input.density, target, composition, guess, options);
                        near(recovered, input.temperature, 3.0e-8, "ordinary temperature round trip");
                        ++round_trips;
                    }
                }

                double const delta = 1.0e-4 * input.density;
                double const lower_t =
                    eos.temperature_from_entropy(input.density - delta, forward.total.entropy.value,
                                                 composition, input.temperature, options);
                double const upper_t =
                    eos.temperature_from_entropy(input.density + delta, forward.total.entropy.value,
                                                 composition, input.temperature, options);
                auto const lower =
                    eos.evaluate({lower_t, input.density - delta, input.abar, input.zbar}, options);
                auto const upper =
                    eos.evaluate({upper_t, input.density + delta, input.abar, input.zbar}, options);
                near((upper.total.pressure.value - lower.total.pressure.value) / (2.0 * delta),
                     forward.response.adiabatic_pressure_derivative, 3.0e-5,
                     "isentropic pressure finite difference");
            }
        }

        // Broad round trips include cold degenerate matter, where the quantity
        // may constrain T much less accurately than double-precision relative e.
        for (bool coulomb : {false, true}) {
            helmholtz::Options const options{coulomb};
            for (auto const composition :
                 {helmholtz::Composition{1.0, 1.0}, helmholtz::Composition{12.0, 6.0},
                  helmholtz::Composition{56.0, 26.0}}) {
                for (double rho : {1.0e-8, 1.0e-2, 1.0e4, 1.0e8, 1.0e12}) {
                    for (double temperature : {1.0e3, 2.7e4, 1.3e6, 2.1e8, 3.7e10, 1.0e13}) {
                        auto const forward =
                            eos.evaluate({temperature, rho, composition.abar, composition.zbar}, options);
                        for (bool entropy : {false, true}) {
                            auto const member = entropy ? &helmholtz::Thermodynamics::entropy
                                                        : &helmholtz::Thermodynamics::energy;
                            double const target = (forward.total.*member).value;
                            double const recovered =
                                solve(eos, entropy, rho, target, composition, std::nullopt, options);
                            require(recovered >= 1.0e3 && recovered <= 1.0e13, "inverse remains in table");
                            auto const backward =
                                eos.evaluate({recovered, rho, composition.abar, composition.zbar}, options);
                            double const scale =
                                std::max({1.0, std::abs(target), std::abs((forward.ions.*member).value),
                                          std::abs((forward.coulomb.*member).value),
                                          std::abs((forward.electrons_positrons.*member).value)});
                            double const entropy_noise =
                                entropy
                                    ? 512.0 * std::numeric_limits<double>::epsilon() *
                                          (std::abs(forward.electrons_positrons.energy.value) / temperature +
                                           std::abs(backward.electrons_positrons.energy.value) / recovered)
                                    : 0.0;
                            require(std::abs((backward.total.*member).value - target) <
                                        3.0e-11 * scale + entropy_noise,
                                    "wide-domain quantity round trip");
                            ++round_trips;
                        }
                    }
                }
            }
        }

        // Interior attainable values can lie below q(Tmin) due to the Coulomb
        // suppression switch. Find a real case, rather than assuming monotonicity.
        size_t interior_cases = 0;
        helmholtz::Composition const iron{56.0, 26.0};
        for (double rho : {1.0e-6, 1.0e-3, 1.0, 1.0e3, 1.0e6, 1.0e9}) {
            auto const cold = eos.evaluate({1.0e3, rho, iron.abar, iron.zbar});
            for (size_t j = 1; j < 201; ++j) {
                double const t = std::pow(10.0, 3.0 + 0.05 * static_cast<double>(j));
                auto const forward = eos.evaluate({t, rho, iron.abar, iron.zbar});
                for (bool entropy : {false, true}) {
                    auto const member =
                        entropy ? &helmholtz::Thermodynamics::entropy : &helmholtz::Thermodynamics::energy;
                    if ((forward.total.*member).value < (cold.total.*member).value * 0.99) {
                        double const target = (forward.total.*member).value;
                        double const recovered = solve(eos, entropy, rho, target, iron, std::nullopt, {});
                        auto const backward = eos.evaluate({recovered, rho, iron.abar, iron.zbar});
                        near((backward.total.*member).value, target, 3.0e-10,
                             "interior root below endpoint value");
                        ++interior_cases;
                    }
                }
            }
        }
        require(interior_cases > 0, "Coulomb fallback exercised");

        // Energy inherits T times the noise in the differentiated free energy.
        // This cold iron state previously failed with a distant initial guess.
        helmholtz::Input const cold_iron{4967.0214189521948, 2028559.0316238184, 56.0, 26.0};
        auto const cold_forward = eos.evaluate(cold_iron, {.coulomb_corrections = false});
        double const cold_temperature =
            eos.temperature_from_energy(cold_iron.density, cold_forward.total.energy.value, iron,
                                        37444807265.682182, {.coulomb_corrections = false});
        auto const cold_backward = eos.evaluate({cold_temperature, cold_iron.density, iron.abar, iron.zbar},
                                                {.coulomb_corrections = false});
        near(cold_backward.total.energy.value, cold_forward.total.energy.value, 2.0e-13,
             "cold energy interpolation noise");
        near(cold_temperature, cold_iron.temperature, 2.0e-6, "cold energy recovered temperature");

        helmholtz::Composition const carbon{12.0, 6.0};
        auto const negative = eos.evaluate({1.0e4, 1.0e8, 12.0, 6.0});
        require(negative.total.entropy.value < 0.0, "negative entropy fixture");
        double const negative_t = eos.temperature_from_entropy(1.0e8, negative.total.entropy.value, carbon);
        auto const negative_back = eos.evaluate({negative_t, 1.0e8, 12.0, 6.0});
        double const negative_noise = 512.0 * std::numeric_limits<double>::epsilon() *
                                      (std::abs(negative.electrons_positrons.energy.value) / 1.0e4 +
                                       std::abs(negative_back.electrons_positrons.energy.value) / negative_t);
        require(std::abs(negative_back.total.entropy.value - negative.total.entropy.value) < negative_noise,
                "negative entropy inversion");
        double const zero_t = eos.temperature_from_entropy(1.0e8, 0.0, carbon);
        auto const zero = eos.evaluate({zero_t, 1.0e8, 12.0, 6.0});
        double const zero_noise = 512.0 * std::numeric_limits<double>::epsilon() *
                                  std::abs(zero.electrons_positrons.energy.value) / zero_t;
        require(std::abs(zero.total.entropy.value) < std::max(1.0e-5, zero_noise), "zero entropy inversion");

        auto const radiation = eos.evaluate({1.0e8, 1.0e-9, 4.0, 2.0}, {.coulomb_corrections = false});
        near(radiation.response.gamma1, 4.0 / 3.0, 1.0e-6, "radiation gamma1");
        require(radiation.response.newtonian_sound_speed > 2.99792458e10,
                "Newtonian and relativistic speeds differ");
        near(radiation.response.sound_speed, 2.99792458e10 / std::sqrt(3.0), 1.0e-6,
             "radiation relativistic speed");

        for (bool entropy : {false, true}) {
            for (double bad :
                 {std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
                throws<std::invalid_argument>([&] { (void)solve(eos, entropy, 1.0e6, bad, carbon, {}, {}); },
                                              "nonfinite target");
            }
            for (double bad : {0.0, -1.0, std::numeric_limits<double>::infinity(),
                               std::numeric_limits<double>::quiet_NaN()}) {
                throws<std::invalid_argument>(
                    [&] { (void)solve(eos, entropy, 1.0e6, 1.0e15, carbon, bad, {}); }, "invalid guess");
                throws<std::invalid_argument>([&] { (void)solve(eos, entropy, bad, 1.0e15, carbon, {}, {}); },
                                              "invalid density");
                throws<std::invalid_argument>(
                    [&] { (void)solve(eos, entropy, 1.0e6, 1.0e15, {bad, 6.0}, {}, {}); },
                    "invalid composition");
            }
            throws<std::out_of_range>([&] { (void)solve(eos, entropy, 1.0e-20, 1.0e15, carbon, {}, {}); },
                                      "off-table density");
            throws<std::out_of_range>([&] { (void)solve(eos, entropy, 1.0e6, 1.0e100, carbon, {}, {}); },
                                      "unattainable large target");
            throws<std::out_of_range>([&] { (void)solve(eos, entropy, 1.0e6, -1.0e100, carbon, {}, {}); },
                                      "unattainable small target");
        }
        throws<std::out_of_range>([&] { (void)eos.temperature_from_energy(1.0e6, 0.0, carbon); },
                                  "zero energy");
        std::cout << round_trips << " energy/entropy round trips; " << interior_cases
                  << " Coulomb interior roots; isentropic derivatives, sound speeds and errors passed\n";
    } catch (std::exception const &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
