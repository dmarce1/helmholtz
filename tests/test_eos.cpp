#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <filesystem>
#include <fstream>
#include <future>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

#include <helmholtz/eos.hpp>

namespace {

void require(bool condition, std::string const &message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

void near(double actual, double expected, double tolerance, std::string const &message) {
    require(std::isfinite(actual) && std::isfinite(expected) &&
                std::abs(actual - expected) <= tolerance * std::max(std::abs(expected), 1.0e-100),
            message);
}

template <class Error, class F> void throws(F const &f, std::string const &message) {
    try {
        f();
    } catch (Error const &) {
        return;
    }
    throw std::runtime_error(message);
}

} // namespace

int main(int argc, char **argv) {
    if (argc != 2) {
        return 2;
    }
    try {
        helmholtz::Eos const eos;
        helmholtz::Eos const loaded(argv[1]);
        std::array const species{helmholtz::Species{0.75, 1.0, 1.0}, helmholtz::Species{0.23, 4.0, 2.0},
                                 helmholtz::Species{0.02, 12.0, 6.0}};
        auto const mean = helmholtz::composition(species);
        near(mean.abar, 1.0 / (0.75 + 0.23 / 4.0 + 0.02 / 12.0), 1.0e-15, "Abar");
        near(mean.zbar / mean.abar, 0.875, 1.0e-15, "Ye");
        helmholtz::Input const sample{1.0e8, 1.0e6, mean.abar, mean.zbar};
        auto const r = eos.evaluate(sample);
        require(r.total.pressure.value == loaded.evaluate(sample).total.pressure.value,
                "embedded matches loaded table");
        require(r.total.pressure.value > 0.0 && r.total.energy.value > 0.0, "positive totals");
        require(r.response.sound_speed > 0.0 && r.response.sound_speed < 2.99792458e10, "causal sound speed");
        require(std::abs(r.consistency.entropy_energy) < 2.0e-13 &&
                    std::abs(r.consistency.pressure_energy) < 2.0e-13 &&
                    std::abs(r.consistency.entropy_pressure) < 2.0e-13,
                "Maxwell relations");
        auto const ideal = eos.evaluate(sample, {.coulomb_corrections = false});
        constexpr double k = 1.380650424e-16;
        constexpr double na = 6.0221417930e23;
        constexpr double arad = 4.0 * 5.6704e-5 / 2.99792458e10;
        near(ideal.ions.pressure.value, sample.density / mean.abar * na * k * sample.temperature, 5.0e-15,
             "ideal ion pressure");
        near(ideal.ions.energy.value, 1.5 * na * k * sample.temperature / mean.abar, 5.0e-15,
             "ideal ion energy");
        near(ideal.radiation.energy.value, arad * std::pow(sample.temperature, 4) / sample.density, 5.0e-15,
             "Planck radiation");
        require(ideal.coulomb.pressure.value == 0.0 && ideal.coulomb.energy.value == 0.0 &&
                    ideal.coulomb.entropy.d_zbar == 0.0 && !ideal.coulomb_suppressed,
                "Coulomb option");
        near(r.total.pressure.value, r.gas.pressure.value + r.radiation.pressure.value, 1.0e-15,
             "component sum");

        // Four independent derivatives of P, e, s in regimes without severe cancellation.
        std::array const probes{helmholtz::Input{3.1e7, 2.3e3, 4.0, 2.0},
                                helmholtz::Input{2.7e8, 1.3e6, 12.0, 6.0},
                                helmholtz::Input{1.3e9, 2.1e7, 16.0, 8.0}};
        for (auto const &state : probes) {
            auto const center = eos.evaluate(state);
            for (size_t axis = 0; axis < 4; ++axis) {
                auto lower = state;
                auto upper = state;
                std::array<double *, 4> low{&lower.temperature, &lower.density, &lower.abar, &lower.zbar};
                std::array<double *, 4> high{&upper.temperature, &upper.density, &upper.abar, &upper.zbar};
                double const delta = *high[axis] * 1.0e-5;
                *low[axis] -= delta;
                *high[axis] += delta;
                auto const left = eos.evaluate(lower);
                auto const right = eos.evaluate(upper);
                std::array const q{&helmholtz::Thermodynamics::pressure, &helmholtz::Thermodynamics::energy,
                                   &helmholtz::Thermodynamics::entropy};
                for (auto member : q) {
                    auto const &value = center.total.*member;
                    std::array const derivatives{value.d_temperature, value.d_density, value.d_abar,
                                                 value.d_zbar};
                    double const fd =
                        ((right.total.*member).value - (left.total.*member).value) / (2.0 * delta);
                    near(derivatives[axis], fd, 3.0e-5, "finite difference derivative");
                }
            }
        }

        for (double t : {1.0e3, 1.0e13}) {
            for (double rho : {1.0e-12, 1.0e15}) {
                auto const corner = eos.evaluate({t, rho, 1.0, 1.0});
                require(std::isfinite(corner.total.pressure.value), "table corner");
            }
        }
        for (double bad :
             {0.0, -1.0, std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
            for (size_t axis = 0; axis < 4; ++axis) {
                auto input = sample;
                std::array<double *, 4> fields{&input.temperature, &input.density, &input.abar, &input.zbar};
                *fields[axis] = bad;
                throws<std::invalid_argument>([&] { (void)eos.evaluate(input); }, "invalid input");
            }
        }
        for (auto const &bad :
             std::array{helmholtz::Input{std::nextafter(1.0e3, 0.0), 1.0, 1.0, 1.0},
                        helmholtz::Input{std::nextafter(1.0e13, 1.0e14), 1.0, 1.0, 1.0},
                        helmholtz::Input{1.0e8, std::nextafter(1.0e-12, 0.0), 1.0, 1.0},
                        helmholtz::Input{1.0e8, std::nextafter(1.0e15, 1.0e16), 1.0, 1.0}}) {
            throws<std::out_of_range>([&] { (void)eos.evaluate(bad); }, "off-table input");
        }
        throws<std::overflow_error>([&] { (void)eos.evaluate({1.0e8, 1.0e6, 1.0, 1.0e-200}); },
                                    "underflowed Coulomb coupling");
        std::array const invalid_species{helmholtz::Species{0.5, 4.0, 2.0}};
        throws<std::invalid_argument>([&] { (void)helmholtz::composition(invalid_species); },
                                      "unnormalized composition");
        throws<std::invalid_argument>([&] { (void)helmholtz::composition({}); }, "empty composition");

        std::array<helmholtz::Result, 3> batch{};
        eos.evaluate(probes, batch);
        for (size_t i = 0; i < probes.size(); ++i) {
            require(batch[i].total.pressure.value == eos.evaluate(probes[i]).total.pressure.value,
                    "batch matches scalar");
        }
        throws<std::invalid_argument>([&] { eos.evaluate(probes, std::span(batch).first(2)); },
                                      "batch size mismatch");
        auto const copied = eos;
        auto worker = std::async(std::launch::async, [&] {
            for (size_t i = 0; i < 1000; ++i) {
                require(copied.evaluate(sample).total.energy.value == r.total.energy.value,
                        "concurrent copy");
            }
        });
        for (size_t i = 0; i < 1000; ++i) {
            require(eos.evaluate(sample).total.pressure.value == r.total.pressure.value,
                    "concurrent original");
        }
        worker.get();

        auto const bad_table = std::filesystem::current_path() / "test_truncated_helm_table.dat";
        {
            std::ofstream output(bad_table);
            output << "1.0 2.0 not_a_number\n";
        }
        throws<std::runtime_error>([&] { helmholtz::Eos const bad(bad_table); }, "malformed table");
        std::filesystem::remove(bad_table);
        throws<std::runtime_error>([&] { helmholtz::Eos const bad(bad_table); }, "missing table");
        std::cout << "API, analytic components, derivatives, boundaries, errors, batching, and concurrency "
                     "passed\n";
    } catch (std::exception const &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
