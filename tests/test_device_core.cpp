#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include <helmholtz/device.hpp>
#include <helmholtz/eos.hpp>

namespace {

void require(bool condition, std::string const &message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

void near(double actual, double expected, double tolerance, std::string const &message) {
    require(std::isfinite(actual) && std::isfinite(expected) &&
                std::abs(actual - expected) <= tolerance * std::max(std::abs(expected), 1.0),
            message);
}

// Exercise the same POD relocation used when uploading a table to a device.
struct RelocatedTable {
    helmholtz::TableView view;
    std::array<std::vector<double>, 30> arrays;

    explicit RelocatedTable(helmholtz::TableView const &source) : view(source) {
        size_t n = 0;
        auto field = [&](helmholtz::FieldView &target) {
            auto &values = arrays[n++];
            values.assign(target.values,
                          target.values + helmholtz::density_points * helmholtz::temperature_points);
            target.values = values.data();
        };
        field(view.f);
        field(view.fd);
        field(view.ft);
        field(view.fdd);
        field(view.ftt);
        field(view.fdt);
        field(view.fddt);
        field(view.fdtt);
        field(view.fddtt);
        field(view.dpdf);
        field(view.dpdfd);
        field(view.dpdft);
        field(view.dpdfdt);
        field(view.ef);
        field(view.efd);
        field(view.eft);
        field(view.efdt);
        field(view.xf);
        field(view.xfd);
        field(view.xft);
        field(view.xfdt);
        auto coordinates = [&](double const *&target, size_t count) {
            auto &values = arrays[n++];
            values.assign(target, target + count);
            target = values.data();
        };
        coordinates(view.d, helmholtz::density_points + 1);
        coordinates(view.dd_sav, helmholtz::density_points + 1);
        coordinates(view.dd2_sav, helmholtz::density_points + 1);
        coordinates(view.ddi_sav, helmholtz::density_points + 1);
        coordinates(view.t, helmholtz::temperature_points + 1);
        coordinates(view.dt_sav, helmholtz::temperature_points + 1);
        coordinates(view.dt2_sav, helmholtz::temperature_points + 1);
        coordinates(view.dti_sav, helmholtz::temperature_points + 1);
        coordinates(view.dt2i_sav, helmholtz::temperature_points + 1);
    }
};

void compare(helmholtz::Quantity const &a, helmholtz::Quantity const &b) {
    require(a.value == b.value && a.d_temperature == b.d_temperature && a.d_density == b.d_density &&
                a.d_abar == b.d_abar && a.d_zbar == b.d_zbar,
            "relocated table quantity parity");
}

void compare(helmholtz::Thermodynamics const &a, helmholtz::Thermodynamics const &b) {
    compare(a.pressure, b.pressure);
    compare(a.energy, b.energy);
    compare(a.entropy, b.entropy);
}

void roundTrip(helmholtz::TableView const &table, helmholtz::Input const &input,
               helmholtz::Result const &forward, helmholtz::Options options, helmholtz::Component component,
               helmholtz::Variable variable) {
    auto const &state = component == helmholtz::Component::gas ? forward.gas : forward.total;
    double const target = variable == helmholtz::Variable::pressure ? state.pressure.value
                          : variable == helmholtz::Variable::energy ? state.energy.value
                                                                    : state.entropy.value;
    for (double guess : {0.0, input.temperature * 0.1, input.temperature * 10.0}) {
        double recovered = -1.0;
        auto const status = helmholtz::temperature(table, input.density, target, {input.abar, input.zbar},
                                                   variable, component, recovered, options, guess);
        require(status == helmholtz::Status::success, "gas/total temperature inversion status");
        near(recovered, input.temperature, 3.0e-7, "gas/total temperature round trip");
        helmholtz::Result inverted;
        require(helmholtz::evaluate(table, {recovered, input.density, input.abar, input.zbar}, inverted,
                                    options) == helmholtz::Status::success,
                "inverse forward evaluation");
        auto const &solution = component == helmholtz::Component::gas ? inverted.gas : inverted.total;
        double const actual = variable == helmholtz::Variable::pressure ? solution.pressure.value
                              : variable == helmholtz::Variable::energy ? solution.energy.value
                                                                        : solution.entropy.value;
        near(actual, target, 2.0e-10, "inverse quantity residual");
    }
}

} // namespace

int main() {
    static_assert(std::is_trivially_copyable_v<helmholtz::TableView>);
    static_assert(std::is_trivially_copyable_v<helmholtz::Result>);
    try {
        helmholtz::Eos const eos;
        RelocatedTable const copied(eos.tableView());
        std::array const probes{
            helmholtz::Input{1.7e4, 2.1e-8, 1.0, 1.0}, helmholtz::Input{3.1e7, 2.3e3, 4.0, 2.0},
            helmholtz::Input{2.7e8, 1.3e6, 12.0, 6.0}, helmholtz::Input{1.3e9, 2.1e7, 16.0, 8.0},
            helmholtz::Input{5.3e9, 8.7e3, 56.0, 26.0}};
        for (bool coulomb : {false, true}) {
            helmholtz::Options const options{coulomb};
            for (auto const &input : probes) {
                auto const expected = eos.evaluate(input, options);
                helmholtz::Result actual;
                require(helmholtz::evaluate(copied.view, input, actual, options) ==
                            helmholtz::Status::success,
                        "relocated evaluation status");
                compare(actual.total, expected.total);
                compare(actual.gas, expected.gas);
                compare(actual.radiation, expected.radiation);
                compare(actual.electrons_positrons, expected.electrons_positrons);
                compare(actual.electron_chemical_potential, expected.electron_chemical_potential);
                compare(actual.electron_positron_number_density, expected.electron_positron_number_density);
                for (auto component : {helmholtz::Component::total, helmholtz::Component::gas}) {
                    require(helmholtz::validate(actual, component) == helmholtz::Status::success,
                            "independent component validation");
                    for (auto variable : {helmholtz::Variable::pressure, helmholtz::Variable::energy,
                                          helmholtz::Variable::entropy}) {
                        roundTrip(copied.view, input, actual, options, component, variable);
                    }
                }
            }
        }
        helmholtz::Result result;
        require(helmholtz::evaluate({}, probes[0], result) == helmholtz::Status::invalid_input,
                "empty table rejected");
        auto invalid = probes[0];
        invalid.temperature = 0.0;
        require(helmholtz::evaluate(copied.view, invalid, result) == helmholtz::Status::invalid_input,
                "nonpositive temperature rejected");
        invalid.temperature = 999.0;
        require(helmholtz::evaluate(copied.view, invalid, result) == helmholtz::Status::out_of_range,
                "off-table temperature rejected");
        invalid = probes[0];
        invalid.density = std::numeric_limits<double>::infinity();
        require(helmholtz::evaluate(copied.view, invalid, result) == helmholtz::Status::invalid_input,
                "infinite density rejected");
        double output = 123.0;
        require(helmholtz::temperature(copied.view, 1.0, -1.0, {1.0, 1.0}, helmholtz::Variable::energy,
                                       helmholtz::Component::gas,
                                       output) == helmholtz::Status::out_of_range &&
                    output == 123.0,
                "failed inverse preserves output");
        auto independent = eos.evaluate(probes[1]);
        independent.gas.pressure.value = -1.0;
        require(helmholtz::validate(independent, helmholtz::Component::gas) ==
                    helmholtz::Status::invalid_state,
                "gas pressure checked independently");
        require(helmholtz::validate(independent, helmholtz::Component::total) == helmholtz::Status::success,
                "gas failure does not alter total validation");
        independent = eos.evaluate(probes[1]);
        independent.gas.entropy.value = -1.0;
        require(helmholtz::validate(independent, helmholtz::Component::gas) == helmholtz::Status::success,
                "signed physical entropy allowed");
        std::cout << "Host/device core relocation, status, and gas/total inversion tests passed\n";
    } catch (std::exception const &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
