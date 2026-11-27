#include <cstdlib>
#include <exception>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

#include <helmholtz/eos.hpp>

int main(int argc, char **argv) {
    if (argc != 5 && argc != 6) {
        std::cerr << "Usage: helmholtz_example T_K RHO_CGS ABAR ZBAR [TABLE]\n";
        return 2;
    }
    try {
        auto const number = [](char const *text) {
            size_t end{};
            std::string const value(text);
            double const result = std::stod(value, &end);
            if (end != value.size()) {
                throw std::invalid_argument("Invalid numeric argument");
            }
            return result;
        };
        helmholtz::Eos const eos = argc == 6 ? helmholtz::Eos(argv[5]) : helmholtz::Eos();
        auto const result =
            eos.evaluate({number(argv[1]), number(argv[2]), number(argv[3]), number(argv[4])});
        std::cout << std::setprecision(17) << "pressure [erg/cm^3] = " << result.total.pressure.value << '\n'
                  << "energy [erg/g] = " << result.total.energy.value << '\n'
                  << "entropy [erg/g/K] = " << result.total.entropy.value << '\n'
                  << "dP/dT = " << result.total.pressure.d_temperature << '\n'
                  << "dP/drho = " << result.total.pressure.d_density << '\n'
                  << "cv [erg/g/K] = " << result.response.cv << '\n'
                  << "gamma1 = " << result.response.gamma1 << '\n'
                  << "adiabatic dP/drho [cm^2/s^2] = " << result.response.adiabatic_pressure_derivative
                  << '\n'
                  << "Newtonian sound speed [cm/s] = " << result.response.newtonian_sound_speed << '\n'
                  << "relativistic sound speed [cm/s] = " << result.response.sound_speed << '\n'
                  << "Coulomb suppressed = " << result.coulomb_suppressed << '\n';
    } catch (std::exception const &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
