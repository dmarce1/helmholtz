#pragma once

#include <cstddef>
#include <filesystem>
#include <memory>
#include <optional>
#include <span>

namespace helmholtz {

// All dimensional quantities use CGS units; temperature is in kelvin.
struct Input {
    double temperature;
    double density;
    double abar;
    double zbar;
};

struct Species {
    double mass_fraction;
    double mass_number;
    double charge_number;
};

struct Composition {
    double abar;
    double zbar;
};

// Mass fractions must sum to one within 1e-12; no silent normalization.
[[nodiscard]] Composition composition(std::span<Species const> species);

// Partial derivatives hold the other three independent inputs fixed. As in the
// original, composition derivatives do not differentiate the Ye=1e-16 floor.
struct Quantity {
    double value{};
    double d_temperature{};
    double d_density{};
    double d_abar{};
    double d_zbar{};
};

struct Thermodynamics {
    Quantity pressure; // erg / cm^3
    Quantity energy;   // specific internal energy, erg / g
    Quantity entropy;  // specific entropy, erg / (g K)
};

struct Response {
    double cv{}; // erg / (g K)
    double cp{}; // erg / (g K)
    double gamma1{};
    double gamma2{};
    double gamma3{};
    double nabla_ad{};
    double sound_speed{}; // cm / s, original relativistic expression
    double chi_temperature{};
    double chi_density{};
    double adiabatic_pressure_derivative{}; // (dP/drho) at fixed specific entropy and composition
    double newtonian_sound_speed{};         // sqrt(adiabatic_pressure_derivative), cm/s
};

struct Consistency {
    double entropy_energy{};
    double pressure_energy{};
    double entropy_pressure{};
};

struct Result {
    Thermodynamics total;
    Thermodynamics gas; // ions + electrons/positrons + Coulomb
    Thermodynamics radiation;
    Thermodynamics ions;
    Thermodynamics electrons_positrons;
    Thermodynamics coulomb;
    Response response;
    Response gas_response;
    Quantity electron_chemical_potential;      // eta = kinetic mu_e / (k_B T)
    Quantity electron_positron_number_density; // n_e- + n_e+, cm^-3
    double ion_number_density{};
    double net_electron_number_density{}; // n_e- - n_e+, cm^-3
    double plasma_coupling{};
    Consistency consistency;
    bool coulomb_suppressed{}; // upstream fallback for nonpositive total P or e
};

struct Options {
    bool coulomb_corrections = true;
};

// Uses the embedded 541 x 201 Timmes table by default. Copies share immutable
// storage. Concurrent const evaluations require no locks or per-call allocation.
class Eos {
  public:
    static constexpr size_t density_points = 541;
    static constexpr size_t temperature_points = 201;
    static constexpr double minimum_temperature = 1.0e3;
    static constexpr double maximum_temperature = 1.0e13;
    static constexpr double minimum_electron_density = 1.0e-12; // rho Ye, g/cm^3
    static constexpr double maximum_electron_density = 1.0e15;

    Eos(); // Embedded constants: no data file, table copy, or heap allocation.
    explicit Eos(std::filesystem::path const &table_path); // Optional alternate table.

    // Invalid/nonfinite inputs throw invalid_argument; off-table states throw
    // out_of_range. No extrapolation. Abar and Zbar must both be positive.
    // Unrepresentable Coulomb coupling throws overflow_error.
    [[nodiscard]] Result evaluate(Input const &input, Options options = {}) const;

    // Invert the total (gas + radiation) EOS at fixed density and composition.
    // Energy is positive internal energy in erg/g; entropy is in erg/(g K) and may be
    // negative or zero. A finite positive guess is clamped to the table bounds.
    // Coulomb switches and cold-degenerate interpolation can make roots
    // nonunique; a guess does not guarantee the nearest root. No extrapolation.
    // Nonfinite targets/invalid guesses throw invalid_argument; targets outside
    // the searched range or nonpositive energy throw out_of_range; an unresolved
    // root (including a target in a discontinuity gap) throws runtime_error.
    [[nodiscard]] double temperature_from_energy(double density, double specific_internal_energy,
                                                 Composition const &composition,
                                                 std::optional<double> temperature_guess = std::nullopt,
                                                 Options options = {}) const;
    [[nodiscard]] double temperature_from_entropy(double density, double specific_entropy,
                                                  Composition const &composition,
                                                  std::optional<double> temperature_guess = std::nullopt,
                                                  Options options = {}) const;

    // Output size must equal input size. On an exception earlier outputs remain
    // written. Scalar evaluation and batching use exactly the same kernel.
    void evaluate(std::span<Input const> input, std::span<Result> output, Options options = {}) const;

  private:
    struct Table;
    std::shared_ptr<Table const> table_;
};

} // namespace helmholtz
