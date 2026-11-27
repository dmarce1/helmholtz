#pragma once

#include <cstddef>
#include <filesystem>
#include <memory>
#include <optional>
#include <span>

#include <helmholtz/types.hpp>

namespace helmholtz {

// Mass fractions must sum to one within 1e-12; no silent normalization.
[[nodiscard]] Composition composition(std::span<Species const> species);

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

    // Non-owning view of the selected immutable table, valid while its owner lives.
    [[nodiscard]] TableView tableView() const;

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
