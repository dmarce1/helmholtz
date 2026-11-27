#pragma once

#include <cstddef>

#if defined(__CUDACC__)
#define HELMHOLTZ_HD __host__ __device__
#else
#define HELMHOLTZ_HD
#endif

// Keep the full EOS and inverse out of CUDA callers to limit kernel code size.
// The C++ inline specifier still supplies header-safe linkage; host optimization
// is unaffected, and only the device pass receives the noinline attribute.
#if defined(__CUDA_ARCH__)
#define HELMHOLTZ_DEVICE_NOINLINE __noinline__
#else
#define HELMHOLTZ_DEVICE_NOINLINE
#endif

namespace helmholtz {

inline constexpr size_t density_points = 541;
inline constexpr size_t temperature_points = 201;
inline constexpr double minimum_temperature = 1.0e3;
inline constexpr double maximum_temperature = 1.0e13;
inline constexpr double minimum_electron_density = 1.0e-12;
inline constexpr double maximum_electron_density = 1.0e15;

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

// Status-returning evaluation is usable on a device; the Eos host wrapper maps
// failures to its established exception types.
enum class Status { success, invalid_input, out_of_range, overflow, invalid_state, no_convergence };
enum class Component { total, gas };
enum class Variable { pressure, energy, entropy };

// Non-owning immutable table data. The owner must outlive every evaluation;
// device callers provide pointers to copies resident on the selected device.
struct FieldView {
    double const *values{};

    HELMHOLTZ_HD double const &operator()(size_t i, size_t j) const {
        return values[(j - 1) * density_points + i - 1];
    }
};

struct TableView {
    FieldView f{};
    FieldView fd{};
    FieldView ft{};
    FieldView fdd{};
    FieldView ftt{};
    FieldView fdt{};
    FieldView fddt{};
    FieldView fdtt{};
    FieldView fddtt{};
    FieldView dpdf{};
    FieldView dpdfd{};
    FieldView dpdft{};
    FieldView dpdfdt{};
    FieldView ef{};
    FieldView efd{};
    FieldView eft{};
    FieldView efdt{};
    FieldView xf{};
    FieldView xfd{};
    FieldView xft{};
    FieldView xfdt{};
    double const *d{};
    double const *dd_sav{};
    double const *dd2_sav{};
    double const *ddi_sav{};
    double const *t{};
    double const *dt_sav{};
    double const *dt2_sav{};
    double const *dti_sav{};
    double const *dt2i_sav{};
};

} // namespace helmholtz
