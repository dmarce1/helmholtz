# Helmholtz EOS, C++23

A double-precision C++23 translation of F. X. Timmes's
[Helmholtz equation of state](https://cococubed.com/code_pages/eos.shtml).
The production library has no Fortran or third-party dependencies.

**The complete table is compiled into the library. Applications need no external
data file.** Construct `helmholtz::Eos` without arguments. The generated constants
are private to the library, so application translation units do not parse them.
EOS evaluation itself takes place at runtime.

## Build and use

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF
cmake --build build -j 1
./build/helmholtz_example 1e8 1e6 12 6
```

```cpp
#include <helmholtz/eos.hpp>

helmholtz::Eos const eos;
auto const state = eos.evaluate({
    .temperature = 1.0e8, // K
    .density = 1.0e6,     // g/cm^3
    .abar = 12.0,
    .zbar = 6.0
});
double const pressure = state.total.pressure.value;       // erg/cm^3
double const energy = state.total.energy.value;           // erg/g
double const dp_drho = state.total.pressure.d_density;
double const sound_speed = state.response.newtonian_sound_speed; // cm/s, Newtonian hydro
```

With `add_subdirectory`, link against `helmholtz::helmholtz`. Installation also
provides `find_package(helmholtz CONFIG REQUIRED)` and the same target:

```sh
cmake --install build --prefix /your/install/prefix
```

The installed package contains the library, headers, CMake configuration, and
documentation. It neither installs nor requires `helm_table.dat`. Normal builds
also require neither that file nor Python; the generated C++ sources are included.

For an alternate table with the same grid and layout, explicitly construct
`helmholtz::Eos("path/to/helm_table.dat")`. The example accepts an optional fifth
argument containing this path. Missing, malformed, or truncated files throw
`std::runtime_error`.

## Inputs and outputs

Inputs are temperature, mass density, mean atomic mass `abar`, and mean charge
`zbar`. All units are CGS, with temperature in kelvin. The plasma is fully ionized.
For mass fractions `X_i`, mass numbers `A_i`, and charge numbers `Z_i`,

\[
\bar A = \left(\sum_i X_i/A_i\right)^{-1},\qquad
\bar Z = \bar A\sum_i X_i Z_i/A_i.
\]

`composition(std::span<Species const>)` computes these means, checks the species,
and requires mass fractions to sum to one within `1e-12`.

## Recover temperature from internal energy or entropy

Both inversions hold mass density and composition fixed and use the **total**
EOS (ions, electrons/positrons, radiation, and the selected Coulomb corrections):

```cpp
helmholtz::Composition const composition{12.0, 6.0};
double const t_from_e = eos.temperature_from_energy(rho, specific_internal_energy, composition);
double const t_from_s = eos.temperature_from_entropy(rho, specific_entropy, composition);

// Optional initial guess in kelvin:
double const t_with_guess = eos.temperature_from_energy(rho, specific_internal_energy, composition, 1.0e8);

// Use the same Coulomb option as the forward evaluation:
double const t_without_coulomb = eos.temperature_from_entropy(
    rho, specific_entropy, composition, std::nullopt, {.coulomb_corrections = false});
```

Specific internal energy is in erg/g, excludes bulk kinetic energy, and must be
positive in this EOS. Specific entropy is in erg/(g K); negative and zero entropy
are accepted. Finite positive guesses outside the table are clamped to its
temperature bounds. Returned temperatures remain within `[1e3, 1e13]` K.

The solver uses analytic `de/dT` or `ds/dT` with safeguarded Newton iterations and
geometric bisection. It checks the residual as well as the implied temperature
correction; a narrow bracket alone does not establish convergence. If the first
bracket fails, it searches temperature cells and splits detected Coulomb
transitions. This also finds interior roots below the cold endpoint value.
The original Coulomb switches and cold-degenerate interpolation can produce
multiple roots, so a guess guides the initial solve but does not guarantee the
nearest root. At extreme cold degeneracy, the upstream interpolant can even have
negative heat capacity with Coulomb corrections disabled. Nonmonotonic tables
are not guaranteed to have every root discovered.

Above the estimated floating-point noise, acceptance requires a relative quantity
residual of `1e-12` (scaled by component magnitudes) and an implied relative
temperature correction of `1e-10`. These are convergence targets, **not universal
temperature-accuracy guarantees**. In degenerate matter, energy can depend very
weakly on temperature. Entropy additionally loses precision when differentiating
a much larger free energy; its noise estimate accounts for free energy divided
by the temperature-cell width. Energy inherits this noise multiplied by `T`
through `e = F + T*s`. A residual within estimated numerical noise is accepted.
A temperature inferred from such a state can be less accurate than the nominal
tolerance, even when its forward energy or entropy matches.

Nonfinite targets or invalid guesses throw `std::invalid_argument`; nonpositive
internal energy and targets outside the searched attainable range throw
`std::out_of_range`. An unresolved target, including one in a resolvable
discontinuity gap, throws `std::runtime_error`. Forward-EOS input errors propagate.
No kinetic or rest-mass energy is automatically subtracted from the supplied target.

## Host/device core

`<helmholtz/device.hpp>` provides a header-only C++20-compatible numerical core,
annotated for CUDA when compiled by NVCC. It uses the same arithmetic as the
C++23 `Eos` host interface. `Eos::tableView()` returns a trivially copyable,
non-owning `TableView`; its pointers remain valid while the table owner lives.
For device calls, copy the 21 table fields and nine coordinate/spacing arrays
to device-accessible storage and replace the view's pointers. The library does
not allocate CUDA storage or select a CUDA device. Each field has
`density_points * temperature_points` doubles; density coordinate arrays have
`density_points + 1`, and temperature coordinate arrays have
`temperature_points + 1` doubles.

```cpp
#include <helmholtz/device.hpp>
#include <helmholtz/eos.hpp>

helmholtz::Eos const eos;
auto const table = eos.tableView();
helmholtz::Result result;
auto status = helmholtz::evaluate(table, {1.0e8, 1.0e6, 12.0, 6.0}, result);
double temperature{};
status = helmholtz::temperature(table, 1.0e6, result.gas.energy.value, {12.0, 6.0},
    helmholtz::Variable::energy, helmholtz::Component::gas, temperature);
```

`evaluate` and `temperature` return `Status`, without exceptions or allocations.
The inverse supports pressure, specific energy, and specific entropy for either
`Component::total` or `Component::gas`. Its optional final temperature guess is
zero when unspecified; positive guesses are clamped to the temperature domain.
The output temperature changes only on success. The solver preserves safeguarded
Newton iteration, logarithmic bisection, interpolation noise estimates, and
Coulomb branch searches from the host inverse. It does not extrapolate.

Use the gas component and gas-only inversions when radiation is evolved separately.
`validate(result, component)` independently checks positive material pressure,
energy, heat capacity, and adiabatic pressure derivative, plus finite entropy and
derivatives. In particular, the upstream Coulomb fallback tests total quantities
and cannot guarantee gas-only admissibility. Signed entropy is accepted.
Raw forward evaluation retains upstream behavior; call `validate` before using
an EOS result for hydrodynamics. Device arithmetic should retain IEEE behavior;
do not compile this core with fast math.

## Adiabatic derivative and sound speeds

For Newtonian hydrodynamics at fixed composition, use

\[
\left(\frac{\partial P}{\partial\rho}\right)_s
=P_\rho-P_T\frac{s_\rho}{s_T}
=\Gamma_1\frac{P}{\rho}=c_{\mathrm N}^2.
\]

This is `state.response.adiabatic_pressure_derivative` in cm²/s²;
`state.response.newtonian_sound_speed` is its square root in cm/s. The existing
`state.response.sound_speed` retains Timmes's relativistic expression:

\[
c_{\mathrm{rel}}^2
=\frac{c_{\mathrm N}^2}{1+(e+P/\rho)/c^2}.
\]

The relativistic electron/positron thermodynamics can still be used in a Newtonian
fluid calculation; select the sound speed appropriate to the fluid equations.
`gas_response` provides the same fields for gas alone, holding **gas entropy**
fixed rather than total entropy. These derivatives describe smooth EOS branches;
the underlying Coulomb switches themselves are discontinuities.

## Forward thermodynamic outputs

`Result` includes pressure, specific internal energy, specific entropy, and their
first partial derivatives with respect to all four inputs, separately for total,
gas, radiation, ions, electrons/positrons, and Coulomb contributions. It also
contains total and gas heat capacities, three adiabatic exponents, adiabatic
gradient, pressure exponents, relativistic sound speed, electron chemical
potential, number densities, plasma coupling, and three Maxwell residuals.

The electron/positron component includes both species. The chemical potential is
the dimensionless kinetic electron chemical potential, with electron rest mass
subtracted before division by `k_B T`. Total lepton number density is
`n_e- + n_e+`; net electron number density is `n_e- - n_e+`. Upstream's separate
positron outputs are unused zero placeholders and are not exposed as physical
quantities here. Unassigned higher derivatives in the original common blocks are
also not exposed.

Default instances reference the same immutable constants without copying or
allocating the table. File-loaded copies share immutable owned storage. Concurrent
const calls are supported; evaluation has no global scratch state or per-call
allocation. A `std::span` batch overload applies the same scalar kernel. If a row
throws, earlier rows have already been written.

## Table contents and numerical fidelity

There are **541 × 201 = 108,741 grid points**. Each stores 21 doubles:

| Block | Values per point |
| --- | ---: |
| Free energy: `F, F_rho, F_T, F_rhorho, F_TT, F_rhoT, F_rhorhoT, F_rhoTT, F_rhorhoTT` | 9 |
| Pressure density derivative and its first/mixed derivatives | 4 |
| Chemical potential and its first/mixed derivatives | 4 |
| Electron–positron number density and its first/mixed derivatives | 4 |

Here the table density coordinate is `rho * Ye`. The complete payload is
**2,283,561 doubles = 18,268,488 bytes ≈ 17.4 MiB**. Definitions use hexadecimal
floating-point literals in 21 private translation units to preserve the exact
binary64 values and limit compiler memory. They reside in read-only static data.
The small coordinate/spacing arrays are initialized once on first construction.

The port preserves the original constants and arithmetic, biquintic free-energy
interpolation, auxiliary bicubic interpolations, and analytic ion, photon, and
Coulomb terms. Logarithms locate cells; interpolation uses physical coordinates.
The separate pressure-density derivative table intentionally avoids cancellation
in hot, dilute pair plasmas. It is not replaced with a second derivative of the
free-energy interpolant.

Yakovlev–Shalybkov Coulomb corrections are enabled by default. As upstream, all
Coulomb values and derivatives are suppressed when the corrected **total pressure
or energy** would be nonpositive. `coulomb_suppressed` reports that fallback.
Explicitly disabling corrections uses
`eos.evaluate(input, {.coulomb_corrections = false})`.

The valid table domain, including endpoints, is:

- `1e3 <= T <= 1e13` K;
- `1e-12 <= rho * Ye <= 1e15` g/cm³;
- `Ye = max(1e-16, zbar / abar)` using the upstream arithmetic order.

Nonpositive/nonfinite inputs throw `std::invalid_argument`; out-of-table states
throw `std::out_of_range`. There is no extrapolation. Unrepresentable Coulomb
coupling throws `std::overflow_error`. As in the original, composition derivatives
do not differentiate the `Ye` floor. The table rectangle is not a guarantee that
all extreme compositions or states are physically meaningful: the ions remain a
classical single mean species, mixing entropy and partial ionization are absent,
and the two Coulomb fits have a small mismatch at coupling one. These behaviors
have not been replaced with a different EOS model.

## Validation

Regular tests use only C++ and the preserved upstream data for integrity checks:

```sh
cmake -S . -B build -DBUILD_TESTING=ON
cmake --build build -j 1
ctest --test-dir build --output-on-failure -j 1
```

For independent comparison against the original Fortran, enable the optional
oracle (requires a Fortran compiler and Python 3):

```sh
cmake -S . -B build -DBUILD_TESTING=ON -DHELMHOLTZ_FORTRAN_VALIDATION=ON
cmake --build build -j 1
ctest --test-dir build --output-on-failure -j 1
```

The oracle compiles unmodified upstream routines after removing only the example
main program. It compares all 126 assigned outputs for 2,264 states spanning the
table, four compositions, grid endpoints and adjacent floats, random interiors,
both Coulomb fits, and the suppression fallback. Embedded and file-loaded paths
must agree. Separate tests check every embedded double against the original data,
analytic components, finite-difference derivatives, Maxwell residuals, error
handling, batching, and concurrent use.

`tools/embed_table.py` reproducibly regenerates the private constants from the
checksum-verified original table. This is a maintenance tool, not a build step.
See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) for source attribution and
checksums. Numerical equivalence tests are not application-level simulation or
performance qualification.

Validation on 2026-11-23 with GCC/GFortran 15.2 and floating-point contraction
disabled: all four release tests passed. The 285,264 compared EOS outputs agreed
exactly as parsed binary64 values; all 2,283,561 embedded entries matched the file
bit for bit. All three C++ tests also passed AddressSanitizer and UndefinedBehaviorSanitizer.
Leak checking was disabled because LeakSanitizer cannot operate under the execution
environment's tracing restrictions. A separate source copy without the `data/`
directory built and installed a shared library, and an independent
`find_package` consumer evaluated the EOS successfully using that installation.

The temperature-inversion test additionally covers energy/entropy round trips,
initial guesses, table endpoints, degeneracy, both Coulomb options, interior roots
below endpoint values, negative/zero entropy, and invalid inputs. Adiabatic
derivatives are checked against pressure differences along a numerically recovered
isentrope, and both sound-speed formulas are checked in gas- and radiation-dominated
conditions.

An additional deterministic probe exercised 8,096 inversions, including 1,000
random states across the full table, both Coulomb options, both inverse quantities,
and default/distant guesses. All calls completed and forward residuals met the
component-scaled, noise-aware bounds. This does not assert recovery of the original
temperature on nonunique or poorly conditioned branches. An independent installed
package consumer also exercised both inversions and the new response fields with
no table file.
