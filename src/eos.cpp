// C++23 translation of F. X. Timmes's helmholtz.f90.
// Original constants and arithmetic are retained for reference equivalence.
// See THIRD_PARTY_NOTICES.md and third_party/timmes/ for provenance.
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <initializer_list>
#include <locale>
#include <stdexcept>
#include <string>
#include <vector>

#include <helmholtz/eos.hpp>
#include "embedded_table.hpp"

namespace helmholtz {
namespace {

constexpr double pi = 3.1415926535897932384;
constexpr double h = 6.6260689633e-27;
constexpr double qe = 4.8032042712e-10;
constexpr double avo = 6.0221417930e23;
constexpr double clight = 2.99792458e10;
constexpr double kerg = 1.380650424e-16;
constexpr double amu = 1.66053878283e-24;
constexpr double asol = 4.0 * 5.6704e-5 / clight;
constexpr double sioncon = (2.0 * pi * amu * kerg) / (h * h);
constexpr double forth = 4.0 / 3.0;
constexpr double kergavo = kerg * avo;
constexpr double asoli3 = asol / 3.0;
constexpr double light2 = clight * clight;
constexpr double a1 = -0.898004;
constexpr double b1 = 0.96786;
constexpr double c1 = 0.220703;
constexpr double d1 = -0.86097;
constexpr double e1 = 2.5269;
constexpr double a2 = 0.29561;
constexpr double b2 = 1.9885;
constexpr double c2 = 0.288675;
constexpr double third = 1.0 / 3.0;
constexpr double esqu = qe * qe;

struct Field {
    std::span<double const> values;
    std::vector<double> owned;

    explicit Field(std::span<double const> data) : values(data) {}

    double const &operator()(size_t i, size_t j) const {
        return values[(j - 1) * Eos::density_points + i - 1];
    }
};

bool positive_finite(double x) { return std::isfinite(x) && x > 0.0; }

} // namespace

struct Eos::Table {
    Field f{detail::f}, fd{detail::fd}, ft{detail::ft}, fdd{detail::fdd}, ftt{detail::ftt}, fdt{detail::fdt},
        fddt{detail::fddt}, fdtt{detail::fdtt}, fddtt{detail::fddtt}, dpdf{detail::dpdf},
        dpdfd{detail::dpdfd}, dpdft{detail::dpdft}, dpdfdt{detail::dpdfdt}, ef{detail::ef}, efd{detail::efd},
        eft{detail::eft}, efdt{detail::efdt}, xf{detail::xf}, xfd{detail::xfd}, xft{detail::xft},
        xfdt{detail::xfdt};
    std::array<double, density_points + 1> d{}, dd_sav{}, dd2_sav{}, ddi_sav{};
    std::array<double, temperature_points + 1> t{}, dt_sav{}, dt2_sav{}, dti_sav{}, dt2i_sav{};

    Table(Table const &) = delete;
    Table &operator=(Table const &) = delete;

    explicit Table(std::filesystem::path const &path) : Table() {
        std::ifstream input(path);
        input.imbue(std::locale::classic());
        if (!input) {
            throw std::runtime_error("Cannot open Helmholtz table: " + path.string());
        }
        auto const read_block = [&](std::initializer_list<Field *> fields) {
            for (auto *field : fields) {
                field->owned.resize(density_points * temperature_points);
                field->values = field->owned;
            }
            for (size_t j = 1; j <= temperature_points; ++j) {
                for (size_t i = 1; i <= density_points; ++i) {
                    for (auto *field : fields) {
                        double &value = field->owned[(j - 1) * density_points + i - 1];
                        if (!(input >> value) || !std::isfinite(value)) {
                            throw std::runtime_error("Malformed or truncated Helmholtz table: " +
                                                     path.string());
                        }
                    }
                }
            }
        };
        read_block({&f, &fd, &ft, &fdd, &ftt, &fdt, &fddt, &fdtt, &fddtt});
        read_block({&dpdf, &dpdfd, &dpdft, &dpdfdt});
        read_block({&ef, &efd, &eft, &efdt});
        read_block({&xf, &xfd, &xft, &xfdt});
        std::string extra;
        if (input >> extra) {
            throw std::runtime_error("Unexpected trailing data in Helmholtz table: " + path.string());
        }
    }

    Table() {
        for (size_t i = 1; i <= density_points; ++i) {
            d[i] = std::pow(10.0, -12.0 + static_cast<double>(i - 1) * 0.05);
        }
        for (size_t j = 1; j <= temperature_points; ++j) {
            t[j] = std::pow(10.0, 3.0 + static_cast<double>(j - 1) * 0.05);
        }
        for (size_t i = 1; i < density_points; ++i) {
            dd_sav[i] = d[i + 1] - d[i];
            dd2_sav[i] = dd_sav[i] * dd_sav[i];
            ddi_sav[i] = 1.0 / dd_sav[i];
        }
        for (size_t j = 1; j < temperature_points; ++j) {
            dt_sav[j] = t[j + 1] - t[j];
            dt2_sav[j] = dt_sav[j] * dt_sav[j];
            dti_sav[j] = 1.0 / dt_sav[j];
            dt2i_sav[j] = 1.0 / dt2_sav[j];
        }
    }
};

Eos::Eos() {
    static Table const embedded;
    // Aliasing an empty owner references static-lifetime storage without a
    // control block, reference counting, or a copy of the table constants.
    table_ = std::shared_ptr<Table const>(std::shared_ptr<Table const>{}, &embedded);
}

Eos::Eos(std::filesystem::path const &table_path) : table_(std::make_shared<Table>(table_path)) {}

Composition composition(std::span<Species const> species) {
    double sum = 0.0;
    double ions = 0.0;
    double electrons = 0.0;
    for (auto const &item : species) {
        if (!std::isfinite(item.mass_fraction) || item.mass_fraction < 0.0 ||
            !positive_finite(item.mass_number) || !std::isfinite(item.charge_number) ||
            item.charge_number < 0.0 || item.charge_number > item.mass_number) {
            throw std::invalid_argument("Invalid Helmholtz composition species");
        }
        sum += item.mass_fraction;
        ions += item.mass_fraction / item.mass_number;
        electrons += item.mass_fraction * item.charge_number / item.mass_number;
    }
    if (std::abs(sum - 1.0) > 1.0e-12 || !positive_finite(ions) || !positive_finite(electrons)) {
        throw std::invalid_argument("Mass fractions must sum to one and give positive Abar and Zbar");
    }
    Composition const result{1.0 / ions, electrons / ions};
    if (!positive_finite(result.abar) || !positive_finite(result.zbar)) {
        throw std::invalid_argument("Unrepresentable mean composition");
    }
    return result;
}

void Eos::evaluate(std::span<Input const> input, std::span<Result> output, Options options) const {
    if (input.size() != output.size()) {
        throw std::invalid_argument("Helmholtz batch input and output sizes differ");
    }
    for (size_t i = 0; i < input.size(); ++i) {
        output[i] = evaluate(input[i], options);
    }
}

Result Eos::evaluate(Input const &input, Options options) const {
    double const temp = input.temperature;
    double const den = input.density;
    double const abar = input.abar;
    double const zbar = input.zbar;
    if (!positive_finite(temp) || !positive_finite(den) || !positive_finite(abar) || !positive_finite(zbar)) {
        throw std::invalid_argument("T, rho, Abar, and Zbar must be finite and positive");
    }
    double const table_density = std::max(1.0e-16, (1.0 / abar) * zbar) * den;
    if (!std::isfinite(table_density) || temp < minimum_temperature || temp > maximum_temperature ||
        table_density < minimum_electron_density || table_density > maximum_electron_density) {
        throw std::out_of_range("State outside Helmholtz table: T in [1e3,1e13], rho*Ye in [1e-12,1e15]");
    }
    Result result{};
    int iat{}, jat{};
    std::array<double, 36> fi{};
    double chid{}, chid_gas{}, chit{}, chit_gas{}, cp{}, cp_gas{}, cv{};
    double cv_gas{}, ddsi0mt{}, ddsi0t{}, ddsi1mt{}, ddsi1t{}, ddsi2mt{}, ddsi2t{};
    double decoulda{}, decouldd{}, decouldt{}, decouldz{}, deepda{}, deepdd{}, deepdt{};
    double deepdz{}, degasda{}, degasdd{}, degasdt{}, degasdz{}, deionda{}, deiondd{};
    double deiondt{}, deiondz{}, denerda{}, denerdd{}, denerdt{}, denerdz{}, deni{};
    double dentrda{}, dentrdd{}, dentrdt{}, dentrdz{}, deradda{}, deraddd{}, deraddt{};
    double deraddz{}, detada{}, detadd{}, detadt{}, detadz{}, df_d{}, df_dt{};
    double df_t{}, df_tt{}, din{}, dpcoulda{}, dpcouldd{}, dpcouldt{}, dpcouldz{};
    double dpe{}, dpepda{}, dpepdd{}, dpepdt{}, dpepdz{}, dpgasda{}, dpgasdd{};
    double dpgasdt{}, dpgasdz{}, dpionda{}, dpiondd{}, dpiondt{}, dpiondz{}, dpradda{};
    double dpraddd{}, dpraddt{}, dpraddz{}, dpresda{}, dpresdd{}, dpresdt{}, dpresdz{};
    double dscoulda{}, dscouldd{}, dscouldt{}, dscouldz{}, dsda{}, dsdd{}, dse{};
    double dsepda{}, dsepdd{}, dsepdt{}, dsepdz{}, dsgasda{}, dsgasdd{}, dsgasdt{};
    double dsgasdz{}, dsi0d{}, dsi0md{}, dsi0mt{}, dsi0t{}, dsi1d{}, dsi1md{};
    double dsi1mt{}, dsi1t{}, dsi2d{}, dsi2md{}, dsi2mt{}, dsi2t{}, dsionda{};
    double dsiondd{}, dsiondt{}, dsiondz{}, dsp{}, dsradda{}, dsraddd{}, dsraddt{};
    double dsraddz{}, dxneda{}, dxnedd{}, dxnedt{}, dxnedz{}, dxnida{}, dxnidd{};
    double ecoul{}, eele{}, egas{}, eion{}, ener{}, entr{}, erad{};
    double etaele{}, free{}, gam1{}, gam1_gas{}, gam2{}, gam2_gas{}, gam3{};
    double gam3_gas{}, inv_lami{}, kt{}, ktinv{}, lami{}, lamida{}, lamidd{};
    double mxd{}, mxt{}, nabad{}, nabad_gas{}, pcoul{}, pele{}, pgas{};
    double pion{}, plasg{}, plasgda{}, plasgdd{}, plasgdt{}, plasgdz{}, prad{};
    double pres{}, s{}, scoul{}, sele{}, sgas{}, si0d{}, si0md{};
    double si0mt{}, si0t{}, si1d{}, si1md{}, si1mt{}, si1t{}, si2d{};
    double si2md{}, si2mt{}, si2t{}, sion{}, sound{}, sound_gas{}, srad{};
    double tempi{}, x{}, xd{}, xnefer{}, xnem{}, xni{}, xt{};
    double y{}, ye{}, ytot1{}, z{}, zz{}, zzi{};

    auto const psi0 = [](double const z) {
        return (z * z * z) * (z * (-6.0e0 * z + 15.0e0) - 10.0e0) + 1.0e0;
    };

    auto const dpsi0 = [](double const z) { return (z * z) * (z * (-30.0e0 * z + 60.0e0) - 30.0e0); };

    auto const ddpsi0 = [](double const z) { return z * (z * (-120.0e0 * z + 180.0e0) - 60.0e0); };

    auto const psi1 = [](double const z) {
        return z * ((z * z) * (z * (-3.0e0 * z + 8.0e0) - 6.0e0) + 1.0e0);
    };

    auto const dpsi1 = [](double const z) { return z * z * (z * (-15.0e0 * z + 32.0e0) - 18.0e0) + 1.0e0; };

    auto const ddpsi1 = [](double const z) { return z * (z * (-60.0e0 * z + 96.0e0) - 36.0e0); };

    auto const psi2 = [](double const z) { return 0.5e0 * z * z * (z * (z * (-z + 3.0e0) - 3.0e0) + 1.0e0); };

    auto const dpsi2 = [](double const z) {
        return 0.5e0 * z * (z * (z * (-5.0e0 * z + 12.0e0) - 9.0e0) + 2.0e0);
    };

    auto const ddpsi2 = [](double const z) {
        return 0.5e0 * (z * (z * (-20.0e0 * z + 36.0e0) - 18.0e0) + 2.0e0);
    };

    auto const h5 = [&fi](double const w0t, double const w1t, double const w2t, double const w0mt,
                          double const w1mt, double const w2mt, double const w0d, double const w1d,
                          double const w2d, double const w0md, double const w1md, double const w2md) {
        return fi[0] * w0d * w0t + fi[1] * w0md * w0t + fi[2] * w0d * w0mt + fi[3] * w0md * w0mt +
               fi[4] * w0d * w1t + fi[5] * w0md * w1t + fi[6] * w0d * w1mt + fi[7] * w0md * w1mt +
               fi[8] * w0d * w2t + fi[9] * w0md * w2t + fi[10] * w0d * w2mt + fi[11] * w0md * w2mt +
               fi[12] * w1d * w0t + fi[13] * w1md * w0t + fi[14] * w1d * w0mt + fi[15] * w1md * w0mt +
               fi[16] * w2d * w0t + fi[17] * w2md * w0t + fi[18] * w2d * w0mt + fi[19] * w2md * w0mt +
               fi[20] * w1d * w1t + fi[21] * w1md * w1t + fi[22] * w1d * w1mt + fi[23] * w1md * w1mt +
               fi[24] * w2d * w1t + fi[25] * w2md * w1t + fi[26] * w2d * w1mt + fi[27] * w2md * w1mt +
               fi[28] * w1d * w2t + fi[29] * w1md * w2t + fi[30] * w1d * w2mt + fi[31] * w1md * w2mt +
               fi[32] * w2d * w2t + fi[33] * w2md * w2t + fi[34] * w2d * w2mt + fi[35] * w2md * w2mt;
    };

    auto const xpsi0 = [](double const z) { return z * z * (2.0e0 * z - 3.0e0) + 1.0; };

    auto const xdpsi0 = [](double const z) { return z * (6.0e0 * z - 6.0e0); };

    auto const xpsi1 = [](double const z) { return z * (z * (z - 2.0e0) + 1.0e0); };

    auto const xdpsi1 = [](double const z) { return z * (3.0e0 * z - 4.0e0) + 1.0e0; };

    auto const h3 = [&fi](double const w0t, double const w1t, double const w0mt, double const w1mt,
                          double const w0d, double const w1d, double const w0md, double const w1md) {
        return fi[0] * w0d * w0t + fi[1] * w0md * w0t + fi[2] * w0d * w0mt + fi[3] * w0md * w0mt +
               fi[4] * w0d * w1t + fi[5] * w0md * w1t + fi[6] * w0d * w1mt + fi[7] * w0md * w1mt +
               fi[8] * w1d * w0t + fi[9] * w1md * w0t + fi[10] * w1d * w0mt + fi[11] * w1md * w0mt +
               fi[12] * w1d * w1t + fi[13] * w1md * w1t + fi[14] * w1d * w1mt + fi[15] * w1md * w1mt;
    };

    ytot1 = 1.0e0 / abar;
    ye = std::max(1.0e-16, ytot1 * zbar);
    deni = 1.0e0 / den;
    tempi = 1.0e0 / temp;
    kt = kerg * temp;
    ktinv = 1.0e0 / kt;

    // Planck radiation.
    prad = asoli3 * temp * temp * temp * temp;
    dpraddd = 0.0e0;
    dpraddt = 4.0e0 * prad * tempi;
    dpradda = 0.0e0;
    dpraddz = 0.0e0;
    erad = 3.0e0 * prad * deni;
    deraddd = -erad * deni;
    deraddt = 3.0e0 * dpraddt * deni;
    deradda = 0.0e0;
    deraddz = 0.0e0;
    srad = (prad * deni + erad) * tempi;
    dsraddd = (dpraddd * deni - prad * deni * deni + deraddd) * tempi;
    dsraddt = (dpraddt * deni + deraddt - srad) * tempi;
    dsradda = 0.0e0;
    dsraddz = 0.0e0;

    // Classical ideal ions and Sackur-Tetrode entropy.
    xni = avo * ytot1 * den;
    dxnidd = avo * ytot1;
    dxnida = -xni * ytot1;
    pion = xni * kt;
    dpiondd = dxnidd * kt;
    dpiondt = xni * kerg;
    dpionda = dxnida * kt;
    dpiondz = 0.0e0;
    eion = 1.5e0 * pion * deni;
    deiondd = (1.5e0 * dpiondd - eion) * deni;
    deiondt = 1.5e0 * dpiondt * deni;
    deionda = 1.5e0 * dpionda * deni;
    deiondz = 0.0e0;
    x = abar * abar * std::sqrt(abar) * deni / avo;
    s = sioncon * temp;
    z = x * s * std::sqrt(s);
    y = std::log(z);
    sion = (pion * deni + eion) * tempi + kergavo * ytot1 * y;
    dsiondd = (dpiondd * deni - pion * deni * deni + deiondd) * tempi - kergavo * deni * ytot1;
    dsiondt = (dpiondt * deni + deiondt) * tempi - (pion * deni + eion) * tempi * tempi +
              1.5e0 * kergavo * tempi * ytot1;
    x = avo * kerg / abar;
    dsionda = (dpionda * deni + deionda) * tempi + kergavo * ytot1 * ytot1 * (2.5e0 - y);
    dsiondz = 0.0e0;

    // Electron-positron gas; use rho * Ye as the table density.
    xnem = xni * zbar;
    din = ye * den;

    // Locate the cell in logarithmic coordinates.
    jat = static_cast<int>((std::log10(temp) - 3.0) * 20.0) + 1;
    jat = std::max(1, std::min(jat, static_cast<int>(temperature_points) - 1));
    iat = static_cast<int>((std::log10(din) - (-12.0)) * 20.0) + 1;
    iat = std::max(1, std::min(iat, static_cast<int>(density_points) - 1));
    fi[0] = table_->f(iat, jat);
    fi[1] = table_->f(iat + 1, jat);
    fi[2] = table_->f(iat, jat + 1);
    fi[3] = table_->f(iat + 1, jat + 1);
    fi[4] = table_->ft(iat, jat);
    fi[5] = table_->ft(iat + 1, jat);
    fi[6] = table_->ft(iat, jat + 1);
    fi[7] = table_->ft(iat + 1, jat + 1);
    fi[8] = table_->ftt(iat, jat);
    fi[9] = table_->ftt(iat + 1, jat);
    fi[10] = table_->ftt(iat, jat + 1);
    fi[11] = table_->ftt(iat + 1, jat + 1);
    fi[12] = table_->fd(iat, jat);
    fi[13] = table_->fd(iat + 1, jat);
    fi[14] = table_->fd(iat, jat + 1);
    fi[15] = table_->fd(iat + 1, jat + 1);
    fi[16] = table_->fdd(iat, jat);
    fi[17] = table_->fdd(iat + 1, jat);
    fi[18] = table_->fdd(iat, jat + 1);
    fi[19] = table_->fdd(iat + 1, jat + 1);
    fi[20] = table_->fdt(iat, jat);
    fi[21] = table_->fdt(iat + 1, jat);
    fi[22] = table_->fdt(iat, jat + 1);
    fi[23] = table_->fdt(iat + 1, jat + 1);
    fi[24] = table_->fddt(iat, jat);
    fi[25] = table_->fddt(iat + 1, jat);
    fi[26] = table_->fddt(iat, jat + 1);
    fi[27] = table_->fddt(iat + 1, jat + 1);
    fi[28] = table_->fdtt(iat, jat);
    fi[29] = table_->fdtt(iat + 1, jat);
    fi[30] = table_->fdtt(iat, jat + 1);
    fi[31] = table_->fdtt(iat + 1, jat + 1);
    fi[32] = table_->fddtt(iat, jat);
    fi[33] = table_->fddtt(iat + 1, jat);
    fi[34] = table_->fddtt(iat, jat + 1);
    fi[35] = table_->fddtt(iat + 1, jat + 1);

    // Hermite weights in physical coordinates.
    xt = std::max((temp - table_->t[jat]) * table_->dti_sav[jat], 0.0e0);
    xd = std::max((din - table_->d[iat]) * table_->ddi_sav[iat], 0.0e0);
    mxt = 1.0e0 - xt;
    mxd = 1.0e0 - xd;
    si0t = psi0(xt);
    si1t = psi1(xt) * table_->dt_sav[jat];
    si2t = psi2(xt) * table_->dt2_sav[jat];
    si0mt = psi0(mxt);
    si1mt = -psi1(mxt) * table_->dt_sav[jat];
    si2mt = psi2(mxt) * table_->dt2_sav[jat];
    si0d = psi0(xd);
    si1d = psi1(xd) * table_->dd_sav[iat];
    si2d = psi2(xd) * table_->dd2_sav[iat];
    si0md = psi0(mxd);
    si1md = -psi1(mxd) * table_->dd_sav[iat];
    si2md = psi2(mxd) * table_->dd2_sav[iat];
    dsi0t = dpsi0(xt) * table_->dti_sav[jat];
    dsi1t = dpsi1(xt);
    dsi2t = dpsi2(xt) * table_->dt_sav[jat];
    dsi0mt = -dpsi0(mxt) * table_->dti_sav[jat];
    dsi1mt = dpsi1(mxt);
    dsi2mt = -dpsi2(mxt) * table_->dt_sav[jat];
    dsi0d = dpsi0(xd) * table_->ddi_sav[iat];
    dsi1d = dpsi1(xd);
    dsi2d = dpsi2(xd) * table_->dd_sav[iat];
    dsi0md = -dpsi0(mxd) * table_->ddi_sav[iat];
    dsi1md = dpsi1(mxd);
    dsi2md = -dpsi2(mxd) * table_->dd_sav[iat];
    ddsi0t = ddpsi0(xt) * table_->dt2i_sav[jat];
    ddsi1t = ddpsi1(xt) * table_->dti_sav[jat];
    ddsi2t = ddpsi2(xt);
    ddsi0mt = ddpsi0(mxt) * table_->dt2i_sav[jat];
    ddsi1mt = -ddpsi1(mxt) * table_->dti_sav[jat];
    ddsi2mt = ddpsi2(mxt);
    free = h5(si0t, si1t, si2t, si0mt, si1mt, si2mt, si0d, si1d, si2d, si0md, si1md, si2md);
    df_d = h5(si0t, si1t, si2t, si0mt, si1mt, si2mt, dsi0d, dsi1d, dsi2d, dsi0md, dsi1md, dsi2md);
    df_t = h5(dsi0t, dsi1t, dsi2t, dsi0mt, dsi1mt, dsi2mt, si0d, si1d, si2d, si0md, si1md, si2md);
    df_tt = h5(ddsi0t, ddsi1t, ddsi2t, ddsi0mt, ddsi1mt, ddsi2mt, si0d, si1d, si2d, si0md, si1md, si2md);
    df_dt = h5(dsi0t, dsi1t, dsi2t, dsi0mt, dsi1mt, dsi2mt, dsi0d, dsi1d, dsi2d, dsi0md, dsi1md, dsi2md);
    si0t = xpsi0(xt);
    si1t = xpsi1(xt) * table_->dt_sav[jat];
    si0mt = xpsi0(mxt);
    si1mt = -xpsi1(mxt) * table_->dt_sav[jat];
    si0d = xpsi0(xd);
    si1d = xpsi1(xd) * table_->dd_sav[iat];
    si0md = xpsi0(mxd);
    si1md = -xpsi1(mxd) * table_->dd_sav[iat];
    dsi0t = xdpsi0(xt) * table_->dti_sav[jat];
    dsi1t = xdpsi1(xt);
    dsi0mt = -xdpsi0(mxt) * table_->dti_sav[jat];
    dsi1mt = xdpsi1(mxt);
    dsi0d = xdpsi0(xd) * table_->ddi_sav[iat];
    dsi1d = xdpsi1(xd);
    dsi0md = -xdpsi0(mxd) * table_->ddi_sav[iat];
    dsi1md = xdpsi1(mxd);
    fi[0] = table_->dpdf(iat, jat);
    fi[1] = table_->dpdf(iat + 1, jat);
    fi[2] = table_->dpdf(iat, jat + 1);
    fi[3] = table_->dpdf(iat + 1, jat + 1);
    fi[4] = table_->dpdft(iat, jat);
    fi[5] = table_->dpdft(iat + 1, jat);
    fi[6] = table_->dpdft(iat, jat + 1);
    fi[7] = table_->dpdft(iat + 1, jat + 1);
    fi[8] = table_->dpdfd(iat, jat);
    fi[9] = table_->dpdfd(iat + 1, jat);
    fi[10] = table_->dpdfd(iat, jat + 1);
    fi[11] = table_->dpdfd(iat + 1, jat + 1);
    fi[12] = table_->dpdfdt(iat, jat);
    fi[13] = table_->dpdfdt(iat + 1, jat);
    fi[14] = table_->dpdfdt(iat, jat + 1);
    fi[15] = table_->dpdfdt(iat + 1, jat + 1);

    // Separate compressibility table avoids cancellation in dilute pair plasmas.
    dpepdd = h3(si0t, si1t, si0mt, si1mt, si0d, si1d, si0md, si1md);
    dpepdd = std::max(ye * dpepdd, 1.0e-30);
    fi[0] = table_->ef(iat, jat);
    fi[1] = table_->ef(iat + 1, jat);
    fi[2] = table_->ef(iat, jat + 1);
    fi[3] = table_->ef(iat + 1, jat + 1);
    fi[4] = table_->eft(iat, jat);
    fi[5] = table_->eft(iat + 1, jat);
    fi[6] = table_->eft(iat, jat + 1);
    fi[7] = table_->eft(iat + 1, jat + 1);
    fi[8] = table_->efd(iat, jat);
    fi[9] = table_->efd(iat + 1, jat);
    fi[10] = table_->efd(iat, jat + 1);
    fi[11] = table_->efd(iat + 1, jat + 1);
    fi[12] = table_->efdt(iat, jat);
    fi[13] = table_->efdt(iat + 1, jat);
    fi[14] = table_->efdt(iat, jat + 1);
    fi[15] = table_->efdt(iat + 1, jat + 1);

    // Normalized kinetic electron chemical potential.
    etaele = h3(si0t, si1t, si0mt, si1mt, si0d, si1d, si0md, si1md);
    x = h3(si0t, si1t, si0mt, si1mt, dsi0d, dsi1d, dsi0md, dsi1md);
    detadd = ye * x;
    detadt = h3(dsi0t, dsi1t, dsi0mt, dsi1mt, si0d, si1d, si0md, si1md);
    detada = -x * din * ytot1;
    detadz = x * den * ytot1;
    fi[0] = table_->xf(iat, jat);
    fi[1] = table_->xf(iat + 1, jat);
    fi[2] = table_->xf(iat, jat + 1);
    fi[3] = table_->xf(iat + 1, jat + 1);
    fi[4] = table_->xft(iat, jat);
    fi[5] = table_->xft(iat + 1, jat);
    fi[6] = table_->xft(iat, jat + 1);
    fi[7] = table_->xft(iat + 1, jat + 1);
    fi[8] = table_->xfd(iat, jat);
    fi[9] = table_->xfd(iat + 1, jat);
    fi[10] = table_->xfd(iat, jat + 1);
    fi[11] = table_->xfd(iat + 1, jat + 1);
    fi[12] = table_->xfdt(iat, jat);
    fi[13] = table_->xfdt(iat + 1, jat);
    fi[14] = table_->xfdt(iat, jat + 1);
    fi[15] = table_->xfdt(iat + 1, jat + 1);

    // Total electron plus positron number density.
    xnefer = h3(si0t, si1t, si0mt, si1mt, si0d, si1d, si0md, si1md);
    x = h3(si0t, si1t, si0mt, si1mt, dsi0d, dsi1d, dsi0md, dsi1md);
    x = std::max(x, 1.0e-30);
    dxnedd = ye * x;
    dxnedt = h3(dsi0t, dsi1t, dsi0mt, dsi1mt, si0d, si1d, si0md, si1md);
    dxneda = -x * din * ytot1;
    dxnedz = x * den * ytot1;
    x = din * din;
    pele = x * df_d;
    dpepdt = x * df_dt;
    s = dpepdd / ye - 2.0e0 * din * df_d;
    dpepda = -ytot1 * (2.0e0 * pele + s * din);
    dpepdz = den * ytot1 * (2.0e0 * din * df_d + s);
    x = ye * ye;
    sele = -df_t * ye;
    dsepdt = -df_tt * ye;
    dsepdd = -df_dt * x;
    dsepda = ytot1 * (ye * df_dt * din - sele);
    dsepdz = -ytot1 * (ye * df_dt * den + df_t);
    eele = ye * free + temp * sele;
    deepdt = temp * dsepdt;
    deepdd = x * df_d + temp * dsepdd;
    deepda = -ye * ytot1 * (free + df_d * din) + temp * dsepda;
    deepdz = ytot1 * (free + ye * df_d * den) + temp * dsepdz;
    z = forth * pi;
    s = z * xni;
    dsdd = z * dxnidd;
    dsda = z * dxnida;

    // Yakovlev-Shalybkov uniform-background Coulomb correction.
    lami = 1.0e0 / std::pow(s, third);
    inv_lami = 1.0e0 / lami;
    z = -third * lami;
    lamidd = z * dsdd / s;
    lamida = z * dsda / s;
    plasg = zbar * zbar * esqu * ktinv * inv_lami;
    if (!positive_finite(plasg)) {
        throw std::overflow_error("Unrepresentable Coulomb coupling for this composition");
    }
    z = -plasg * inv_lami;
    plasgdd = z * lamidd;
    plasgda = z * lamida;
    plasgdt = -plasg * ktinv * kerg;
    plasgdz = 2.0e0 * plasg / zbar;
    if (plasg >= 1.0) {
        x = std::pow(plasg, 0.25);
        y = avo * ytot1 * kerg;
        ecoul = y * temp * (a1 * plasg + b1 * x + c1 / x + d1);
        pcoul = third * den * ecoul;
        scoul = -y * (3.0e0 * b1 * x - 5.0e0 * c1 / x + d1 * (std::log(plasg) - 1.0e0) - e1);
        y = avo * ytot1 * kt * (a1 + 0.25e0 / plasg * (b1 * x - c1 / x));
        decouldd = y * plasgdd;
        decouldt = y * plasgdt + ecoul / temp;
        decoulda = y * plasgda - ecoul / abar;
        decouldz = y * plasgdz;
        y = third * den;
        dpcouldd = third * ecoul + y * decouldd;
        dpcouldt = y * decouldt;
        dpcoulda = y * decoulda;
        dpcouldz = y * decouldz;
        y = -avo * kerg / (abar * plasg) * (0.75e0 * b1 * x + 1.25e0 * c1 / x + d1);
        dscouldd = y * plasgdd;
        dscouldt = y * plasgdt;
        dscoulda = y * plasgda - scoul / abar;
        dscouldz = y * plasgdz;
    } else {
        x = plasg * std::sqrt(plasg);
        y = std::pow(plasg, b2);
        z = c2 * x - third * a2 * y;
        pcoul = -pion * z;
        ecoul = 3.0e0 * pcoul / den;
        scoul = -avo / abar * kerg * (c2 * x - a2 * (b2 - 1.0e0) / b2 * y);
        s = 1.5e0 * c2 * x / plasg - third * a2 * b2 * y / plasg;
        dpcouldd = -dpiondd * z - pion * s * plasgdd;
        dpcouldt = -dpiondt * z - pion * s * plasgdt;
        dpcoulda = -dpionda * z - pion * s * plasgda;
        dpcouldz = -dpiondz * z - pion * s * plasgdz;
        s = 3.0e0 / den;
        decouldd = s * dpcouldd - ecoul / den;
        decouldt = s * dpcouldt;
        decoulda = s * dpcoulda;
        decouldz = s * dpcouldz;
        s = -avo * kerg / (abar * plasg) * (1.5e0 * c2 * x - a2 * (b2 - 1.0e0) * y);
        dscouldd = s * plasgdd;
        dscouldt = s * plasgdt;
        dscoulda = s * plasgda - scoul / abar;
        dscouldz = s * plasgdz;
    }
    x = prad + pion + pele + pcoul;
    y = erad + eion + eele + ecoul;
    z = srad + sion + sele + scoul;
    result.coulomb_suppressed = options.coulomb_corrections && (x <= 0.0 || y <= 0.0);
    if (!options.coulomb_corrections || x <= 0.0 || y <= 0.0) {
        pcoul = 0.0e0;
        dpcouldd = 0.0e0;
        dpcouldt = 0.0e0;
        dpcoulda = 0.0e0;
        dpcouldz = 0.0e0;
        ecoul = 0.0e0;
        decouldd = 0.0e0;
        decouldt = 0.0e0;
        decoulda = 0.0e0;
        decouldz = 0.0e0;
        scoul = 0.0e0;
        dscouldd = 0.0e0;
        dscouldt = 0.0e0;
        dscoulda = 0.0e0;
        dscouldz = 0.0e0;
    }

    // Sum gas components, then add radiation.
    pgas = pion + pele + pcoul;
    egas = eion + eele + ecoul;
    sgas = sion + sele + scoul;
    dpgasdd = dpiondd + dpepdd + dpcouldd;
    dpgasdt = dpiondt + dpepdt + dpcouldt;
    dpgasda = dpionda + dpepda + dpcoulda;
    dpgasdz = dpiondz + dpepdz + dpcouldz;
    degasdd = deiondd + deepdd + decouldd;
    degasdt = deiondt + deepdt + decouldt;
    degasda = deionda + deepda + decoulda;
    degasdz = deiondz + deepdz + decouldz;
    dsgasdd = dsiondd + dsepdd + dscouldd;
    dsgasdt = dsiondt + dsepdt + dscouldt;
    dsgasda = dsionda + dsepda + dscoulda;
    dsgasdz = dsiondz + dsepdz + dscouldz;
    pres = prad + pgas;
    ener = erad + egas;
    entr = srad + sgas;
    dpresdd = dpraddd + dpgasdd;
    dpresdt = dpraddt + dpgasdt;
    dpresda = dpradda + dpgasda;
    dpresdz = dpraddz + dpgasdz;
    denerdd = deraddd + degasdd;
    denerdt = deraddt + degasdt;
    denerda = deradda + degasda;
    denerdz = deraddz + degasdz;
    dentrdd = dsraddd + dsgasdd;
    dentrdt = dsraddt + dsgasdt;
    dentrda = dsradda + dsgasda;
    dentrdz = dsraddz + dsgasdz;
    zz = pgas * deni;
    zzi = den / pgas;
    chit_gas = temp / pgas * dpgasdt;
    chid_gas = dpgasdd * zzi;
    cv_gas = degasdt;
    x = zz * chit_gas / (temp * cv_gas);
    gam3_gas = x + 1.0e0;
    gam1_gas = chit_gas * x + chid_gas;
    nabad_gas = x / gam1_gas;
    gam2_gas = 1.0e0 / (1.0e0 - nabad_gas);
    cp_gas = cv_gas * gam1_gas / chid_gas;
    z = 1.0e0 + (egas + light2) * zzi;
    sound_gas = clight * std::sqrt(gam1_gas / z);
    zz = pres * deni;
    zzi = den / pres;
    chit = temp / pres * dpresdt;
    chid = dpresdd * zzi;
    cv = denerdt;
    x = zz * chit / (temp * cv);
    gam3 = x + 1.0e0;
    gam1 = chit * x + chid;
    nabad = x / gam1;
    gam2 = 1.0e0 / (1.0e0 - nabad);
    cp = cv * gam1 / chid;
    z = 1.0e0 + (ener + light2) * zzi;
    sound = clight * std::sqrt(gam1 / z);
    x = den * den;

    // Dimensionless Maxwell consistency residuals.
    dse = temp * dentrdt / denerdt - 1.0e0;
    dpe = (denerdd * x + temp * dpresdt) / pres - 1.0e0;
    dsp = -dentrdd * x / dpresdt - 1.0e0;

    result.total.pressure = {pres, dpresdt, dpresdd, dpresda, dpresdz};
    result.total.energy = {ener, denerdt, denerdd, denerda, denerdz};
    result.total.entropy = {entr, dentrdt, dentrdd, dentrda, dentrdz};
    result.gas.pressure = {pgas, dpgasdt, dpgasdd, dpgasda, dpgasdz};
    result.gas.energy = {egas, degasdt, degasdd, degasda, degasdz};
    result.gas.entropy = {sgas, dsgasdt, dsgasdd, dsgasda, dsgasdz};
    result.radiation.pressure = {prad, dpraddt, dpraddd, dpradda, dpraddz};
    result.radiation.energy = {erad, deraddt, deraddd, deradda, deraddz};
    result.radiation.entropy = {srad, dsraddt, dsraddd, dsradda, dsraddz};
    result.ions.pressure = {pion, dpiondt, dpiondd, dpionda, dpiondz};
    result.ions.energy = {eion, deiondt, deiondd, deionda, deiondz};
    result.ions.entropy = {sion, dsiondt, dsiondd, dsionda, dsiondz};
    result.electrons_positrons.pressure = {pele, dpepdt, dpepdd, dpepda, dpepdz};
    result.electrons_positrons.energy = {eele, deepdt, deepdd, deepda, deepdz};
    result.electrons_positrons.entropy = {sele, dsepdt, dsepdd, dsepda, dsepdz};
    result.coulomb.pressure = {pcoul, dpcouldt, dpcouldd, dpcoulda, dpcouldz};
    result.coulomb.energy = {ecoul, decouldt, decouldd, decoulda, decouldz};
    result.coulomb.entropy = {scoul, dscouldt, dscouldd, dscoulda, dscouldz};
    result.response = {cv, cp, gam1, gam2, gam3, nabad, sound, chit, chid};
    result.gas_response = {cv_gas,    cp_gas,    gam1_gas, gam2_gas, gam3_gas,
                           nabad_gas, sound_gas, chit_gas, chid_gas};
    result.electron_chemical_potential = {etaele, detadt, detadd, detada, detadz};
    result.electron_positron_number_density = {xnefer, dxnedt, dxnedd, dxneda, dxnedz};
    result.ion_number_density = xni;
    result.net_electron_number_density = xnem;
    result.plasma_coupling = plasg;
    result.consistency = {dse, dpe, dsp};
    result.response.adiabatic_pressure_derivative = gam1 * pres * deni;
    result.response.newtonian_sound_speed = std::sqrt(result.response.adiabatic_pressure_derivative);
    result.gas_response.adiabatic_pressure_derivative = gam1_gas * pgas * deni;
    result.gas_response.newtonian_sound_speed = std::sqrt(result.gas_response.adiabatic_pressure_derivative);
    return result;
}

} // namespace helmholtz
