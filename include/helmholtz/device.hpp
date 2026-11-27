// Host/device arithmetic shared with the C++23 Eos interface. Constants and
// interpolation order follow Timmes; see THIRD_PARTY_NOTICES.md.
#pragma once

#include <cmath>
#include <limits>

#include <helmholtz/types.hpp>

namespace helmholtz {
namespace detail {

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

template <typename T> HELMHOLTZ_HD inline T minimum(T a, T b) { return b < a ? b : a; }
template <typename T> HELMHOLTZ_HD inline T maximum(T a, T b) { return a < b ? b : a; }
HELMHOLTZ_HD inline bool positive_finite(double x) { return std::isfinite(x) && x > 0.0; }

} // namespace detail

HELMHOLTZ_HD HELMHOLTZ_DEVICE_NOINLINE inline Status evaluate(TableView const &table, Input const &input,
                                                              Result &result, Options options = {}) {
    using namespace detail;
    if (!table.f.values || !table.fd.values || !table.ft.values || !table.fdd.values || !table.ftt.values ||
        !table.fdt.values || !table.fddt.values || !table.fdtt.values || !table.fddtt.values ||
        !table.dpdf.values || !table.dpdfd.values || !table.dpdft.values || !table.dpdfdt.values ||
        !table.ef.values || !table.efd.values || !table.eft.values || !table.efdt.values ||
        !table.xf.values || !table.xfd.values || !table.xft.values || !table.xfdt.values || !table.d ||
        !table.dd_sav || !table.dd2_sav || !table.ddi_sav || !table.t || !table.dt_sav || !table.dt2_sav ||
        !table.dti_sav || !table.dt2i_sav) {
        return Status::invalid_input;
    }
    double const temp = input.temperature;
    double const den = input.density;
    double const abar = input.abar;
    double const zbar = input.zbar;
    if (!detail::positive_finite(temp) || !detail::positive_finite(den) || !detail::positive_finite(abar) ||
        !detail::positive_finite(zbar)) {
        return Status::invalid_input;
    }
    double const table_density = detail::maximum(1.0e-16, (1.0 / abar) * zbar) * den;
    if (!std::isfinite(table_density) || temp < minimum_temperature || temp > maximum_temperature ||
        table_density < minimum_electron_density || table_density > maximum_electron_density) {
        return Status::out_of_range;
    }
    result = {};
    int iat{}, jat{};
    double fi[36]{};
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
    ye = detail::maximum(1.0e-16, ytot1 * zbar);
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
    jat = detail::maximum(1, detail::minimum(jat, static_cast<int>(temperature_points) - 1));
    iat = static_cast<int>((std::log10(din) - (-12.0)) * 20.0) + 1;
    iat = detail::maximum(1, detail::minimum(iat, static_cast<int>(density_points) - 1));
    fi[0] = table.f(iat, jat);
    fi[1] = table.f(iat + 1, jat);
    fi[2] = table.f(iat, jat + 1);
    fi[3] = table.f(iat + 1, jat + 1);
    fi[4] = table.ft(iat, jat);
    fi[5] = table.ft(iat + 1, jat);
    fi[6] = table.ft(iat, jat + 1);
    fi[7] = table.ft(iat + 1, jat + 1);
    fi[8] = table.ftt(iat, jat);
    fi[9] = table.ftt(iat + 1, jat);
    fi[10] = table.ftt(iat, jat + 1);
    fi[11] = table.ftt(iat + 1, jat + 1);
    fi[12] = table.fd(iat, jat);
    fi[13] = table.fd(iat + 1, jat);
    fi[14] = table.fd(iat, jat + 1);
    fi[15] = table.fd(iat + 1, jat + 1);
    fi[16] = table.fdd(iat, jat);
    fi[17] = table.fdd(iat + 1, jat);
    fi[18] = table.fdd(iat, jat + 1);
    fi[19] = table.fdd(iat + 1, jat + 1);
    fi[20] = table.fdt(iat, jat);
    fi[21] = table.fdt(iat + 1, jat);
    fi[22] = table.fdt(iat, jat + 1);
    fi[23] = table.fdt(iat + 1, jat + 1);
    fi[24] = table.fddt(iat, jat);
    fi[25] = table.fddt(iat + 1, jat);
    fi[26] = table.fddt(iat, jat + 1);
    fi[27] = table.fddt(iat + 1, jat + 1);
    fi[28] = table.fdtt(iat, jat);
    fi[29] = table.fdtt(iat + 1, jat);
    fi[30] = table.fdtt(iat, jat + 1);
    fi[31] = table.fdtt(iat + 1, jat + 1);
    fi[32] = table.fddtt(iat, jat);
    fi[33] = table.fddtt(iat + 1, jat);
    fi[34] = table.fddtt(iat, jat + 1);
    fi[35] = table.fddtt(iat + 1, jat + 1);

    // Hermite weights in physical coordinates.
    xt = detail::maximum((temp - table.t[jat]) * table.dti_sav[jat], 0.0e0);
    xd = detail::maximum((din - table.d[iat]) * table.ddi_sav[iat], 0.0e0);
    mxt = 1.0e0 - xt;
    mxd = 1.0e0 - xd;
    si0t = psi0(xt);
    si1t = psi1(xt) * table.dt_sav[jat];
    si2t = psi2(xt) * table.dt2_sav[jat];
    si0mt = psi0(mxt);
    si1mt = -psi1(mxt) * table.dt_sav[jat];
    si2mt = psi2(mxt) * table.dt2_sav[jat];
    si0d = psi0(xd);
    si1d = psi1(xd) * table.dd_sav[iat];
    si2d = psi2(xd) * table.dd2_sav[iat];
    si0md = psi0(mxd);
    si1md = -psi1(mxd) * table.dd_sav[iat];
    si2md = psi2(mxd) * table.dd2_sav[iat];
    dsi0t = dpsi0(xt) * table.dti_sav[jat];
    dsi1t = dpsi1(xt);
    dsi2t = dpsi2(xt) * table.dt_sav[jat];
    dsi0mt = -dpsi0(mxt) * table.dti_sav[jat];
    dsi1mt = dpsi1(mxt);
    dsi2mt = -dpsi2(mxt) * table.dt_sav[jat];
    dsi0d = dpsi0(xd) * table.ddi_sav[iat];
    dsi1d = dpsi1(xd);
    dsi2d = dpsi2(xd) * table.dd_sav[iat];
    dsi0md = -dpsi0(mxd) * table.ddi_sav[iat];
    dsi1md = dpsi1(mxd);
    dsi2md = -dpsi2(mxd) * table.dd_sav[iat];
    ddsi0t = ddpsi0(xt) * table.dt2i_sav[jat];
    ddsi1t = ddpsi1(xt) * table.dti_sav[jat];
    ddsi2t = ddpsi2(xt);
    ddsi0mt = ddpsi0(mxt) * table.dt2i_sav[jat];
    ddsi1mt = -ddpsi1(mxt) * table.dti_sav[jat];
    ddsi2mt = ddpsi2(mxt);
    free = h5(si0t, si1t, si2t, si0mt, si1mt, si2mt, si0d, si1d, si2d, si0md, si1md, si2md);
    df_d = h5(si0t, si1t, si2t, si0mt, si1mt, si2mt, dsi0d, dsi1d, dsi2d, dsi0md, dsi1md, dsi2md);
    df_t = h5(dsi0t, dsi1t, dsi2t, dsi0mt, dsi1mt, dsi2mt, si0d, si1d, si2d, si0md, si1md, si2md);
    df_tt = h5(ddsi0t, ddsi1t, ddsi2t, ddsi0mt, ddsi1mt, ddsi2mt, si0d, si1d, si2d, si0md, si1md, si2md);
    df_dt = h5(dsi0t, dsi1t, dsi2t, dsi0mt, dsi1mt, dsi2mt, dsi0d, dsi1d, dsi2d, dsi0md, dsi1md, dsi2md);
    si0t = xpsi0(xt);
    si1t = xpsi1(xt) * table.dt_sav[jat];
    si0mt = xpsi0(mxt);
    si1mt = -xpsi1(mxt) * table.dt_sav[jat];
    si0d = xpsi0(xd);
    si1d = xpsi1(xd) * table.dd_sav[iat];
    si0md = xpsi0(mxd);
    si1md = -xpsi1(mxd) * table.dd_sav[iat];
    dsi0t = xdpsi0(xt) * table.dti_sav[jat];
    dsi1t = xdpsi1(xt);
    dsi0mt = -xdpsi0(mxt) * table.dti_sav[jat];
    dsi1mt = xdpsi1(mxt);
    dsi0d = xdpsi0(xd) * table.ddi_sav[iat];
    dsi1d = xdpsi1(xd);
    dsi0md = -xdpsi0(mxd) * table.ddi_sav[iat];
    dsi1md = xdpsi1(mxd);
    fi[0] = table.dpdf(iat, jat);
    fi[1] = table.dpdf(iat + 1, jat);
    fi[2] = table.dpdf(iat, jat + 1);
    fi[3] = table.dpdf(iat + 1, jat + 1);
    fi[4] = table.dpdft(iat, jat);
    fi[5] = table.dpdft(iat + 1, jat);
    fi[6] = table.dpdft(iat, jat + 1);
    fi[7] = table.dpdft(iat + 1, jat + 1);
    fi[8] = table.dpdfd(iat, jat);
    fi[9] = table.dpdfd(iat + 1, jat);
    fi[10] = table.dpdfd(iat, jat + 1);
    fi[11] = table.dpdfd(iat + 1, jat + 1);
    fi[12] = table.dpdfdt(iat, jat);
    fi[13] = table.dpdfdt(iat + 1, jat);
    fi[14] = table.dpdfdt(iat, jat + 1);
    fi[15] = table.dpdfdt(iat + 1, jat + 1);

    // Separate compressibility table avoids cancellation in dilute pair plasmas.
    dpepdd = h3(si0t, si1t, si0mt, si1mt, si0d, si1d, si0md, si1md);
    dpepdd = detail::maximum(ye * dpepdd, 1.0e-30);
    fi[0] = table.ef(iat, jat);
    fi[1] = table.ef(iat + 1, jat);
    fi[2] = table.ef(iat, jat + 1);
    fi[3] = table.ef(iat + 1, jat + 1);
    fi[4] = table.eft(iat, jat);
    fi[5] = table.eft(iat + 1, jat);
    fi[6] = table.eft(iat, jat + 1);
    fi[7] = table.eft(iat + 1, jat + 1);
    fi[8] = table.efd(iat, jat);
    fi[9] = table.efd(iat + 1, jat);
    fi[10] = table.efd(iat, jat + 1);
    fi[11] = table.efd(iat + 1, jat + 1);
    fi[12] = table.efdt(iat, jat);
    fi[13] = table.efdt(iat + 1, jat);
    fi[14] = table.efdt(iat, jat + 1);
    fi[15] = table.efdt(iat + 1, jat + 1);

    // Normalized kinetic electron chemical potential.
    etaele = h3(si0t, si1t, si0mt, si1mt, si0d, si1d, si0md, si1md);
    x = h3(si0t, si1t, si0mt, si1mt, dsi0d, dsi1d, dsi0md, dsi1md);
    detadd = ye * x;
    detadt = h3(dsi0t, dsi1t, dsi0mt, dsi1mt, si0d, si1d, si0md, si1md);
    detada = -x * din * ytot1;
    detadz = x * den * ytot1;
    fi[0] = table.xf(iat, jat);
    fi[1] = table.xf(iat + 1, jat);
    fi[2] = table.xf(iat, jat + 1);
    fi[3] = table.xf(iat + 1, jat + 1);
    fi[4] = table.xft(iat, jat);
    fi[5] = table.xft(iat + 1, jat);
    fi[6] = table.xft(iat, jat + 1);
    fi[7] = table.xft(iat + 1, jat + 1);
    fi[8] = table.xfd(iat, jat);
    fi[9] = table.xfd(iat + 1, jat);
    fi[10] = table.xfd(iat, jat + 1);
    fi[11] = table.xfd(iat + 1, jat + 1);
    fi[12] = table.xfdt(iat, jat);
    fi[13] = table.xfdt(iat + 1, jat);
    fi[14] = table.xfdt(iat, jat + 1);
    fi[15] = table.xfdt(iat + 1, jat + 1);

    // Total electron plus positron number density.
    xnefer = h3(si0t, si1t, si0mt, si1mt, si0d, si1d, si0md, si1md);
    x = h3(si0t, si1t, si0mt, si1mt, dsi0d, dsi1d, dsi0md, dsi1md);
    x = detail::maximum(x, 1.0e-30);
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
    if (!detail::positive_finite(plasg)) {
        return Status::overflow;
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
    return Status::success;
}

// Derived material admissibility: P>0, e>0, c_v=(∂e/∂T)_ρ>0 and
// a²=(∂P/∂ρ)_s>0. Gas is checked independently of the upstream total-EOS
// Coulomb fallback; a positive total state need not have a positive gas state.
// Symbol directory: P → pressure; e → specific energy; c_v → heat capacity;
// a → Newtonian acoustic speed; ρ → density; s → specific entropy.
HELMHOLTZ_HD inline Status validate(Result const &result, Component component) {
    auto const &state = component == Component::gas ? result.gas : result.total;
    auto const &response = component == Component::gas ? result.gas_response : result.response;
    return detail::positive_finite(state.pressure.value) && detail::positive_finite(state.energy.value) &&
                   detail::positive_finite(response.cv) &&
                   detail::positive_finite(response.adiabatic_pressure_derivative) &&
                   std::isfinite(state.entropy.value) && std::isfinite(state.pressure.d_temperature) &&
                   std::isfinite(state.pressure.d_density) && std::isfinite(state.energy.d_density) &&
                   std::isfinite(state.entropy.d_temperature) && std::isfinite(state.entropy.d_density)
               ? Status::success
               : Status::invalid_state;
}

namespace detail {

HELMHOLTZ_HD inline Quantity const &quantity(Thermodynamics const &state, Variable variable) {
    if (variable == Variable::pressure) {
        return state.pressure;
    }
    return variable == Variable::energy ? state.energy : state.entropy;
}

struct InversePoint {
    double temperature{};
    double value{};
    double derivative{};
    double scale{};
    double roundoff{};
    int branch{};
};

HELMHOLTZ_HD inline double midpoint(double lower, double upper) {
    double const geometric = std::sqrt(lower * upper);
    return geometric > lower && geometric < upper ? geometric : lower + (upper - lower) * 0.5;
}

class TemperatureSolver {
  public:
    HELMHOLTZ_HD TemperatureSolver(TableView const &table, double density, double target,
                                   Composition const &composition, Variable variable, Component component,
                                   Options options)
        : table_(table), density_(density), target_(target), composition_(composition), variable_(variable),
          component_(component), options_(options) {}

    HELMHOLTZ_HD Status solve(double guess, double &output) {
        if (!std::isfinite(target_) || !std::isfinite(guess) || guess < 0.0) {
            return Status::invalid_input;
        }
        if (variable_ != Variable::entropy && target_ <= 0.0) {
            return Status::out_of_range;
        }
        auto const lower = sample(minimum_temperature);
        if (status_ != Status::success) {
            return status_;
        }
        auto const upper = sample(maximum_temperature);
        if (status_ != Status::success) {
            return status_;
        }
        if (lower.value == target_) {
            output = lower.temperature;
            return Status::success;
        }
        if (upper.value == target_) {
            output = upper.temperature;
            return Status::success;
        }
        double const initial =
            maximum(lower.temperature,
                    minimum(upper.temperature,
                            guess == 0.0 ? midpoint(lower.temperature, upper.temperature) : guess));
        auto const start = sample(initial);
        if (status_ != Status::success) {
            return status_;
        }
        if (converged(start)) {
            output = initial;
            return Status::success;
        }
        if (bracket(lower, upper, start, output)) {
            return Status::success;
        }
        if (status_ != Status::success) {
            return status_;
        }
        // Preserve the host solver's cell search and Coulomb branch splitting.
        // An endpoint bracket alone misses interior roots and jump gaps.
        auto left = lower;
        for (size_t j = 1; j < temperature_points; ++j) {
            auto const right = j + 1 == temperature_points
                                   ? upper
                                   : sample(std::pow(10.0, 3.0 + static_cast<double>(j) * 0.05));
            if (status_ != Status::success) {
                return status_;
            }
            if (interval(left, right, initial, output)) {
                return Status::success;
            }
            if (status_ != Status::success) {
                return status_;
            }
            left = right;
        }
        return target_ < minimum_value_ || target_ > maximum_value_ ? Status::out_of_range
                                                                    : Status::no_convergence;
    }

  private:
    HELMHOLTZ_HD InversePoint sample(double temperature) {
        Result result{};
        status_ =
            evaluate(table_, {temperature, density_, composition_.abar, composition_.zbar}, result, options_);
        if (status_ != Status::success) {
            return {};
        }
        auto const &state = component_ == Component::gas ? result.gas : result.total;
        auto const &q = quantity(state, variable_);
        if (!std::isfinite(q.value)) {
            status_ = Status::invalid_state;
            return {};
        }
        minimum_value_ = minimum(minimum_value_, q.value);
        maximum_value_ = maximum(maximum_value_, q.value);
        double scale = maximum(std::abs(q.value), std::abs(target_));
        scale = maximum(scale, std::abs(quantity(result.ions, variable_).value));
        scale = maximum(scale, std::abs(quantity(result.electrons_positrons, variable_).value));
        scale = maximum(scale, std::abs(quantity(result.coulomb, variable_).value));
        if (component_ == Component::total) {
            scale = maximum(scale, std::abs(quantity(result.radiation, variable_).value));
        }
        // F differentiations subtract large terms in cold degenerate states.
        // Preserve the established interpolation roundoff floor for s and e.
        int const cell = maximum(0, minimum(static_cast<int>(temperature_points) - 2,
                                            static_cast<int>((std::log10(temperature) - 3.0) * 20.0)));
        double const cell_width = std::pow(10.0, 3.0 + (cell + 1) * 0.05) - std::pow(10.0, 3.0 + cell * 0.05);
        double const free_energy_scale = std::abs(result.electrons_positrons.energy.value) +
                                         temperature * std::abs(result.electrons_positrons.entropy.value);
        double const entropy_noise =
            32.0 * std::numeric_limits<double>::epsilon() * (free_energy_scale / cell_width);
        double noise = variable_ == Variable::entropy ? entropy_noise : temperature * entropy_noise;
        if (variable_ == Variable::pressure) {
            noise = 0.0;
        }
        double const roundoff = maximum(8.0 * std::numeric_limits<double>::epsilon() * scale, noise);
        if (!std::isfinite(roundoff)) {
            status_ = Status::invalid_state;
            return {};
        }
        int const branch = !options_.coulomb_corrections || result.coulomb_suppressed
                               ? 0
                               : (result.plasma_coupling >= 1.0 ? 1 : 2);
        return {temperature, q.value, q.d_temperature, scale, roundoff, branch};
    }

    HELMHOLTZ_HD bool converged(InversePoint const &point) const {
        double const residual = std::abs(point.value - target_);
        return residual == 0.0 || residual <= point.roundoff ||
               (std::isfinite(point.derivative) && point.derivative > 0.0 &&
                residual <= 1.0e-12 * point.scale &&
                residual / point.derivative <= 1.0e-10 * point.temperature);
    }

    HELMHOLTZ_HD bool bracket(InversePoint lower, InversePoint upper, InversePoint current, double &output) {
        if (converged(lower)) {
            output = lower.temperature;
            return true;
        }
        if (converged(upper)) {
            output = upper.temperature;
            return true;
        }
        if ((lower.value < target_) == (upper.value < target_)) {
            return false;
        }
        if (current.temperature <= lower.temperature || current.temperature >= upper.temperature) {
            current = sample(midpoint(lower.temperature, upper.temperature));
        }
        for (size_t iteration = 0; iteration < 128; ++iteration) {
            if (status_ != Status::success) {
                return false;
            }
            if (converged(current)) {
                output = current.temperature;
                return true;
            }
            if ((current.value < target_) == (lower.value < target_)) {
                lower = current;
            } else {
                upper = current;
            }
            double next = midpoint(lower.temperature, upper.temperature);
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
        return false;
    }

    HELMHOLTZ_HD bool interval(InversePoint lower, InversePoint const &upper, double initial,
                               double &output) {
        while (lower.branch != upper.branch) {
            auto left = lower;
            auto right = upper;
            while (std::nextafter(left.temperature, right.temperature) < right.temperature) {
                double const middle = midpoint(left.temperature, right.temperature);
                if (middle <= left.temperature || middle >= right.temperature) {
                    break;
                }
                auto const point = sample(middle);
                if (status_ != Status::success) {
                    return false;
                }
                if (converged(point)) {
                    output = point.temperature;
                    return true;
                }
                if (point.branch == left.branch) {
                    left = point;
                } else {
                    right = point;
                }
            }
            auto const start =
                initial > lower.temperature && initial < left.temperature ? sample(initial) : lower;
            if (status_ != Status::success) {
                return false;
            }
            if (bracket(lower, left, start, output)) {
                return true;
            }
            if (status_ != Status::success) {
                return false;
            }
            lower = right;
        }
        auto const start =
            initial > lower.temperature && initial < upper.temperature ? sample(initial) : lower;
        return status_ == Status::success && bracket(lower, upper, start, output);
    }

    TableView const &table_;
    double density_;
    double target_;
    Composition composition_;
    Variable variable_;
    Component component_;
    Options options_;
    Status status_ = Status::success;
    double minimum_value_ = std::numeric_limits<double>::infinity();
    double maximum_value_ = -std::numeric_limits<double>::infinity();
};

} // namespace detail

// Invert P, specific e, or specific s at fixed density and composition. A zero
// guess selects the geometric table midpoint; positive guesses are clamped to
// the table. The output is changed only on success. Entropy may have either sign.
// No extrapolation: unresolved Coulomb discontinuity gaps report no_convergence.
// Call validate on the recovered component before using it for hydrodynamics.
HELMHOLTZ_HD HELMHOLTZ_DEVICE_NOINLINE inline Status
temperature(TableView const &table, double density, double target, Composition const &composition,
            Variable variable, Component component, double &output_temperature, Options options = {},
            double guess = 0.0) {
    double recovered{};
    auto const status =
        detail::TemperatureSolver(table, density, target, composition, variable, component, options)
            .solve(guess, recovered);
    if (status == Status::success) {
        output_temperature = recovered;
    }
    return status;
}

} // namespace helmholtz
