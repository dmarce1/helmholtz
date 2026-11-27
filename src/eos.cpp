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
#include <helmholtz/device.hpp>
#include "embedded_table.hpp"

namespace helmholtz {
namespace {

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
    Result result{};
    switch (helmholtz::evaluate(tableView(), input, result, options)) {
    case Status::success:
        return result;
    case Status::invalid_input:
        throw std::invalid_argument("T, rho, Abar, and Zbar must be finite and positive");
    case Status::out_of_range:
        throw std::out_of_range("State outside Helmholtz table: T in [1e3,1e13], rho*Ye in [1e-12,1e15]");
    case Status::overflow:
        throw std::overflow_error("Unrepresentable Coulomb coupling for this composition");
    default:
        throw std::runtime_error("Helmholtz evaluation failed");
    }
}

TableView Eos::tableView() const {
    return {
        {table_->f.values.data()},      {table_->fd.values.data()},
        {table_->ft.values.data()},     {table_->fdd.values.data()},
        {table_->ftt.values.data()},    {table_->fdt.values.data()},
        {table_->fddt.values.data()},   {table_->fdtt.values.data()},
        {table_->fddtt.values.data()},  {table_->dpdf.values.data()},
        {table_->dpdfd.values.data()},  {table_->dpdft.values.data()},
        {table_->dpdfdt.values.data()}, {table_->ef.values.data()},
        {table_->efd.values.data()},    {table_->eft.values.data()},
        {table_->efdt.values.data()},   {table_->xf.values.data()},
        {table_->xfd.values.data()},    {table_->xft.values.data()},
        {table_->xfdt.values.data()},   table_->d.data(),
        table_->dd_sav.data(),          table_->dd2_sav.data(),
        table_->ddi_sav.data(),         table_->t.data(),
        table_->dt_sav.data(),          table_->dt2_sav.data(),
        table_->dti_sav.data(),         table_->dt2i_sav.data(),
    };
}

} // namespace helmholtz
