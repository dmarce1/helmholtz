#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <locale>

#include "embedded_table.hpp"

int main(int argc, char **argv) {
    if (argc != 2) {
        return 2;
    }
    using namespace helmholtz::detail;
    std::array<double const *, 21> const fields{f,    fd,    ft,   fdd,   ftt,   fdt,    fddt,
                                                fdtt, fddtt, dpdf, dpdfd, dpdft, dpdfdt, ef,
                                                efd,  eft,   efdt, xf,    xfd,   xft,    xfdt};
    std::array<size_t, 5> const offsets{0, 9, 13, 17, 21};
    std::ifstream source(argv[1]);
    source.imbue(std::locale::classic());
    for (size_t block = 0; block < 4; ++block) {
        for (size_t point = 0; point < table_points; ++point) {
            for (size_t field = offsets[block]; field < offsets[block + 1]; ++field) {
                double value{};
                if (!(source >> value) || std::bit_cast<std::uint64_t>(value) !=
                                              std::bit_cast<std::uint64_t>(fields[field][point])) {
                    std::cerr << "Embedded mismatch at field " << field << ", point " << point << '\n';
                    return 1;
                }
            }
        }
    }
    std::cout << table_points * fields.size() << " embedded doubles match upstream bit for bit\n";
}
