#include <exception>
#include <iomanip>
#include <iostream>

#include <helmholtz/eos.hpp>

int main(int argc, char **argv) {
    if (argc > 2) {
        return 2;
    }
    try {
        helmholtz::Eos const eos = argc == 2 ? helmholtz::Eos(argv[1]) : helmholtz::Eos();
        helmholtz::Input input{};
        std::cout << std::setprecision(17);
        while (std::cin >> input.temperature >> input.density >> input.abar >> input.zbar) {
            auto const r = eos.evaluate(input);
            std::cout << 0 << ' ' << r.total.pressure.value                      // ptot_row
                      << ' ' << r.total.pressure.d_temperature                   // dpt_row
                      << ' ' << r.total.pressure.d_density                       // dpd_row
                      << ' ' << r.total.pressure.d_abar                          // dpa_row
                      << ' ' << r.total.pressure.d_zbar                          // dpz_row
                      << ' ' << r.total.energy.value                             // etot_row
                      << ' ' << r.total.energy.d_temperature                     // det_row
                      << ' ' << r.total.energy.d_density                         // ded_row
                      << ' ' << r.total.energy.d_abar                            // dea_row
                      << ' ' << r.total.energy.d_zbar                            // dez_row
                      << ' ' << r.total.entropy.value                            // stot_row
                      << ' ' << r.total.entropy.d_temperature                    // dst_row
                      << ' ' << r.total.entropy.d_density                        // dsd_row
                      << ' ' << r.total.entropy.d_abar                           // dsa_row
                      << ' ' << r.total.entropy.d_zbar                           // dsz_row
                      << ' ' << r.gas.pressure.value                             // pgas_row
                      << ' ' << r.gas.pressure.d_temperature                     // dpgast_row
                      << ' ' << r.gas.pressure.d_density                         // dpgasd_row
                      << ' ' << r.gas.pressure.d_abar                            // dpgasa_row
                      << ' ' << r.gas.pressure.d_zbar                            // dpgasz_row
                      << ' ' << r.gas.energy.value                               // egas_row
                      << ' ' << r.gas.energy.d_temperature                       // degast_row
                      << ' ' << r.gas.energy.d_density                           // degasd_row
                      << ' ' << r.gas.energy.d_abar                              // degasa_row
                      << ' ' << r.gas.energy.d_zbar                              // degasz_row
                      << ' ' << r.gas.entropy.value                              // sgas_row
                      << ' ' << r.gas.entropy.d_temperature                      // dsgast_row
                      << ' ' << r.gas.entropy.d_density                          // dsgasd_row
                      << ' ' << r.gas.entropy.d_abar                             // dsgasa_row
                      << ' ' << r.gas.entropy.d_zbar                             // dsgasz_row
                      << ' ' << r.radiation.pressure.value                       // prad_row
                      << ' ' << r.radiation.pressure.d_temperature               // dpradt_row
                      << ' ' << r.radiation.pressure.d_density                   // dpradd_row
                      << ' ' << r.radiation.pressure.d_abar                      // dprada_row
                      << ' ' << r.radiation.pressure.d_zbar                      // dpradz_row
                      << ' ' << r.radiation.energy.value                         // erad_row
                      << ' ' << r.radiation.energy.d_temperature                 // deradt_row
                      << ' ' << r.radiation.energy.d_density                     // deradd_row
                      << ' ' << r.radiation.energy.d_abar                        // derada_row
                      << ' ' << r.radiation.energy.d_zbar                        // deradz_row
                      << ' ' << r.radiation.entropy.value                        // srad_row
                      << ' ' << r.radiation.entropy.d_temperature                // dsradt_row
                      << ' ' << r.radiation.entropy.d_density                    // dsradd_row
                      << ' ' << r.radiation.entropy.d_abar                       // dsrada_row
                      << ' ' << r.radiation.entropy.d_zbar                       // dsradz_row
                      << ' ' << r.ions.pressure.value                            // pion_row
                      << ' ' << r.ions.pressure.d_temperature                    // dpiont_row
                      << ' ' << r.ions.pressure.d_density                        // dpiond_row
                      << ' ' << r.ions.pressure.d_abar                           // dpiona_row
                      << ' ' << r.ions.pressure.d_zbar                           // dpionz_row
                      << ' ' << r.ions.energy.value                              // eion_row
                      << ' ' << r.ions.energy.d_temperature                      // deiont_row
                      << ' ' << r.ions.energy.d_density                          // deiond_row
                      << ' ' << r.ions.energy.d_abar                             // deiona_row
                      << ' ' << r.ions.energy.d_zbar                             // deionz_row
                      << ' ' << r.ions.entropy.value                             // sion_row
                      << ' ' << r.ions.entropy.d_temperature                     // dsiont_row
                      << ' ' << r.ions.entropy.d_density                         // dsiond_row
                      << ' ' << r.ions.entropy.d_abar                            // dsiona_row
                      << ' ' << r.ions.entropy.d_zbar                            // dsionz_row
                      << ' ' << r.ion_number_density                             // xni_row
                      << ' ' << r.electrons_positrons.pressure.value             // pele_row
                      << ' ' << 0.0                                              // ppos_row
                      << ' ' << r.electrons_positrons.pressure.d_temperature     // dpept_row
                      << ' ' << r.electrons_positrons.pressure.d_density         // dpepd_row
                      << ' ' << r.electrons_positrons.pressure.d_abar            // dpepa_row
                      << ' ' << r.electrons_positrons.pressure.d_zbar            // dpepz_row
                      << ' ' << r.electrons_positrons.energy.value               // eele_row
                      << ' ' << 0.0                                              // epos_row
                      << ' ' << r.electrons_positrons.energy.d_temperature       // deept_row
                      << ' ' << r.electrons_positrons.energy.d_density           // deepd_row
                      << ' ' << r.electrons_positrons.energy.d_abar              // deepa_row
                      << ' ' << r.electrons_positrons.energy.d_zbar              // deepz_row
                      << ' ' << r.electrons_positrons.entropy.value              // sele_row
                      << ' ' << 0.0                                              // spos_row
                      << ' ' << r.electrons_positrons.entropy.d_temperature      // dsept_row
                      << ' ' << r.electrons_positrons.entropy.d_density          // dsepd_row
                      << ' ' << r.electrons_positrons.entropy.d_abar             // dsepa_row
                      << ' ' << r.electrons_positrons.entropy.d_zbar             // dsepz_row
                      << ' ' << r.net_electron_number_density                    // xnem_row
                      << ' ' << r.electron_positron_number_density.value         // xne_row
                      << ' ' << r.electron_positron_number_density.d_temperature // dxnet_row
                      << ' ' << r.electron_positron_number_density.d_density     // dxned_row
                      << ' ' << r.electron_positron_number_density.d_abar        // dxnea_row
                      << ' ' << r.electron_positron_number_density.d_zbar        // dxnez_row
                      << ' ' << 0.0                                              // xnp_row
                      << ' ' << input.zbar                                       // zeff_row
                      << ' ' << r.electron_chemical_potential.value              // etaele_row
                      << ' ' << r.electron_chemical_potential.d_temperature      // detat_row
                      << ' ' << r.electron_chemical_potential.d_density          // detad_row
                      << ' ' << r.electron_chemical_potential.d_abar             // detaa_row
                      << ' ' << r.electron_chemical_potential.d_zbar             // detaz_row
                      << ' ' << 0.0                                              // etapos_row
                      << ' ' << r.coulomb.pressure.value                         // pcou_row
                      << ' ' << r.coulomb.pressure.d_temperature                 // dpcout_row
                      << ' ' << r.coulomb.pressure.d_density                     // dpcoud_row
                      << ' ' << r.coulomb.pressure.d_abar                        // dpcoua_row
                      << ' ' << r.coulomb.pressure.d_zbar                        // dpcouz_row
                      << ' ' << r.coulomb.energy.value                           // ecou_row
                      << ' ' << r.coulomb.energy.d_temperature                   // decout_row
                      << ' ' << r.coulomb.energy.d_density                       // decoud_row
                      << ' ' << r.coulomb.energy.d_abar                          // decoua_row
                      << ' ' << r.coulomb.energy.d_zbar                          // decouz_row
                      << ' ' << r.coulomb.entropy.value                          // scou_row
                      << ' ' << r.coulomb.entropy.d_temperature                  // dscout_row
                      << ' ' << r.coulomb.entropy.d_density                      // dscoud_row
                      << ' ' << r.coulomb.entropy.d_abar                         // dscoua_row
                      << ' ' << r.coulomb.entropy.d_zbar                         // dscouz_row
                      << ' ' << r.plasma_coupling                                // plasg_row
                      << ' ' << r.consistency.entropy_energy                     // dse_row
                      << ' ' << r.consistency.pressure_energy                    // dpe_row
                      << ' ' << r.consistency.entropy_pressure                   // dsp_row
                      << ' ' << r.gas_response.cv                                // cv_gas_row
                      << ' ' << r.gas_response.cp                                // cp_gas_row
                      << ' ' << r.gas_response.gamma1                            // gam1_gas_row
                      << ' ' << r.gas_response.gamma2                            // gam2_gas_row
                      << ' ' << r.gas_response.gamma3                            // gam3_gas_row
                      << ' ' << r.gas_response.nabla_ad                          // nabad_gas_row
                      << ' ' << r.gas_response.sound_speed                       // cs_gas_row
                      << ' ' << r.response.cv                                    // cv_row
                      << ' ' << r.response.cp                                    // cp_row
                      << ' ' << r.response.gamma1                                // gam1_row
                      << ' ' << r.response.gamma2                                // gam2_row
                      << ' ' << r.response.gamma3                                // gam3_row
                      << ' ' << r.response.nabla_ad                              // nabad_row
                      << ' ' << r.response.sound_speed                           // cs_row
                      << '\n';
        }
    } catch (std::exception const &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
