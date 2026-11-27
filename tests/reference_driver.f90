program helmholtz_oracle
  use iso_fortran_env, only: error_unit
  use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
  include 'implno.dek'
  include 'vector_eos.dek'
  integer :: status, failure
  double precision :: nan_value
  nan_value = ieee_value(0.0d0, ieee_quiet_nan)
  jlo_eos = 1
  jhi_eos = 1
  call read_helm_table
  do
    read(*, *, iostat=status) temp_row(1), den_row(1), abar_row(1), zbar_row(1)
    if (status < 0) exit
    if (status /= 0) then
      write(error_unit, *) 'Expected four floating values: temperature density abar zbar'
      error stop 2
    end if
    ptot_row(1) = nan_value
    dpt_row(1) = nan_value
    dpd_row(1) = nan_value
    dpa_row(1) = nan_value
    dpz_row(1) = nan_value
    etot_row(1) = nan_value
    det_row(1) = nan_value
    ded_row(1) = nan_value
    dea_row(1) = nan_value
    dez_row(1) = nan_value
    stot_row(1) = nan_value
    dst_row(1) = nan_value
    dsd_row(1) = nan_value
    dsa_row(1) = nan_value
    dsz_row(1) = nan_value
    pgas_row(1) = nan_value
    dpgast_row(1) = nan_value
    dpgasd_row(1) = nan_value
    dpgasa_row(1) = nan_value
    dpgasz_row(1) = nan_value
    egas_row(1) = nan_value
    degast_row(1) = nan_value
    degasd_row(1) = nan_value
    degasa_row(1) = nan_value
    degasz_row(1) = nan_value
    sgas_row(1) = nan_value
    dsgast_row(1) = nan_value
    dsgasd_row(1) = nan_value
    dsgasa_row(1) = nan_value
    dsgasz_row(1) = nan_value
    prad_row(1) = nan_value
    dpradt_row(1) = nan_value
    dpradd_row(1) = nan_value
    dprada_row(1) = nan_value
    dpradz_row(1) = nan_value
    erad_row(1) = nan_value
    deradt_row(1) = nan_value
    deradd_row(1) = nan_value
    derada_row(1) = nan_value
    deradz_row(1) = nan_value
    srad_row(1) = nan_value
    dsradt_row(1) = nan_value
    dsradd_row(1) = nan_value
    dsrada_row(1) = nan_value
    dsradz_row(1) = nan_value
    pion_row(1) = nan_value
    dpiont_row(1) = nan_value
    dpiond_row(1) = nan_value
    dpiona_row(1) = nan_value
    dpionz_row(1) = nan_value
    eion_row(1) = nan_value
    deiont_row(1) = nan_value
    deiond_row(1) = nan_value
    deiona_row(1) = nan_value
    deionz_row(1) = nan_value
    sion_row(1) = nan_value
    dsiont_row(1) = nan_value
    dsiond_row(1) = nan_value
    dsiona_row(1) = nan_value
    dsionz_row(1) = nan_value
    xni_row(1) = nan_value
    pele_row(1) = nan_value
    ppos_row(1) = nan_value
    dpept_row(1) = nan_value
    dpepd_row(1) = nan_value
    dpepa_row(1) = nan_value
    dpepz_row(1) = nan_value
    eele_row(1) = nan_value
    epos_row(1) = nan_value
    deept_row(1) = nan_value
    deepd_row(1) = nan_value
    deepa_row(1) = nan_value
    deepz_row(1) = nan_value
    sele_row(1) = nan_value
    spos_row(1) = nan_value
    dsept_row(1) = nan_value
    dsepd_row(1) = nan_value
    dsepa_row(1) = nan_value
    dsepz_row(1) = nan_value
    xnem_row(1) = nan_value
    xne_row(1) = nan_value
    dxnet_row(1) = nan_value
    dxned_row(1) = nan_value
    dxnea_row(1) = nan_value
    dxnez_row(1) = nan_value
    xnp_row(1) = nan_value
    zeff_row(1) = nan_value
    etaele_row(1) = nan_value
    detat_row(1) = nan_value
    detad_row(1) = nan_value
    detaa_row(1) = nan_value
    detaz_row(1) = nan_value
    etapos_row(1) = nan_value
    pcou_row(1) = nan_value
    dpcout_row(1) = nan_value
    dpcoud_row(1) = nan_value
    dpcoua_row(1) = nan_value
    dpcouz_row(1) = nan_value
    ecou_row(1) = nan_value
    decout_row(1) = nan_value
    decoud_row(1) = nan_value
    decoua_row(1) = nan_value
    decouz_row(1) = nan_value
    scou_row(1) = nan_value
    dscout_row(1) = nan_value
    dscoud_row(1) = nan_value
    dscoua_row(1) = nan_value
    dscouz_row(1) = nan_value
    plasg_row(1) = nan_value
    dse_row(1) = nan_value
    dpe_row(1) = nan_value
    dsp_row(1) = nan_value
    cv_gas_row(1) = nan_value
    cp_gas_row(1) = nan_value
    gam1_gas_row(1) = nan_value
    gam2_gas_row(1) = nan_value
    gam3_gas_row(1) = nan_value
    nabad_gas_row(1) = nan_value
    cs_gas_row(1) = nan_value
    cv_row(1) = nan_value
    cp_row(1) = nan_value
    gam1_row(1) = nan_value
    gam2_row(1) = nan_value
    gam3_row(1) = nan_value
    nabad_row(1) = nan_value
    cs_row(1) = nan_value
    call helmeos
    failure = 0
    if (eosfail) failure = 1
    write(*, '(I1, *(1X, ES26.17E3))') failure, &
      ptot_row(1), &
      dpt_row(1), &
      dpd_row(1), &
      dpa_row(1), &
      dpz_row(1), &
      etot_row(1), &
      det_row(1), &
      ded_row(1), &
      dea_row(1), &
      dez_row(1), &
      stot_row(1), &
      dst_row(1), &
      dsd_row(1), &
      dsa_row(1), &
      dsz_row(1), &
      pgas_row(1), &
      dpgast_row(1), &
      dpgasd_row(1), &
      dpgasa_row(1), &
      dpgasz_row(1), &
      egas_row(1), &
      degast_row(1), &
      degasd_row(1), &
      degasa_row(1), &
      degasz_row(1), &
      sgas_row(1), &
      dsgast_row(1), &
      dsgasd_row(1), &
      dsgasa_row(1), &
      dsgasz_row(1), &
      prad_row(1), &
      dpradt_row(1), &
      dpradd_row(1), &
      dprada_row(1), &
      dpradz_row(1), &
      erad_row(1), &
      deradt_row(1), &
      deradd_row(1), &
      derada_row(1), &
      deradz_row(1), &
      srad_row(1), &
      dsradt_row(1), &
      dsradd_row(1), &
      dsrada_row(1), &
      dsradz_row(1), &
      pion_row(1), &
      dpiont_row(1), &
      dpiond_row(1), &
      dpiona_row(1), &
      dpionz_row(1), &
      eion_row(1), &
      deiont_row(1), &
      deiond_row(1), &
      deiona_row(1), &
      deionz_row(1), &
      sion_row(1), &
      dsiont_row(1), &
      dsiond_row(1), &
      dsiona_row(1), &
      dsionz_row(1), &
      xni_row(1), &
      pele_row(1), &
      ppos_row(1), &
      dpept_row(1), &
      dpepd_row(1), &
      dpepa_row(1), &
      dpepz_row(1), &
      eele_row(1), &
      epos_row(1), &
      deept_row(1), &
      deepd_row(1), &
      deepa_row(1), &
      deepz_row(1), &
      sele_row(1), &
      spos_row(1), &
      dsept_row(1), &
      dsepd_row(1), &
      dsepa_row(1), &
      dsepz_row(1), &
      xnem_row(1), &
      xne_row(1), &
      dxnet_row(1), &
      dxned_row(1), &
      dxnea_row(1), &
      dxnez_row(1), &
      xnp_row(1), &
      zeff_row(1), &
      etaele_row(1), &
      detat_row(1), &
      detad_row(1), &
      detaa_row(1), &
      detaz_row(1), &
      etapos_row(1), &
      pcou_row(1), &
      dpcout_row(1), &
      dpcoud_row(1), &
      dpcoua_row(1), &
      dpcouz_row(1), &
      ecou_row(1), &
      decout_row(1), &
      decoud_row(1), &
      decoua_row(1), &
      decouz_row(1), &
      scou_row(1), &
      dscout_row(1), &
      dscoud_row(1), &
      dscoua_row(1), &
      dscouz_row(1), &
      plasg_row(1), &
      dse_row(1), &
      dpe_row(1), &
      dsp_row(1), &
      cv_gas_row(1), &
      cp_gas_row(1), &
      gam1_gas_row(1), &
      gam2_gas_row(1), &
      gam3_gas_row(1), &
      nabad_gas_row(1), &
      cs_gas_row(1), &
      cv_row(1), &
      cp_row(1), &
      gam1_row(1), &
      gam2_row(1), &
      gam3_row(1), &
      nabad_row(1), &
      cs_row(1)
  end do
end program helmholtz_oracle
