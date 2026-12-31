{
    const scalarField& alpha1I = alpha1;
    const scalarField& TI = T;
    scalarField& kappaI = kappa;
    scalarField& cpI = cp;
    forAll(kappaI, celli)
    {

        const scalar aM = max(min(alpha1I[celli], 1.0), 0.0);

        scalar kappaMetal;
        if (twoBranchKappa)
        {
            const scalar eL =
                max(min((TI[celli] - TsolidusMetal)
                       /(TliquidusMetal - TsolidusMetal), 1.0), 0.0);

            kappaMetal =
                eL*polykappa_mL.value(TI[celli])
              + (1.0 - eL)*polykappa_mS.value(TI[celli]);
        }
        else
        {

            kappaMetal = polykappa_m.value(TI[celli]);
        }

        kappaI[celli] =
            (aM*kappaMetal)
          + ((1.0 - aM)*polykappa_g.value(TI[celli]));

        if (twoBranchCp)
        {
            cpI[celli] =
                aM*cpMetal(TI[celli])
              + (1.0 - aM)*polycp_g.value(TI[celli]);
        }
        else
        {

            cpI[celli] =
                (
                    max(min(alpha1I[celli], 1.0), 0.0)
                   *polycp_m.value(TI[celli])
                )
              + (
                    (1.0 - max(min(alpha1I[celli], 1.0), 0.0))
                   *polycp_g.value(TI[celli])
                );
        }
    }

    if (twoMetal)
    {
        forAll(kappaI, celli)
        {
            const scalar Y = plateY[celli];
            if (Y <= 0) { continue; }
            const scalar aM = max(min(alpha1I[celli], 1.0), 0.0);
            const scalar Tc = TI[celli];
            const scalar w = plateW[celli];
            const scalar eL = plateLiqFrac(Tc, w);
            const scalar kW = eL*polykappa_mL.value(Tc) + (1.0 - eL)*polykappa_mS.value(Tc);
            const scalar kP = eL*kapPL + (1.0 - eL)*kapPS->value(Tc);
            const scalar cW = eL*polycp_mL.value(Tc) + (1.0 - eL)*polycp_m.value(Tc);
            const scalar cP = eL*cpPL + (1.0 - eL)*cpPS->value(Tc);
            kappaI[celli] = aM*(Y*kP + (1.0 - Y)*kW) + (1.0 - aM)*polykappa_g.value(Tc);
            cpI[celli]    = aM*(w*cP + (1.0 - w)*cW) + (1.0 - aM)*polycp_g.value(Tc);
        }
    }

    kappa.correctBoundaryConditions();
    cp.correctBoundaryConditions();
}
