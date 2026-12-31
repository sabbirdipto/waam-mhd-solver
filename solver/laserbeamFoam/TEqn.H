{
    int iter = 0;
    scalarField residual(epsilon1.primitiveField().size(), 1.0);
    scalar maxResidual = 1.0;
    scalar meanResidual = 1.0;

    TRHS *= 0.0;

    rhoCp = rho*cp;
    rhoCp.correctBoundaryConditions();

    rhophicp = fvc::interpolate(cp)*rhoPhi;

    em = (epsilon1*emL) + ((1.0 - epsilon1)*emS);
    if (twoMetal)
    {
        em += plateY*(epsilon1*(emLP - emL) + (1.0 - epsilon1)*(emSP - emS));
    }

    static label epsDiagFirst = -1;
    if (epsDiagFirst < 0 && runTime.value() >= epsDiagStart)
    {
        epsDiagFirst = runTime.timeIndex();
    }
    const label epsDiagK =
        (epsDiagFirst < 0) ? -1 : runTime.timeIndex() - epsDiagFirst;
    const bool epsDiagOn =
        epsDiagK >= 0 && epsDiagK < epsDiagSteps
     && (epsDiagK % max(epsDiagEvery, label(1))) == 0;
    DynamicList<string> epsDiagLines;

    const surfaceScalarField metalPhi
    (
        "metalPhi",
        twoMetal
      ? tmp<surfaceScalarField>(new surfaceScalarField(metalPhiP))
      : (rhoPhi - rho2*phi)/(rho1 - rho2)
    );
    const volScalarField LeffF
    (
        "LeffF",
        twoMetal
      ? max(min(alpha1, scalar(1)), scalar(0))*rhoLMetF/rho
      : max(min(alpha1, scalar(1)), scalar(0))*rho1*LatentHeat1/rho
    );

    volScalarField kEps
    (
        IOobject("kEps", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar("kEps", dimless/dimTemperature, 0.0)
    );
    {
        static label gSteps = 0;
        static scalar gBindSum = 0, gAlphaMaxBound = 0, gBetaMaxFree = 0;
        static label gBindHighAlpha = 0;
        static bool gFirst = true;
        scalarField& kI = kEps.primitiveFieldRef();
        const scalarField& cpI = cp;
        const scalarField& LI = LeffF;
        const scalarField& aI = alpha1;
        const scalarField& TLI = TLiquidus;
        const scalarField& TSI = TSolidus;
        const scalar r0 = epsilonRel.value();
        label nBind = 0, nHigh = 0;
        scalar aMaxB = 0, bMaxF = 0;
        forAll(kI, c)
        {
            const scalar L = LI[c];
            const scalar cpdTm = cpI[c]*(TLI[c] - TSI[c]);
            if (epsilonRelGuard && r0*(L + cpdTm) > 0.9*L)
            {
                kI[c] = 0.9*cpI[c]/(L + cpdTm);
                ++nBind;
                aMaxB = max(aMaxB, aI[c]);
                if (aI[c] > 1e-3) { ++nHigh; }
            }
            else
            {
                kI[c] = (L > 0) ? r0*cpI[c]/L : 0.0;
                if (L > 0) { bMaxF = max(bMaxF, cpdTm/L); }
            }
        }

        forAll(kEps.boundaryField(), patchi)
        {
            scalarField& kp = kEps.boundaryFieldRef()[patchi];
            const scalarField& cpp = cp.boundaryField()[patchi];
            const scalarField& Lp = LeffF.boundaryField()[patchi];
            const scalarField& TLp = TLiquidus.boundaryField()[patchi];
            const scalarField& TSp = TSolidus.boundaryField()[patchi];
            forAll(kp, f)
            {
                const scalar L = Lp[f];
                const scalar cpdTm = cpp[f]*(TLp[f] - TSp[f]);
                if (epsilonRelGuard && r0*(L + cpdTm) > 0.9*L)
                {
                    kp[f] = 0.9*cpp[f]/(L + cpdTm);
                }
                else
                {
                    kp[f] = (L > 0) ? r0*cpp[f]/L : 0.0;
                }
            }
        }

        reduce(nBind, sumOp<label>());
        reduce(nHigh, sumOp<label>());
        reduce(aMaxB, maxOp<scalar>());
        reduce(bMaxF, maxOp<scalar>());
        ++gSteps;
        gBindSum += nBind;
        gAlphaMaxBound = max(gAlphaMaxBound, aMaxB);
        gBetaMaxFree = max(gBetaMaxFree, bMaxF);
        gBindHighAlpha += nHigh;
        if (gFirst || runTime.writeTime())
        {
            Info<< "EPSGUARD summary t " << runTime.value()
                << " guard " << (epsilonRelGuard ? "on" : "off")
                << " steps " << gSteps
                << " bound cells/step " << gBindSum/max(gSteps, label(1))
                << " max alpha1 of a bound cell " << gAlphaMaxBound
                << " bound cell-steps with alpha1>1e-3 " << gBindHighAlpha
                << " beta max (unbound) " << gBetaMaxFree << endl;
            gSteps = 0; gBindSum = 0; gAlphaMaxBound = 0; gBetaMaxFree = 0;
            gBindHighAlpha = 0; gFirst = false;
        }
    }

    do
    {
        epsilon1.storePrevIter();
        T.storePrevIter();
        TRHS =
            LatentHeat1*rho1
           *(
                fvc::ddt(alpha1, epsilon1)
              + fvc::div(metalPhi, epsilon1, "div(rhoPhi,epsilon1)")
            );
        if (twoMetal) { TRHS *= rhoLMetF/(rho1*LatentHeat1); }

        TRHS.correctBoundaryConditions();

        Qv =
            0.82*LatentHeatVap*Mm*p0
           *Foam::exp(LatentHeatVap*Mm*((T - Tvap)/(R*T*Tvap)))
           /Foam::pow(2*M_PI*Mm*R*T,0.5);

        Qv.correctBoundaryConditions();

        const volScalarField Qrad_expl (SB*em*(Foam::pow(TRef,4) + 3*Foam::pow(T,4)));
        const volScalarField Qrad_inpl (-(4*SB*em*Foam::pow(T,3)));

        if (damperSwitch)
        {
            scalarField& thermalDamperI = thermalDamper;
            const scalarField& rhoCpI = rhoCp;
            const scalarField& TI = T;
            forAll(thermalDamperI, celli)
            {
                thermalDamperI[celli] =
                    2.0*rhoCpI[celli]
                   /(
                       (rho1.value()*cpMetal(TI[celli]))
                     + (rho2.value()*polycp_g.value(TI[celli]))
                   );
            }

            if (twoMetal)
            {

                const scalarField& cpI = cp;
                forAll(thermalDamperI, celli)
                {
                    if (plateY[celli] <= 0) { continue; }
                    const scalar aM = max(min(alpha1[celli], 1.0), 0.0);
                    const scalar cg = polycp_g.value(TI[celli]);
                    if (aM < 1e-6) { continue; }
                    const scalar cm = (cpI[celli] - (1.0 - aM)*cg)/aM;
                    thermalDamperI[celli] =
                        2.0*rhoCpI[celli]/(rhoMetF[celli]*cm + rho2.value()*cg);
                }
            }

            thermalDamper.correctBoundaryConditions();
        }

        const volScalarField gradAlphaDamper (mag(gradAlpha)*thermalDamper);
    const volScalarField& Joulesource =
        mthd.valid()
      ? mthd->Joulesource()
      : zeroJoulesource;

        fvScalarMatrix TEqn
        (
            fvm::ddt(rhoCp,T)
          + fvm::div(rhophicp, T)
          - fvm::Sp(fvc::ddt(rhoCp) + fvc::div(rhophicp), T)
          - fvm::laplacian(kappa, T)
          - fvm::Sp(Qrad_inpl*gradAlphaDamper, T)

          + fvm::Sp(hConvSurf*gradAlphaDamper, T)
          ==
            laser.deposition()
          + arcSource
          + cavitySource
          + dropletMassSink
          + Joulesource
          + arcJoule
          + (Qrad_expl - Qv)*gradAlphaDamper
          + hConvSurf*TRef*gradAlphaDamper
          - TRHS
        );

        TEqn.relax();

        TEqn.solve();

        T.correctBoundaryConditions();

        #include "twatch.H"

        Tcorr = (TLiquidus - TSolidus)*epsilon1 + TSolidus;
        Tcorr.correctBoundaryConditions();

        epsilon1 =
            max
            (
                min
                (
                    epsilon1 + kEps*(T - Tcorr),
                    scalar(1)
                ),
                scalar(0)
            );

        epsilon1.correctBoundaryConditions();

        residual =
            mag
            (
                epsilon1.primitiveField()
              - epsilon1.prevIter().primitiveField()
            );

        maxResidual = gMax(residual);

        meanResidual = gSum(residual*mesh.V())/gSum(mesh.V().field());

        if (epsDiagOn)
        {

            const volScalarField epsDiagLap(fvc::laplacian(kappa, T));
            const volScalarField epsDiagConv
            (
                fvc::div(rhophicp, T) - fvc::div(rhophicp)*T
            );
            const scalar dtNow = runTime.deltaTValue();

            label lc = -1;
            scalar lmax = -1;
            label lHot = 0;
            forAll(residual, i)
            {
                if (residual[i] > lmax) { lmax = residual[i]; lc = i; }
                if (residual[i] > epsilonTol.value()) { ++lHot; }
            }
            const label nHot = returnReduce(lHot, sumOp<label>());
            label owner =
                (lc >= 0 && lmax >= maxResidual)
              ? Pstream::myProcNo() : Pstream::nProcs();
            reduce(owner, minOp<label>());

            List<string> lines(Pstream::nProcs());
            if (Pstream::myProcNo() == owner)
            {
                const label c = lc;
                const vector& X = mesh.C()[c];
                const scalar Tc = T[c];
                const scalar ep = epsilon1.prevIter()[c];
                const scalar unc =
                    ep + kEps[c]*(Tc - Tcorr[c]);
                const scalar gad = gradAlphaDamper[c];
                OStringStream os;
                os.precision(6);
                os  << "EPSDIAG t " << runTime.value()
                    << " step " << runTime.timeIndex()
                    << " pass " << iter + 1
                    << " maxRes " << maxResidual << " meanRes " << meanResidual
                    << " nCellsAboveTol " << nHot
                    << " proc " << owner << " cell " << c
                    << " xyz_mm " << 1e3*X.x() << ' ' << 1e3*X.y() << ' ' << 1e3*X.z()
                    << " | alpha1 " << alpha1[c]
                    << " alpha1_old " << alpha1.oldTime()[c]
                    << " alpha_f " << alpha_filtered[c]
                    << " | T " << Tc << " T_prevPass " << T.prevIter()[c]
                    << " T_old " << T.oldTime()[c]
                    << " Tcorr " << Tcorr[c] << " T-Tcorr " << Tc - Tcorr[c]
                    << " | eps_before " << ep << " eps_unclamped " << unc
                    << " eps_after " << epsilon1[c]
                    << " eps_old " << epsilon1.oldTime()[c]
                    << " | cp " << cp[c] << " L_eff " << LeffF[c] << " k " << kEps[c]
                    << " TSol " << TSolidus[c] << " TLiq " << TLiquidus[c]
                    << " rhoCp " << rhoCp[c] << " rhoCp_old " << rhoCp.oldTime()[c]
                    << " kappa " << kappa[c]
                    << " | W/m3: storage " << rhoCp.oldTime()[c]*(Tc - T.oldTime()[c])/dtNow
                    << " conv " << epsDiagConv[c]
                    << " lap " << epsDiagLap[c]
                    << " arc " << arcSource[c]
                    << " laser " << laser.deposition()[c]
                    << " joule " << Joulesource[c]
                    << " radExpl " << Qrad_expl[c]*gad
                    << " radImpl " << Qrad_inpl[c]*gad*Tc
                    << " Qv " << Qv[c]*gad
                    << " hconv " << hConvSurf.value()*(TRef.value() - Tc)*gad
                    << " TRHS " << TRHS[c]
                    << " | gradAlphaDamper " << gad
                    << " magGradAlpha " << mag(gradAlpha[c])
                    << " thermalDamper " << thermalDamper[c];
                lines[owner] = os.str();
            }
            Pstream::gatherList(lines);
            if (Pstream::master())
            {
                epsDiagLines.append(lines[owner]);
            }
        }

        Info<< "Correcting epsilon1, mean residual = " << meanResidual
            << ", max residual = " << maxResidual
            << endl;
    }
    while
    (
        (
            ++iter < minTCorr

         || (maxResidual > epsilonTol.value())
        )
     && iter <= maxTCorr
    );

    if (epsDiagOn && Pstream::master())
    {
        const label n = epsDiagLines.size();

        const label nShow = (n > 20) ? n : label(5);
        Info<< "EPSDIAG step " << runTime.timeIndex() << " passes " << n
            << (n > 20 ? " (ALL follow)" : " (last 5 follow)") << nl;
        for (label k = max(n - nShow, label(0)); k < n; ++k)
        {
            Info<< epsDiagLines[k].c_str() << nl;
        }
        Info<< endl;
    }

    gradT = fvc::grad(T);
    gradT.correctBoundaryConditions();
}
