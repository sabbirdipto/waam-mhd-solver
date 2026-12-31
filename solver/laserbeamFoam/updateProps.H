{

    TSolidus = Tsolidus1;
    TLiquidus = Tliquidus1;
    if (twoMetal)
    {
        TSolidus  += plateW*(TsolP - Tsolidus1);
        TLiquidus += plateW*(TliqP - Tliquidus1);
    }

    if (mthd.valid())
    {
        mthd->correctIncompressibleProperties
        (
            alpha1,
            transportPropertiesMetal,
            transportPropertiesGas
        );
    }

    beta = alpha1*beta1 + (1.0 - alpha1)*beta2;

    rhok = (1.0 - max(alpha1*epsilon1*beta1*(T - TSolidus), 0.0));
    if (twoMetal)
    {
        rhok = (1.0 - max(alpha1*epsilon1*(beta1 + plateW*(betaP - beta1))*(T - TSolidus), 0.0));
    }

    scalarField& alpha1I = alpha1;

    TSolidus.correctBoundaryConditions();
    TLiquidus.correctBoundaryConditions();
    beta.correctBoundaryConditions();
    rhok.correctBoundaryConditions();

    #include "updateKappaCp.H"

    const vectorField& CI = mesh.C();
    metalaverage = fvc::average(alpha1);
    metalaverage.correctBoundaryConditions();

    alpha_filtered = volScalarField("alpha_filtered", alpha1);
    alpha_filtered.correctBoundaryConditions();
    scalarField& alpha_filteredI = alpha_filtered;

    forAll(CI, celli)
    {
        if (alpha1I[celli] > 0.99)
        {
            alpha_filteredI[celli] = 1.0;
        }
        else
        {
            if (alpha1I[celli] < 0.01)
            {
                alpha_filteredI[celli] = 0.0;
            }
            else
            {
                alpha_filteredI[celli] = alpha1I[celli];
            }
        }
    }

    volScalarField::Boundary& alpha_filteredBf = alpha_filtered.boundaryFieldRef();
    const volScalarField::Boundary& alpha1Bf = alpha1.boundaryField();

    forAll(alpha_filteredBf, patchi)
    {

        scalarField& alpha_filteredPatch = alpha_filteredBf[patchi];
        const scalarField& alpha1Patch = alpha1Bf[patchi];

        forAll(alpha_filteredPatch, facei)
        {
            if (alpha1Patch[facei] > 0.99)
            {
                alpha_filteredPatch[facei] = 1.0;
            }
            else if (alpha1Patch[facei] < 0.01)
            {
                alpha_filteredPatch[facei] = 0.0;
            }
            else
            {
                alpha_filteredPatch[facei] = alpha1Patch[facei];
            }
        }
    }

    alpha_filtered.correctBoundaryConditions();

    alpha_smoothed = fvc::average(alpha1);

    LatentHeat =
        alpha_filtered*LatentHeat1 + (1.0 - alpha_filtered)*LatentHeat2;

    {
        const volVectorField gradAlphaFiltered(fvc::grad(alpha_filtered));
        n_filtered = gradAlphaFiltered/(mag(gradAlphaFiltered) + deltaN);
    }

    const volScalarField epsM(1.0 - alpha1*(1.0 - epsilon1));
    e1temp = fvc::average(epsM);

    const scalarField& e1tempI = e1temp;
    const scalarField& epsilon1I = epsM;
    scalarField& epsilon1maskI = epsilon1mask;
    forAll(CI, celli)
    {
        if (e1tempI[celli] <= 0.95)
        {
            epsilon1maskI[celli] = 0.0;
        }
        else
        {
            epsilon1maskI[celli] = epsilon1I[celli];
        }
    }

    epsilon1mask.correctBoundaryConditions();

    if (laser.powderSim())
    {
        gh = epsilon1mask*(g & mesh.C());
        ghf = fvc::interpolate(epsilon1mask)*(g & mesh.Cf());
    }
    else{
        gh = (g & mesh.C());
        ghf = (g & mesh.Cf());
    }
}
