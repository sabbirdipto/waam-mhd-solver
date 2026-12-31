const bool twoMetal = transportProperties.found("plate");
const dictionary plateDict
(
    twoMetal ? transportProperties.subDict("plate") : dictionary()
);
auto plateVal = [&](const word& key, const scalar dflt) -> scalar
{
    return twoMetal ? plateDict.get<scalar>(key) : dflt;
};
const dimensionedScalar rhoP("rhoP", dimDensity, plateVal("rho", rho1.value()));
const dimensionedScalar TsolP("TsolP", dimTemperature, plateVal("Tsolidus", Tsolidus1.value()));
const dimensionedScalar TliqP("TliqP", dimTemperature, plateVal("Tliquidus", Tliquidus1.value()));
const dimensionedScalar LatP("LatP", LatentHeat1.dimensions(), plateVal("LatentHeat", LatentHeat1.value()));
const dimensionedScalar betaP("betaP", beta1.dimensions(), plateVal("beta", beta1.value()));
const dimensionedScalar MarP("MarP", Marangoni_Constant.dimensions(), plateVal("Marangoni_Constant", Marangoni_Constant.value()));
const scalar nu1Wire = readScalar(transportPropertiesMetal.lookup("nu"));
const scalar nu2Gas  = readScalar(transportPropertiesGas.lookup("nu"));
const dimensionedScalar mu1W("mu1W", dimDynamicViscosity, nu1Wire*rho1.value());
const dimensionedScalar mu2G("mu2G", dimDynamicViscosity, nu2Gas*rho2.value());
const dimensionedScalar muP("muP", dimDynamicViscosity, plateVal("nu", nu1Wire)*rhoP.value());
const scalar sigmaWire = twoMetal ? transportProperties.get<scalar>("sigma") : 1.0;
const scalar sigmaPlateRatio = plateVal("sigma", sigmaWire)/sigmaWire;
const scalar darcyWire = transportProperties.lookupOrDefault<scalar>("darcy_A", 1.0e6);
const scalar darcyPlateRatio = plateVal("darcy_A", darcyWire)/darcyWire;
const scalar emSP = plateVal("emS", emS), emLP = plateVal("emL", emL);
const scalar sigmaEPlate = plateVal("Elec_conductivity", 1.0);
const scalar plateTopZ = twoMetal ? plateDict.getOrDefault<scalar>("plate_top_z_m", 0.0) : 0.0;

autoPtr<Function1<scalar>> cpPS, kapPS;
const scalar cpPL = plateVal("cp_liquid", 0.0), kapPL = plateVal("kappa_liquid", 0.0);
if (twoMetal)
{
    cpPS  = Function1<scalar>::New("cp_solid", plateDict);
    kapPS = Function1<scalar>::New("kappa_solid", plateDict);
}

volScalarField plateVol
(
    IOobject
    (
        "alpha.plate", runTime.timeName(), mesh,
        twoMetal ? IOobject::READ_IF_PRESENT : IOobject::NO_READ,
        twoMetal ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar(dimless, Zero),
    zeroGradientFvPatchScalarField::typeName
);

volScalarField fusedMax
(
    IOobject
    (
        "fusedMax", runTime.timeName(), mesh,
        twoMetal ? IOobject::READ_IF_PRESENT : IOobject::NO_READ,
        twoMetal ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar(dimless, Zero),
    zeroGradientFvPatchScalarField::typeName
);

#define PLATE_FIELD(NAME, DIMS, VAL)                                                              \
volScalarField NAME                                                                               \
(                                                                                                 \
    IOobject(#NAME, runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),             \
    mesh, dimensionedScalar(DIMS, VAL), zeroGradientFvPatchScalarField::typeName                  \
);
PLATE_FIELD(plateY,     dimless, 0.0)
PLATE_FIELD(plateW,     dimless, 0.0)
PLATE_FIELD(rhoMetF,    dimDensity, rho1.value())
PLATE_FIELD(rhoLMetF,   (dimDensity*LatentHeat1.dimensions()), rho1.value()*LatentHeat1.value())
PLATE_FIELD(sigmaRatF,  dimless, 1.0)
PLATE_FIELD(darcyRatF,  dimless, 1.0)
PLATE_FIELD(marF,       Marangoni_Constant.dimensions(), Marangoni_Constant.value())
#undef PLATE_FIELD

surfaceScalarField metalPhiP
(
    IOobject("metalPhiP", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
    mesh, dimensionedScalar(phi.dimensions(), Zero)
);

auto updatePlateProps = [&]()
{
    forAll(plateY, c)
    {
        const scalar a = alpha1[c];
        const scalar Y = (a > 1e-6) ? max(min(plateVol[c]/a, scalar(1)), scalar(0)) : scalar(0);
        plateY[c] = Y;
        const scalar rm = Y*rhoP.value() + (1.0 - Y)*rho1.value();
        plateW[c] = Y*rhoP.value()/rm;
        rhoMetF[c] = rm;
        rhoLMetF[c] = Y*rhoP.value()*LatP.value() + (1.0 - Y)*rho1.value()*LatentHeat1.value();
        sigmaRatF[c] = 1.0 + Y*(sigmaPlateRatio - 1.0);
        darcyRatF[c] = 1.0 + Y*(darcyPlateRatio - 1.0);
        marF[c] = Marangoni_Constant.value() + Y*(MarP.value() - Marangoni_Constant.value());
    }
    plateY.correctBoundaryConditions();    plateW.correctBoundaryConditions();
    rhoMetF.correctBoundaryConditions();   rhoLMetF.correctBoundaryConditions();
    sigmaRatF.correctBoundaryConditions(); darcyRatF.correctBoundaryConditions();
    marF.correctBoundaryConditions();
};

auto plateLiqFrac = [&](const scalar Tc, const scalar w) -> scalar
{
    const scalar Ts = w*TsolP.value() + (1.0 - w)*Tsolidus1.value();
    const scalar Tl = w*TliqP.value() + (1.0 - w)*Tliquidus1.value();
    return max(min((Tc - Ts)/(Tl - Ts), scalar(1)), scalar(0));
};

const bool plateRestart = twoMetal && gMax(plateVol.primitiveField()) > 0;
const scalar plateV0Dummy = 0; (void)plateV0Dummy;
if (twoMetal)
{
    if (interfaceTrackingScheme != "isoAdvector" || !marangoniMushy)
    {
        FatalErrorInFunction << "plate {}: needs isoAdvector and marangoni_mushy true"
            << exit(FatalError);
    }
    if (!plateRestart)
    {
        forAll(plateVol, c)
        {
            if (mesh.C()[c].z() < plateTopZ)
            { plateVol[c] = max(min(alpha1[c], scalar(1)), scalar(0)); }
        }
    }
    plateVol.correctBoundaryConditions();
    updatePlateProps();
    rho += plateVol*(rhoP - rho1);
    rho.oldTime() = rho;
    rhoPhi = fvc::interpolate(rho)*phi;
    Info<< "TWO METALS: plate metal below z = " << plateTopZ*1e3 << " mm ("
        << (plateRestart ? "alpha.plate read" : "initialised") << "), volume "
        << gSum(plateVol.primitiveField()*mesh.V().field())*1e9 << " mm3" << nl
        << "     plate: rho " << rhoP.value() << " mu " << muP.value() << " Ts " << TsolP.value()
        << " Tl " << TliqP.value() << " L " << LatP.value() << " sigma " << sigmaPlateRatio*sigmaWire
        << " dsigma/dT " << MarP.value() << " sigma_e " << sigmaEPlate
        << " darcy_A " << darcyPlateRatio*darcyWire << nl
        << "     wire:  rho " << rho1.value() << " mu " << mu1W.value() << " Ts " << Tsolidus1.value()
        << " Tl " << Tliquidus1.value() << " L " << LatentHeat1.value() << " sigma " << sigmaWire
        << " dsigma/dT " << Marangoni_Constant.value() << endl;
}
