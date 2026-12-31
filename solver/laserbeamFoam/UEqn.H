MRF.correctBoundaryVelocity(U);

if (laser.powderSim())
{
    DC =
        DarcyConstantlarge*Foam::pow((1.0-epsilon1mask),2)
       /(Foam::pow(epsilon1mask, 3) + DarcyConstantsmall);
}
else
{

    const volScalarField epsM(1.0 - alpha1*(1.0 - epsilon1));
    DC =
        DarcyConstantlarge*Foam::pow((1.0 - epsM), 2)
       /(Foam::pow(epsM, 3) + DarcyConstantsmall);
}

if (twoMetal) { DC *= darcyRatF; }
DC.correctBoundaryConditions();

gradAlpha = fvc::grad(alpha1);
gradAlpha.correctBoundaryConditions();

nHatM = gradAlpha/(mag(gradAlpha) + deltaN);
nHatM.correctBoundaryConditions();

Marangoni =
    epsilon1*Marangoni_Constant*(gradT - nHatM*(nHatM & gradT))*mag(gradAlpha);
if (twoMetal) { Marangoni *= marF/Marangoni_Constant; }

if (!marangoniMushy)
{
    const scalar Tliquidus1Value = Tliquidus1.value();
    const scalarField& TI = T;
    vectorField& MarangoniI = Marangoni;
    forAll(MarangoniI, celli)
    {
        if(TI[celli] < Tliquidus1Value)
        {
            MarangoniI[celli] = vector::zero;
        }
    }
}

Marangoni.correctBoundaryConditions();

if (damperSwitch)
{

    damper = 2.0*rho/(rho1 + rho2);
    if (twoMetal) { damper = 2.0*rho/(rhoMetF + rho2); }
    damper.correctBoundaryConditions();
}

pVap = 0.54*p0*Foam::exp(LatentHeatVap*Mm*((T - Tvap)/(R*T*Tvap)));
pVap.correctBoundaryConditions();

#include "updateArcPressure.H"
#include "updateDropletPressure.H"

if (mthd.valid())
{
    mthd->updateLorentzForce();
}

const volVectorField& JcrossB =
    mthd.valid()
  ? mthd->JcrossB()
  : zeroJcrossB;

const tmp<volVectorField> tArcLorentzF =
    lorentzBodyForce ? tmp<volVectorField>(arcLorentz) : (arcLorentz*damper);

fvVectorMatrix UEqn
(
    fvm::ddt(rho, U) + fvm::div(rhoPhi, U)
  + MRF.DDt(rho, U)
  + turbulence->divDevRhoReff(rho, U)
  + fvm::Sp(DC, U)
  - Marangoni*damper
  - JcrossB*damper

  - tArcLorentzF()
  - dropletForce*damper
 ==
    fvOptions(rho, U)
);

UEqn.relax();

fvOptions.constrain(UEqn);

if (pimple.momentumPredictor())
{
    solve
    (
        UEqn
     ==
        fvc::reconstruct
        (
            (
                mixture.surfaceTensionForce()*fvc::interpolate(damper)
                + (fvc::interpolate(pVap)
                    *fvc::snGrad(alpha1)
                    *fvc::interpolate(damper))
              - ghf*fvc::snGrad(rho*rhok)
              - fvc::snGrad(p_rgh)
            ) * mesh.magSf()
        )
    );

    fvOptions.correct(U);
}
